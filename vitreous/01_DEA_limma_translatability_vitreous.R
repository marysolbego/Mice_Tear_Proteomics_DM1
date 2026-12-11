required <- c("tidyverse", "openxlsx", "ggrepel", "limma")
missing_pkg <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg) > 0) stop("Install these packages first: ", paste(missing_pkg, collapse = ", "))

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(openxlsx)
  library(ggrepel)
})

# Folders
raw_dir   <- "Raw_data_proteins"
if (!dir.exists(raw_dir)) stop("Folder '", raw_dir, "' not found: set the working directory to the vitreous folder.")
OUT_DIR   <- "results_limma"
FIG_DIR   <- file.path(OUT_DIR, "figures")
TRANS_DIR <- file.path(OUT_DIR, "translatability")
CACHE_DIR <- file.path(TRANS_DIR, "sequence_cache")   # UniProt sequences, only if run_identity
for (d in c(OUT_DIR, FIG_DIR, TRANS_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Filtering and statistical parameters. These must stay identical to the tear fluid
# script: the orthology figure compares the two tissues, so any difference in what is
# filtered out or in how orthology is called would be read as a difference between
# tissues when it is only a difference between scripts.
filter_contaminants <- TRUE       # exclude keratins, digestion enzymes, and BSA/CON__
fdr_threshold       <- 0.05       # Benjamini-Hochberg FDR
lfc_threshold       <- log2(1.5)  # fold change > 1.5
min_valid_group     <- 2          # non-zero replicates required in every group (of 3)

run_orthology <- TRUE
# Percentage amino-acid identity to the human ortholog is not reported: a global
# pairwise alignment of two full-length sequences is not a well-founded measure of
# how far a mouse finding carries to humans, and the number invites that reading.
# The code is kept behind this switch; set it to TRUE to compute and report it.
run_identity  <- FALSE

mm_single <- 90; mm_onehalf <- 140
base_pt   <- 8
label_mm  <- 7 / ggplot2::.pt
tiff_dpi  <- 1000
font_family <- "sans"
pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"

col_disease <- c("Non-diabetic" = "#7FBF7B", "Diabetic" = "#9970AB")
col_regul   <- c("UP" = "#B2182B", "DOWN" = "#2166AC", "Not significant" = "#BDBDBD")
orth_levels <- c("1:1", "1:many", "many:1", "many:many", "No human ortholog")

group_levels <- c("Control_3_meses", "STZ_3_meses")
group_codes  <- c("ND3", "D3")
group_labels <- c("Non-diabetic 3 months", "Diabetic 3 months")


# HELPERS (identical to the tear fluid script)

to_num <- function(x) as.numeric(str_replace(as.character(x), ",", "."))

mouse_symbol <- function(g) {
  ifelse(!is.na(g) & g == toupper(g) & str_detect(g, "^[A-Z0-9-]+$") & str_detect(g, "[A-Z]{2}"),
         str_to_title(g), g)
}

clean_desc <- function(x) {
  x %>%
    str_remove(" OS=.*") %>%
    str_replace_all("_ ", ", ") %>%
    str_replace_all("(?<=\\d)_(?=\\d)", ",") %>%
    str_trim() %>%
    str_replace("^OTTMUSG00000000712 protein$", "Serpin B6d")
}

pick_canonical_acc <- function(groups) {
  map_chr(str_split(groups, ";"), function(accs) {
    base <- str_remove(str_trim(accs), "-\\d+$")
    sp1  <- base[str_detect(base, "^[OPQ][0-9][A-Z0-9]{3}[0-9]$")]
    sp2  <- base[str_detect(base, "^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]$")]
    if (length(sp1) > 0) sp1[1] else if (length(sp2) > 0) sp2[1] else base[1]
  })
}

unique_labels <- function(gene, acc) {
  dup <- duplicated(gene) | duplicated(gene, fromLast = TRUE)
  ifelse(dup, paste0(gene, " (", str_split_fixed(acc, ";", 2)[, 1], ")"), gene)
}

fmt_p <- function(p, thr = fdr_threshold) {
  vapply(p, function(x) {
    if (is.na(x)) return(NA_real_)
    for (d in 3:6) {
      r <- signif(x, d)
      if (!(x < thr && r >= thr)) return(r)
    }
    x
  }, numeric(1))
}

read_progenesis <- function(path) {
  block <- read_csv(path, col_names = FALSE, n_max = 1, col_types = cols(.default = "c"),
                    show_col_types = FALSE) %>% unlist() %>% as.character()
  for (i in seq_along(block)[-1]) if (is.na(block[i])) block[i] <- block[i - 1]
  dat <- read_csv(path, skip = 2, col_types = cols(.default = "c"),
                  name_repair = "minimal", show_col_types = FALSE)
  names(dat) <- make.unique(names(dat))   # sample names appear in two blocks
  list(
    annot = dat %>% transmute(accession = Accession,
                              peptide_count = to_num(`Peptide count`),
                              unique_peptides = to_num(`Unique peptides`),
                              description = Description),
    abund = dat[, which(block == "Normalized abundance")] %>%
      mutate(across(everything(), to_num)) %>%
      as.data.frame() %>%
      `rownames<-`(dat$Accession))
}


# DATA IMPORT AND FILTERING

parts <- read_progenesis(file.path(raw_dir, "Control_3_meses_vs_STZ_3_meses_total_proteins.csv"))
annot_raw <- parts$annot
abund_raw <- parts$abund

samples <- read_csv(file.path(raw_dir, "sample_sheet_vitreous.csv"), show_col_types = FALSE) %>%
  filter(!is.na(muestra), muestra != "")
sample_cols <- map_chr(samples$muestra, function(s) {
  hit <- colnames(abund_raw)[colnames(abund_raw) == s | endsWith(colnames(abund_raw), paste0("_", s))]
  if (length(hit) != 1) stop("Sample '", s, "' matches ", length(hit), " columns in the data.")
  hit
})
abund_raw <- abund_raw[, sample_cols]
colnames(abund_raw) <- samples$muestra

group <- factor(group_codes[match(samples$condition, group_levels)], levels = group_codes)
if (any(is.na(group))) stop("Unknown condition names in sample_sheet_vitreous.csv")
rep_label <- paste0("N", ave(seq_along(group), group, FUN = seq_along))
disease   <- factor(ifelse(group == "ND3", "Non-diabetic", "Diabetic"),
                    levels = c("Non-diabetic", "Diabetic"))

# One pass over every quality and contaminant rule, so that each protein carries the
# reason it was dropped. The trypsin rule is anchored to whole gene symbols and skips
# anything whose name says "inhibitor", which is what keeps Itih2 and the serpins in.
annot_raw <- annot_raw %>%
  mutate(
    raw_gn       = str_remove(str_extract(description, "GN=\\S+"), "GN="),
    gene_name    = ifelse(is.na(raw_gn), accession, mouse_symbol(raw_gn)),
    protein_desc = clean_desc(description),
    acc_main     = pick_canonical_acc(accession),
    is_reverse   = str_detect(toupper(accession), "REVERSE|DECOY"),
    is_no_uniq   = is.na(unique_peptides) | unique_peptides <= 0,
    is_keratin   = str_detect(gene_name, regex("^Krt\\d|^Krtap", ignore_case = TRUE)) |
      str_detect(protein_desc, regex("\\bkeratin\\b", ignore_case = TRUE)),
    is_trypsin   = str_detect(gene_name, regex("^(Try\\d+|Prss[123][a-z]?|Ctrb\\d*)$", ignore_case = TRUE)) |
      (str_detect(protein_desc, regex("\\b(chymo)?trypsin(ogen)?\\b", ignore_case = TRUE)) &
         !str_detect(protein_desc, regex("inhibitor", ignore_case = TRUE))),
    is_bsa_con   = str_detect(toupper(accession), "P02769|ALBU_BOVIN|CON__") |
      str_detect(protein_desc, regex("bovine serum albumin", ignore_case = TRUE)),
    removal_reason = case_when(
      is_reverse ~ "Reverse/decoy",
      is_no_uniq ~ "No unique peptides",
      filter_contaminants & is_keratin ~ "Contaminant (keratin)",
      filter_contaminants & is_trypsin ~ "Contaminant (digestion enzyme)",
      filter_contaminants & is_bsa_con ~ "Contaminant (BSA/CON)",
      TRUE ~ NA_character_
    )
  )

removed_proteins <- annot_raw %>%
  filter(!is.na(removal_reason)) %>%
  select(UniProt = accession, `Protein name` = protein_desc, `Gene name` = gene_name,
         Peptides = peptide_count, `Unique peptides` = unique_peptides,
         `Removal reason` = removal_reason)

keep  <- is.na(annot_raw$removal_reason)
annot <- annot_raw[keep, ]
abund <- abund_raw[keep, ]

# log2 transformation; zeros are missing values
log_mat <- as.matrix(abund)
log_mat[log_mat <= 0] <- NA
log_mat <- log2(log_mat)

valid_per_group <- sapply(levels(group), function(g) rowSums(!is.na(log_mat[, group == g, drop = FALSE])))
testable   <- apply(valid_per_group, 1, function(v) all(v >= min_valid_group))
log_test   <- log_mat[testable, ]
annot_test <- annot[testable, ]

filtering_log <- tibble(
  Step = c(
    "Total quantified in Progenesis QI",
    "Removed: reverse/decoy",
    "Removed: no unique peptides",
    "Removed: keratins",
    "Removed: digestion enzymes (trypsin/chymotrypsin)",
    "Removed: exogenous BSA/CON",
    "Retained after quality & contaminant filtering",
    paste0("Removed: < ", min_valid_group, " valid replicates in >=1 group"),
    "Final proteins tested with limma"
  ),
  Count = c(
    nrow(annot_raw),
    sum(annot_raw$removal_reason == "Reverse/decoy", na.rm = TRUE),
    sum(annot_raw$removal_reason == "No unique peptides", na.rm = TRUE),
    sum(annot_raw$removal_reason == "Contaminant (keratin)", na.rm = TRUE),
    sum(annot_raw$removal_reason == "Contaminant (digestion enzyme)", na.rm = TRUE),
    sum(annot_raw$removal_reason == "Contaminant (BSA/CON)", na.rm = TRUE),
    nrow(annot),
    sum(!testable),
    nrow(annot_test)
  )
)
print(filtering_log)

# Detected in one group and absent in the other
a <- valid_per_group[, "ND3"]; b <- valid_per_group[, "D3"]
pa_idx <- which((a == 0 & b >= min_valid_group) | (b == 0 & a >= min_valid_group))
presence_absence <- tibble(UniProt = annot$accession[pa_idx],
                           `Protein name` = annot$protein_desc[pa_idx],
                           `Gene name` = annot$gene_name[pa_idx],
                           `Replicates detected (non-diabetic)` = a[pa_idx],
                           `Replicates detected (diabetic)` = b[pa_idx],
                           `Detected in` = ifelse(a[pa_idx] == 0, "Diabetic", "Non-diabetic"))


# LIMMA MODEL
# Moderated t-test with empirical Bayes, Benjamini-Hochberg FDR

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
contrast_matrix <- makeContrasts(Diabetic_vs_Nondiabetic_3m = D3 - ND3, levels = design)

fit  <- lmFit(log_test, design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix), trend = TRUE, robust = TRUE)

res <- topTable(fit2, coef = "Diabetic_vs_Nondiabetic_3m", number = Inf,
                adjust.method = "BH", sort.by = "none") %>%
  rownames_to_column("accession") %>%
  left_join(annot_test %>% select(accession, gene_name, protein_desc, peptide_count, unique_peptides),
            by = "accession") %>%
  mutate(significance = case_when(
    adj.P.Val < fdr_threshold & logFC >  lfc_threshold ~ "UP",
    adj.P.Val < fdr_threshold & logFC < -lfc_threshold ~ "DOWN",
    TRUE ~ "Not significant"),
    significance = factor(significance, levels = c("UP", "DOWN", "Not significant"))) %>%
  arrange(significance, adj.P.Val, P.Value)

summary_table <- tibble(Comparison = "Diabetic vs Non-diabetic, vitreous (3 months)",
                        `Proteins quantified` = nrow(annot_raw),
                        `Proteins tested` = nrow(res),
                        UP = sum(res$significance == "UP"), DOWN = sum(res$significance == "DOWN"),
                        `Detected in one group only` = nrow(presence_absence))
print(summary_table)


# HUMAN ORTHOLOGY AND SEQUENCE IDENTITY
# The orthology call is the tear fluid one, line for line: min_support = 3, the
# alias and org.Mm.eg.db rescues, and a reciprocal best-hit filter on the reverse
# lookup, which is what decides many:1 against many:many.

orth_tab <- annot_test %>%
  transmute(accession, gene = gene_name, acc_main,
            human_genes = NA_character_, Orthology = NA_character_, support_n = NA_real_,
            human_acc = NA_character_, identity = NA_real_)

if (run_orthology) {
  if (!requireNamespace("babelgene", quietly = TRUE)) {
    stop("Install 'babelgene' or set run_orthology <- FALSE.")
  }
  if (run_identity) {
    dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
    aln_pkg <- if (requireNamespace("pwalign", quietly = TRUE)) "pwalign" else
      if (requireNamespace("Biostrings", quietly = TRUE)) "Biostrings" else
        stop("BiocManager::install('pwalign'), or set run_identity <- FALSE")
  }
  
  safe_orthologs <- function(genes, human = FALSE, top = TRUE) {
    genes <- unique(na.omit(genes[nzchar(as.character(genes))]))
    if (length(genes) == 0) {
      return(tibble(symbol = character(), human_symbol = character(), support_n = numeric()))
    }
    res <- tryCatch(
      babelgene::orthologs(genes = genes, species = "mouse", human = human,
                           min_support = 3, top = top) %>% as_tibble(),
      error = function(e) tibble()
    )
    if (nrow(res) == 0) {
      return(tibble(symbol = character(), human_symbol = character(), support_n = numeric()))
    }
    res %>% transmute(symbol = as.character(symbol),
                      human_symbol = as.character(human_symbol),
                      support_n = as.numeric(support_n))
  }
  
  mgi_aliases <- c(
    "Tf" = "Trf", "Ca2" = "Car2", "Ca6" = "Car6", "Gpi" = "Gpi1",
    "H1-2" = "Hist1h1c", "H3-5" = "H3f3c", "Atp5f1b" = "Atp5b",
    "Rab7a" = "Rab7", "Pea15" = "Pea15a", "Supt6h" = "Supt6", "Prp4k" = "Prpf4b"
  )
  
  m2h_direct <- safe_orthologs(orth_tab$gene, human = FALSE, top = TRUE)
  hits_direct <- orth_tab %>%
    select(accession, gene) %>%
    inner_join(m2h_direct, by = c("gene" = "symbol"), relationship = "many-to-many") %>%
    select(accession, human = human_symbol, support_n)
  
  unmatched <- orth_tab %>% filter(!accession %in% hits_direct$accession)
  hits_alias <- tibble(accession = character(), human = character(), support_n = numeric())
  if (nrow(unmatched) > 0) {
    alias_df <- unmatched %>%
      transmute(accession, alias = unname(mgi_aliases[gene])) %>%
      filter(!is.na(alias))
    if (nrow(alias_df) > 0) {
      m2h_alias <- safe_orthologs(alias_df$alias, human = FALSE, top = TRUE)
      hits_alias <- alias_df %>%
        inner_join(m2h_alias, by = c("alias" = "symbol"), relationship = "many-to-many") %>%
        select(accession, human = human_symbol, support_n)
    }
  }
  
  hits_orgdb <- tibble(accession = character(), human = character(), support_n = numeric())
  still_unmatched <- orth_tab %>%
    filter(!accession %in% c(hits_direct$accession, hits_alias$accession))
  if (nrow(still_unmatched) > 0 && requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
    sym_map <- suppressMessages(AnnotationDbi::select(
      org.Mm.eg.db::org.Mm.eg.db,
      keys = unique(still_unmatched$gene),
      keytype = "ALIAS", columns = "SYMBOL"
    )) %>% as_tibble() %>% filter(!is.na(SYMBOL)) %>% distinct()
    if (nrow(sym_map) > 0) {
      m2h_org <- safe_orthologs(sym_map$SYMBOL, human = FALSE, top = TRUE)
      hits_orgdb <- still_unmatched %>%
        select(accession, gene) %>%
        inner_join(sym_map, by = c("gene" = "ALIAS"), relationship = "many-to-many") %>%
        inner_join(m2h_org, by = c("SYMBOL" = "symbol"), relationship = "many-to-many") %>%
        select(accession, human = human_symbol, support_n)
    }
  }
  
  all_m2h <- bind_rows(hits_direct, hits_alias, hits_orgdb) %>% distinct()
  
  h2m_raw <- safe_orthologs(unique(all_m2h$human), human = TRUE, top = FALSE)
  h2m_rev <- safe_orthologs(unique(h2m_raw$symbol), human = FALSE, top = TRUE)
  h2m     <- h2m_raw %>% semi_join(h2m_rev, by = c("symbol", "human_symbol"))
  
  orth_acc <- orth_tab %>%
    select(accession) %>%
    left_join(all_m2h, by = "accession", relationship = "many-to-many") %>%
    group_by(accession) %>%
    summarise(
      human_genes = paste(sort(unique(na.omit(human))), collapse = ";"),
      n_human     = n_distinct(na.omit(human)),
      support_n   = suppressWarnings(max(support_n, na.rm = TRUE)),
      .groups     = "drop"
    ) %>%
    mutate(
      n_mouse_per_human = map_int(str_split(human_genes, ";"), function(h)
        if (all(h == "")) 0L else n_distinct(h2m$symbol[h2m$human_symbol %in% h])),
      Orthology = case_when(
        n_human == 0 ~ "No human ortholog",
        n_human == 1 & n_mouse_per_human <= 1 ~ "1:1",
        n_human >  1 & n_mouse_per_human <= 1 ~ "1:many",
        n_human == 1 & n_mouse_per_human >  1 ~ "many:1",
        TRUE ~ "many:many"
      ),
      support_n = ifelse(is.finite(support_n), support_n, NA_real_)
    )
  
  # Sequences from UniProt (cached in CACHE_DIR), then a global alignment
  read_fasta <- function(txt) {
    if (length(txt) == 0 || !any(startsWith(txt, ">"))) return(NULL)
    starts <- which(startsWith(txt, ">"))
    ends <- c(starts[-1] - 1, length(txt))
    tibble(header = txt[starts],
           seq = map2_chr(starts, ends, ~ paste(txt[(.x + 1):.y][.x < .y], collapse = "")))
  }
  uniprot_get <- function(url, cache_file) {
    if (file.exists(cache_file)) return(readLines(cache_file, warn = FALSE))
    txt <- tryCatch(readLines(url, warn = FALSE), error = function(e) character())
    Sys.sleep(0.3)
    if (length(txt) > 0) writeLines(txt, cache_file)
    txt
  }
  mouse_seq <- function(acc) {
    f <- read_fasta(uniprot_get(paste0("https://rest.uniprot.org/uniprotkb/", acc, ".fasta"),
                                file.path(CACHE_DIR, paste0("mouse_", acc, ".fasta"))))
    if (is.null(f)) NA_character_ else f$seq[1]
  }
  human_entry <- function(symbol) {   # reviewed (Swiss-Prot) human entry of a gene symbol
    q <- URLencode(paste0("gene_exact:", symbol, " AND organism_id:9606 AND reviewed:true"), reserved = TRUE)
    f <- read_fasta(uniprot_get(paste0("https://rest.uniprot.org/uniprotkb/search?query=", q, "&format=fasta&size=5"),
                                file.path(CACHE_DIR, paste0("human_", symbol, ".fasta"))))
    if (is.null(f)) return(tibble(human_acc = NA_character_, human_seq = NA_character_))
    exact <- which(str_detect(f$header, paste0("GN=", symbol, "( |$)")))   # primary gene name
    i <- if (length(exact) > 0) exact[1] else 1
    tibble(human_acc = str_match(f$header[i], "^>\\w+\\|([^|]+)\\|")[, 2], human_seq = f$seq[i])
  }
  identity_pct <- function(a, b) {   # identical positions / (aligned positions + internal gaps)
    if (is.na(a) || is.na(b)) return(NA_real_)
    aln <- getExportedValue(aln_pkg, "pairwiseAlignment")(
      Biostrings::AAString(a), Biostrings::AAString(b), type = "global",
      substitutionMatrix = "BLOSUM62", gapOpening = 10, gapExtension = 0.5)
    getExportedValue(aln_pkg, "pid")(aln, type = "PID1")
  }
  
  message("Human orthology of ", nrow(orth_tab), " proteins ...")
  orth_tab <- orth_tab %>%
    select(accession, gene, acc_main) %>%
    left_join(orth_acc %>% select(accession, human_genes, Orthology, support_n), by = "accession") %>%
    mutate(human_acc = NA_character_, identity = NA_real_)
  
  if (run_identity) {
    message("  aligning against UniProt (sequences cached in ", CACHE_DIR, ") ...")
    orth_tab <- orth_tab %>%
      mutate(mouse_seq = map_chr(acc_main, mouse_seq),
             # with several human orthologs, the first (alphabetical) one is aligned
             human_gene = ifelse(is.na(human_genes) | human_genes == "", NA,
                                 str_split_fixed(human_genes, ";", 2)[, 1]),
             h = map(human_gene, ~ if (is.na(.x)) tibble(human_acc2 = NA_character_, human_seq = NA_character_)
                     else rename(human_entry(.x), human_acc2 = human_acc))) %>%
      unnest(h) %>%
      mutate(human_acc = human_acc2,
             identity  = map2_dbl(mouse_seq, human_seq, identity_pct))
  }
  orth_tab <- orth_tab %>%
    select(accession, gene, acc_main, human_genes, Orthology, support_n, human_acc, identity)
}

orth_cols <- orth_tab %>%
  transmute(accession,
            `Human ortholog` = ifelse(is.na(Orthology) | human_genes == "", "None", human_genes),
            Orthology = ifelse(is.na(Orthology), "No human ortholog", Orthology),
            `Identity (%)` = round(identity, 1))


# EXCEL TABLES

header_style <- createStyle(textDecoration = "bold")
fold_change  <- function(lfc) round(ifelse(lfc >= 0, 2^lfc, -1 / 2^lfc), 2)   # decreases as -1/FC

all_tested <- res %>%
  left_join(orth_cols, by = "accession") %>%
  transmute(UniProt = accession,
            `Protein name` = protein_desc,
            `Gene name` = gene_name,
            Peptides = peptide_count,
            `Unique peptides` = unique_peptides,
            `Fold change` = fold_change(logFC),
            `Log2 fold change` = round(logFC, 2),
            `p-value` = fmt_p(P.Value),
            FDR = fmt_p(adj.P.Val),
            Regulation = case_when(significance == "UP" ~ "UP-REGULATED",
                                   significance == "DOWN" ~ "DOWN-REGULATED",
                                   TRUE ~ "Not significant"),
            `Human ortholog`, Orthology, `Identity (%)`)
if (!run_identity) all_tested <- select(all_tested, -`Identity (%)`)

log2_table <- data.frame(UniProt = rownames(log_test), `Gene name` = annot_test$gene_name,
                         round(log_test, 4), check.names = FALSE)
sample_table <- tibble(Sample = colnames(log_test),
                       Group = group_labels[match(as.character(group), group_codes)],
                       Replicate = rep_label)

wb <- createWorkbook()
addWorksheet(wb, "Summary");          writeData(wb, "Summary", summary_table, headerStyle = header_style)
addWorksheet(wb, "Filtering_log");    writeData(wb, "Filtering_log", filtering_log, headerStyle = header_style)
addWorksheet(wb, "Removed_proteins"); writeData(wb, "Removed_proteins",
                                                if (nrow(removed_proteins) > 0) removed_proteins else tibble(Note = "None"),
                                                headerStyle = header_style)
addWorksheet(wb, "Diabetic_vs_Nondiabetic_3m")
writeData(wb, "Diabetic_vs_Nondiabetic_3m", all_tested, headerStyle = header_style)
freezePane(wb, "Diabetic_vs_Nondiabetic_3m", firstRow = TRUE)
addWorksheet(wb, "Presence_absence")
writeData(wb, "Presence_absence", if (nrow(presence_absence) > 0) presence_absence else tibble(Note = "None"),
          headerStyle = header_style)
addWorksheet(wb, "Log2_abundance"); writeData(wb, "Log2_abundance", log2_table, headerStyle = header_style)
addWorksheet(wb, "Samples");        writeData(wb, "Samples", sample_table, headerStyle = header_style)
saveWorkbook(wb, file.path(OUT_DIR, "Supplementary_all_tested_proteins.xlsx"), overwrite = TRUE)

# Supplementary orthology table. The sheet names and the Orthology levels match the
# tear fluid file, because script 3 reads both and compares them.
if (run_orthology) {
  rodent_family <- function(g) case_when(   # gene families expanded in rodents
    str_detect(g, "^Obp") ~ "Odorant-binding protein (lipocalin)",
    str_detect(g, "^Mup") ~ "Major urinary protein (lipocalin)",
    str_detect(g, "^Esp\\d") ~ "Exocrine-gland secreted peptide",
    str_detect(g, "^Scgb(1b|2b)") ~ "Androgen-binding protein (secretoglobin)",
    TRUE ~ NA_character_)
  orth_text <- c("1:1" = "One mouse gene, one human gene",
                 "1:many" = "One mouse gene, several human genes",
                 "many:1" = "Several mouse genes, one human gene",
                 "many:many" = "Several mouse and human genes",
                 "No human ortholog" = "No human ortholog")
  
  all_df <- orth_tab %>%
    mutate(Orthology = ifelse(is.na(Orthology), "No human ortholog", Orthology)) %>%
    left_join(res %>% select(accession, protein_desc, peptide_count, unique_peptides, logFC,
                             adj.P.Val, significance), by = "accession")
  
  all_tab <- all_df %>%
    arrange(significance, factor(Orthology, levels = orth_levels), gene) %>%
    transmute(UniProt = accession, `Protein name` = protein_desc, `Gene name` = gene,
              Peptides = peptide_count, `Unique peptides` = unique_peptides,
              `Diabetic vs non-diabetic, 3 months` = as.character(significance),
              `Log2 fold change (3 months)` = round(logFC, 2), `FDR (3 months)` = fmt_p(adj.P.Val),
              Orthology, `Orthology (meaning)` = unname(orth_text[Orthology]),
              `Human ortholog(s)` = ifelse(is.na(human_genes) | human_genes == "", "None", human_genes),
              `Human UniProt (aligned)` = human_acc,
              `Orthology support (n sources)` = support_n,
              `Identity (%)` = round(identity, 1),
              `Rodent-expanded family` = rodent_family(gene))
  if (!run_identity) all_tab <- select(all_tab, -`Human UniProt (aligned)`, -`Identity (%)`)
  
  summary_all <- all_df %>% summarise(
    Set = "All tested vitreous proteins",
    Proteins = n(),
    `1:1 (%)` = round(100 * mean(Orthology == "1:1"), 1),
    `1:many or many:many (%)` = round(100 * mean(Orthology %in% c("1:many", "many:many")), 1),
    `many:1 (%)` = round(100 * mean(Orthology == "many:1"), 1),
    `No human ortholog (%)` = round(100 * mean(Orthology == "No human ortholog"), 1),
    `Median identity (%)` = round(median(identity, na.rm = TRUE), 1),
    `Identity >= 80% (%)` = round(100 * mean(identity >= 80, na.rm = TRUE), 1))
  if (!run_identity) summary_all <- select(summary_all, -`Median identity (%)`, -`Identity >= 80% (%)`)
  
  wb <- createWorkbook()
  addWorksheet(wb, "Summary");      writeData(wb, "Summary", summary_all, headerStyle = header_style)
  addWorksheet(wb, "All_proteins"); writeData(wb, "All_proteins", all_tab, headerStyle = header_style)
  freezePane(wb, "All_proteins", firstRow = TRUE)
  saveWorkbook(wb, file.path(TRANS_DIR, "Supplementary_orthology_all_proteins.xlsx"), overwrite = TRUE)
  print(as.data.frame(summary_all))
}


# FIGURES

theme_pub <- function(base_size = base_pt) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(axis.text = element_text(color = "black", size = base_size - 1),
          axis.title = element_text(face = "bold"),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          legend.title = element_text(face = "bold", size = base_size - 1),
          legend.text = element_text(size = base_size - 1),
          legend.key.size = unit(3, "mm"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = base_size - 1),
          plot.margin = margin(2, 2, 2, 2, "mm"))
}

save_fig <- function(p, stem, width_mm, height_mm) {
  f <- file.path(FIG_DIR, stem)
  ggsave(paste0(f, ".pdf"), p, width = width_mm, height = height_mm, units = "mm", device = pdf_device)
  ggsave(paste0(f, ".tiff"), p, width = width_mm, height = height_mm, units = "mm",
         dpi = tiff_dpi, compression = "lzw")
  ggsave(paste0(f, ".png"), p, width = width_mm, height = height_mm, units = "mm", dpi = 300)
}

# Volcano plot
r <- res %>% mutate(label = unique_labels(gene_name, accession))
n_cat <- table(factor(r$significance, levels = names(col_regul)))
legend_labels <- setNames(paste0(names(col_regul), " (n = ", as.integer(n_cat), ")"), names(col_regul))
label_df <- r %>% filter(significance != "Not significant")

p_volcano <- ggplot(r, aes(logFC, -log10(adj.P.Val), color = significance)) +
  geom_point(alpha = 0.8, size = 1, stroke = 0) +
  geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", linewidth = 0.3) +
  geom_hline(yintercept = -log10(fdr_threshold), linetype = "dashed", linewidth = 0.3) +
  geom_text_repel(data = label_df, aes(label = label), size = label_mm, fontface = "italic",
                  family = font_family, show.legend = FALSE, max.overlaps = 30,
                  segment.size = 0.2, min.segment.length = 0, box.padding = 0.3) +
  scale_color_manual(values = col_regul, labels = legend_labels, drop = FALSE) +
  labs(x = expression(log[2]~fold~change), y = expression(-log[10]~FDR), color = NULL) +
  theme_pub() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))
save_fig(p_volcano, "volcano_vitreous_Diabetic_vs_Nondiabetic_3m", mm_onehalf, 100)

# PCA (diabetic vs non-diabetic, 3 months)
m <- log_test[complete.cases(log_test), , drop = FALSE]
m <- m[apply(m, 1, var) > 0, , drop = FALSE]
# scale. = FALSE: the matrix is already log2, so a protein's spread is meaningful.
# Unit-scaling would give a protein that varies 2% the same weight as one that
# varies 8-fold, letting flat, noisy proteins drive the components.
pca <- prcomp(t(m), center = TRUE, scale. = FALSE)
var_pc <- summary(pca)$importance[2, 1:2] * 100

df <- as.data.frame(pca$x[, 1:2]) %>%
  mutate(Condition = factor(group_labels[match(as.character(group), group_codes)], levels = group_labels),
         Replicate = rep_label)

p_pca <- ggplot(df, aes(PC1, PC2, fill = Condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.25) +
  geom_point(shape = 22, size = 2.2, color = "black", stroke = 0.3) +   # square = 3 months, as in tear fluid
  geom_text_repel(aes(label = Replicate), size = label_mm, family = font_family,
                  min.segment.length = Inf, box.padding = 0.15, point.padding = 0.1,
                  seed = 1, show.legend = FALSE) +
  scale_fill_manual(values = setNames(unname(col_disease), group_labels)) +
  labs(x = paste0("PC1 (", round(var_pc[1], 1), "%)"), y = paste0("PC2 (", round(var_pc[2], 1), "%)"),
       fill = NULL) +
  theme_pub() + theme(legend.position = "top")
save_fig(p_pca, "PCA_vitreous_D3_vs_ND3", mm_single, 80)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info_vitreous.txt"))
