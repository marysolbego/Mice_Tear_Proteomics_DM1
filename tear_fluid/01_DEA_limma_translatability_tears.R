required <- c("tidyverse", "openxlsx", "ggrepel", "limma", "ComplexHeatmap", "circlize")
missing_pkg <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg) > 0) stop("Install these packages first: ", paste(missing_pkg, collapse = ", "))

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(openxlsx)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
})

# Folders
raw_dir   <- "Raw_data_proteins"
if (!dir.exists(raw_dir)) stop("Folder '", raw_dir, "' not found")
OUT_DIR   <- "results_limma"
FIG_DIR   <- file.path(OUT_DIR, "figures")
TRANS_DIR <- file.path(OUT_DIR, "translatability")
CACHE_DIR <- file.path(TRANS_DIR, "sequence_cache")   # UniProt sequences, downloaded once
for (d in c(OUT_DIR, FIG_DIR, TRANS_DIR, CACHE_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Statistical parameters
fdr_threshold   <- 0.05        # Benjamini-Hochberg FDR
lfc_threshold   <- log2(1.5)   # fold change > 1.5
min_valid_group <- 2           # non-zero pools required in every group (of 3)

# Tables and figures
n_best            <- 5         
volcano_highlight <- c("Pdia3")  
main_contrast     <- "Diabetic_vs_Nondiabetic_1m"   

run_orthology <- TRUE


mm_single <- 90; mm_onehalf <- 140; mm_double <- 190
base_pt   <- 8
label_mm  <- 7 / ggplot2::.pt
tiff_dpi  <- 1000
font_family <- "sans"
pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"


col_disease <- c("Non-diabetic" = "#7FBF7B", "Diabetic" = "#9970AB")
col_time    <- c("1 month" = "#E08214", "3 months" = "#404040")
shape_time  <- c("1 month" = 16, "3 months" = 15)
col_regul   <- c("UP" = "#B2182B", "DOWN" = "#2166AC", "Not significant" = "#BDBDBD")
col_zscore  <- colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B"))
col_orth    <- c("1:1" = "#2166AC", "1:many" = "#67A9CF", "many:1" = "#67A9CF",
                 "many:many" = "#D1E5F0", "No human ortholog" = "#B2182B")

group_levels <- c("Control_1_mes", "STZ_1_mes", "Control_3_meses", "STZ_3_meses")
group_codes  <- c("ND1", "D1", "ND3", "D3")
group_labels <- c("Non-diabetic 1 month", "Diabetic 1 month",
                  "Non-diabetic 3 months", "Diabetic 3 months")
group_short  <- c("ND 1 mo", "D 1 mo", "ND 3 mo", "D 3 mo")



to_num <- function(x) as.numeric(str_replace(as.character(x), ",", "."))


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

parts <- map(file.path(raw_dir, c("Control_1_mes_vs_STZ_1_mes_Total_proteins.csv",
                                  "Control_3_meses_vs_STZ_3_meses_Total_proteins.csv")),
             read_progenesis)
annot <- parts[[1]]$annot
abund <- bind_cols(map(parts, ~ .x$abund[annot$accession, , drop = FALSE]))
rownames(abund) <- annot$accession

samples <- read_csv(file.path(raw_dir, "sample_sheet.csv"), show_col_types = FALSE) %>%
  filter(!is.na(muestra), muestra != "")
missing_samples <- setdiff(samples$muestra, colnames(abund))
if (length(missing_samples) > 0) stop("Samples not found in data: ", paste(missing_samples, collapse = ", "))
abund <- abund[, samples$muestra]

group <- factor(group_codes[match(samples$condition, group_levels)], levels = group_codes)
if (any(is.na(group))) stop("Unknown condition names in sample_sheet.csv")
rep_label <- paste0("N", ave(seq_along(group), group, FUN = seq_along))   # pool N1-N3
disease <- factor(ifelse(group %in% c("ND1", "ND3"), "Non-diabetic", "Diabetic"),
                  levels = c("Non-diabetic", "Diabetic"))
time_f  <- factor(ifelse(group %in% c("ND1", "D1"), "1 month", "3 months"),
                  levels = c("1 month", "3 months"))

# Gene and protein names from the UniProt description
annot <- annot %>%
  mutate(gene_name = str_remove(str_extract(description, "GN=\\S+"), "GN="),
         gene_name = ifelse(is.na(gene_name), accession, gene_name),
         protein_desc = str_trim(str_remove(description, " OS=.*")))

# Keep proteins with at least one unique peptide 
keep <- annot$unique_peptides > 0 & !str_detect(toupper(annot$accession), "REVERSE")
annot <- annot[keep, ]
abund <- abund[keep, ]

# log2 transformation; zeros are missing values
log_mat <- as.matrix(abund)
log_mat[log_mat <= 0] <- NA
log_mat <- log2(log_mat)


valid_per_group <- sapply(levels(group), function(g) rowSums(!is.na(log_mat[, group == g, drop = FALSE])))
testable <- apply(valid_per_group, 1, function(v) all(v >= min_valid_group))
log_test   <- log_mat[testable, ]
annot_test <- annot[testable, ]
message("Proteins tested with limma: ", sum(testable), " of ", nrow(log_mat))

# Detected in one group and absent in the other 
pa_pairs <- list(c("ND1", "D1"), c("ND3", "D3"), c("ND1", "ND3"), c("D1", "D3"))
presence_absence <- map_dfr(pa_pairs, function(p) {
  a <- valid_per_group[, p[1]]; b <- valid_per_group[, p[2]]
  idx <- which((a == 0 & b >= min_valid_group) | (b == 0 & a >= min_valid_group))
  if (length(idx) == 0) return(NULL)
  lab <- group_labels[match(p, group_codes)]
  tibble(Comparison = paste(lab[2], "vs", lab[1]),
         UniProt = annot$accession[idx],
         `Protein name` = annot$protein_desc[idx],
         `Gene name` = annot$gene_name[idx],
         `Pools detected (reference)` = a[idx],
         `Pools detected (comparison)` = b[idx],
         `Detected in` = ifelse(a[idx] == 0, lab[2], lab[1]))
})


# LIMMA MODEL


design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

contrast_matrix <- makeContrasts(
  Diabetic_vs_Nondiabetic_1m = D1 - ND1,
  Diabetic_vs_Nondiabetic_3m = D3 - ND3,
  Diabetic_signature         = (D1 + D3) / 2 - (ND1 + ND3) / 2,   # 1 and 3 months combined
  Time_Nondiabetic           = ND3 - ND1,
  Time_Diabetic              = D3 - D1,
  levels = design)

contrast_titles <- c(
  Diabetic_vs_Nondiabetic_1m = "Diabetic vs Non-diabetic (1 month)",
  Diabetic_vs_Nondiabetic_3m = "Diabetic vs Non-diabetic (3 months)",
  Diabetic_signature         = "Diabetic signature (1 and 3 months combined)",
  Time_Nondiabetic           = "3 vs 1 month (Non-diabetic)",
  Time_Diabetic              = "3 vs 1 month (Diabetic)")

fit  <- lmFit(log_test, design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix), trend = TRUE, robust = TRUE)


# RESULTS


results <- map(colnames(contrast_matrix), function(cn) {
  topTable(fit2, coef = cn, number = Inf, adjust.method = "BH", sort.by = "none") %>%
    rownames_to_column("accession") %>%
    left_join(annot_test %>% select(accession, gene_name, protein_desc, peptide_count, unique_peptides),
              by = "accession") %>%
    mutate(significance = case_when(
      adj.P.Val < fdr_threshold & logFC >  lfc_threshold ~ "UP",
      adj.P.Val < fdr_threshold & logFC < -lfc_threshold ~ "DOWN",
      TRUE ~ "Not significant"),
      significance = factor(significance, levels = c("UP", "DOWN", "Not significant"))) %>%
    arrange(P.Value)
}) %>% set_names(colnames(contrast_matrix))

summary_table <- map_dfr(names(results), function(cn) {
  r <- results[[cn]]
  tibble(Contrast = contrast_titles[[cn]], `Proteins tested` = nrow(r),
         UP = sum(r$significance == "UP"), DOWN = sum(r$significance == "DOWN"))
})
print(summary_table)


# 4. HUMAN ORTHOLOGY AND SEQUENCE IDENTITY


# Mouse symbols have only the first letter in capitals
mouse_symbol <- function(g) ifelse(g == toupper(g) & str_detect(g, "[A-Z]{2}"), str_to_title(g), g)

orth_tab <- annot_test %>%
  transmute(accession, gene = mouse_symbol(gene_name),
            acc_main = str_remove(str_split_fixed(accession, ";", 2)[, 1], "-\\d+$"),
            human_genes = NA_character_, Orthology = NA_character_, support_n = NA_real_,
            human_acc = NA_character_, identity = NA_real_)

if (run_orthology) {
  if (!requireNamespace("babelgene", quietly = TRUE)) stop("install.packages('babelgene'), or set run_orthology <- FALSE")
  aln_pkg <- if (requireNamespace("pwalign", quietly = TRUE)) "pwalign" else
    if (requireNamespace("Biostrings", quietly = TRUE)) "Biostrings" else
      stop("BiocManager::install('pwalign'), or set run_orthology <- FALSE")
  
  # Orthology
  m2h <- babelgene::orthologs(genes = unique(orth_tab$gene), species = "mouse", human = FALSE) %>%
    as_tibble() %>% select(mouse = symbol, human = human_symbol, support_n)
  # all mouse genes of each human ortholog (to detect many:1)
  h2m <- babelgene::orthologs(genes = unique(m2h$human), species = "mouse", human = TRUE) %>%
    as_tibble() %>% select(human = human_symbol, mouse = symbol)
  
  orth_gene <- orth_tab %>%
    distinct(gene) %>%
    left_join(m2h, by = c("gene" = "mouse"), relationship = "many-to-many") %>%
    group_by(gene) %>%
    summarise(human_genes = paste(sort(unique(na.omit(human))), collapse = ";"),
              n_human = n_distinct(na.omit(human)),
              support_n = suppressWarnings(max(support_n, na.rm = TRUE)), .groups = "drop") %>%
    mutate(n_mouse_per_human = map_int(str_split(human_genes, ";"), function(h)
      if (all(h == "")) 0L else n_distinct(h2m$mouse[h2m$human %in% h])),
      Orthology = case_when(
        n_human == 0 ~ "No human ortholog",
        n_human == 1 & n_mouse_per_human <= 1 ~ "1:1",
        n_human > 1 & n_mouse_per_human <= 1 ~ "1:many",
        n_human == 1 & n_mouse_per_human > 1 ~ "many:1",
        TRUE ~ "many:many"),
      support_n = ifelse(is.finite(support_n), support_n, NA))
  
  # Sequences from UniProt (saved in CACHE_DIR; later runs work offline)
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
  
  message("Human orthology of ", nrow(orth_tab), " proteins (UniProt sequences cached in ", CACHE_DIR, ") ...")
  orth_tab <- orth_tab %>%
    select(accession, gene, acc_main) %>%
    left_join(orth_gene %>% select(gene, human_genes, Orthology, support_n), by = "gene") %>%
    mutate(mouse_seq = map_chr(acc_main, mouse_seq),
           # if there are several human orthologs, the first (alphabetical) is aligned
           human_gene = ifelse(human_genes == "", NA, str_split_fixed(human_genes, ";", 2)[, 1]),
           h = map(human_gene, ~ if (is.na(.x)) tibble(human_acc = NA_character_, human_seq = NA_character_)
                   else human_entry(.x))) %>%
    unnest(h) %>%
    mutate(identity = map2_dbl(mouse_seq, human_seq, identity_pct)) %>%
    select(accession, gene, acc_main, human_genes, Orthology, support_n, human_acc, identity)
}

orth_cols <- orth_tab %>%
  transmute(accession,
            `Human ortholog` = ifelse(is.na(Orthology), NA,
                                      ifelse(human_genes == "", "None", human_genes)),
            `Identity (%)` = round(identity, 1))


# TABLES


header_style <- createStyle(textDecoration = "bold")
fold_change  <- function(lfc) round(ifelse(lfc >= 0, 2^lfc, -1 / 2^lfc), 2)   # decreases as -1/FC


article_columns <- function(df, up_label, down_label, p_value = FALSE) {
  out <- df %>%
    left_join(orth_cols, by = "accession") %>%
    transmute(UniProt = accession,
              `Protein name` = protein_desc,
              `Gene name` = gene_name,
              Peptides = peptide_count,
              `Unique peptides` = unique_peptides,
              `Fold change` = fold_change(logFC),
              `Log2 fold change` = round(logFC, 2),
              `p-value` = signif(P.Value, 3),
              FDR = signif(adj.P.Val, 3),
              Regulation = case_when(significance == "UP" ~ up_label,
                                     significance == "DOWN" ~ down_label,
                                     TRUE ~ "Not significant"),
              `Human ortholog`, `Identity (%)`)
  if (p_value) out else select(out, -`p-value`)
}


significant <- function(r) {
  r %>% filter(significance != "Not significant") %>%
    arrange(significance, adj.P.Val, desc(abs(logFC)))
}

tables <- list()

# Diabetes
diabetes_tables <- c(Diabetic_signature         = "Diabetic_signature",
                     Diabetic_vs_Nondiabetic_1m = "Diabetic_vs_Nondiabetic_1m",
                     Diabetic_vs_Nondiabetic_3m = "Diabetic_vs_Nondiabetic_3m")
for (tb in names(diabetes_tables)) {
  tables[[tb]] <- article_columns(significant(results[[diabetes_tables[[tb]]]]),
                                  "UP-REGULATED", "DOWN-REGULATED")
}

diabetes_sig <- unique(unlist(map(diabetes_tables, ~ significant(results[[.x]])$accession)))
time_tables <- c(`Non-diabetic` = "Time_Nondiabetic", Diabetic = "Time_Diabetic")
tables[["With_time_only"]] <- map_dfr(names(time_tables), function(cond) {
  hits <- significant(results[[time_tables[[cond]]]]) %>% filter(!accession %in% diabetes_sig)
  article_columns(hits, "INCREASED WITH TIME", "DECREASED WITH TIME") %>%
    mutate(Condition = cond, .before = 1)
})

# Tables.xlsx
wb <- createWorkbook()
for (tb in c("With_time_only", "Diabetic_signature",
             "Diabetic_vs_Nondiabetic_1m", "Diabetic_vs_Nondiabetic_3m")) {
  addWorksheet(wb, tb)
  writeData(wb, tb, if (nrow(tables[[tb]]) > 0) tables[[tb]] else tibble(Note = "No significant proteins"),
            headerStyle = header_style)
  freezePane(wb, tb, firstRow = TRUE)
}
saveWorkbook(wb, file.path(OUT_DIR, "Tables.xlsx"), overwrite = TRUE)

# Supplementary table: every tested protein in every comparison (significant first)
supp_sheets <- c(Diabetic_vs_Nondiabetic_1m = "Diabetic_vs_Nondiabetic_1m",
                 Diabetic_vs_Nondiabetic_3m = "Diabetic_vs_Nondiabetic_3m",
                 Diabetic_signature         = "Diabetic_signature",
                 Nondiabetic_3m_vs_1m       = "Time_Nondiabetic",
                 Diabetic_3m_vs_1m          = "Time_Diabetic")
log2_table <- data.frame(UniProt = rownames(log_test), `Gene name` = annot_test$gene_name,
                         round(log_test, 4), check.names = FALSE)
sample_table <- tibble(Sample = colnames(log_test), Group = group_labels[match(as.character(group), group_codes)],
                       Pool = rep_label)

wb <- createWorkbook()
addWorksheet(wb, "Summary")   # number of proteins tested, up and down in each comparison
writeData(wb, "Summary", summary_table, headerStyle = header_style)
for (sh in names(supp_sheets)) {
  is_time <- str_ends(sh, "3m_vs_1m")
  tab <- results[[supp_sheets[[sh]]]] %>%
    arrange(significance, adj.P.Val, P.Value) %>%
    article_columns(if (is_time) "INCREASED WITH TIME" else "UP-REGULATED",
                    if (is_time) "DECREASED WITH TIME" else "DOWN-REGULATED", p_value = TRUE)
  addWorksheet(wb, sh)
  writeData(wb, sh, tab, headerStyle = header_style)
  freezePane(wb, sh, firstRow = TRUE)
}
addWorksheet(wb, "Presence_absence")
writeData(wb, "Presence_absence", if (nrow(presence_absence) > 0) presence_absence else tibble(Note = "None"),
          headerStyle = header_style)
addWorksheet(wb, "Log2_abundance"); writeData(wb, "Log2_abundance", log2_table, headerStyle = header_style)
addWorksheet(wb, "Samples");        writeData(wb, "Samples", sample_table, headerStyle = header_style)
saveWorkbook(wb, file.path(OUT_DIR, "Supplementary_all_tested_proteins.xlsx"), overwrite = TRUE)

string_accession <- function(groups) {
  map_chr(str_split(groups, ";"), function(accs) {
    base <- str_remove(accs, "-\\d+$")
    swiss <- base[str_detect(base, "^[OPQ][0-9][A-Z0-9]{3}[0-9]$")]
    if (length(swiss) > 0) swiss[1] else base[1]
  })
}
wb <- createWorkbook()
for (cn in c("Diabetic_vs_Nondiabetic_1m", "Diabetic_signature")) {
  addWorksheet(wb, cn)
  writeData(wb, cn, significant(results[[cn]]) %>%
              transmute(UniProt = accession, `Gene name` = gene_name,
                        `STRING accession` = string_accession(accession),
                        `Log2 fold change` = round(logFC, 2), FDR = signif(adj.P.Val, 3),
                        Regulation = significance),
            headerStyle = header_style)
}
addWorksheet(wb, "Background")
writeData(wb, "Background", annot_test %>%
            transmute(UniProt = accession, `Gene name` = gene_name,
                      `STRING accession` = string_accession(accession)) %>%
            distinct(`STRING accession`, .keep_all = TRUE),
          headerStyle = header_style)
saveWorkbook(wb, file.path(OUT_DIR, "STRING_input.xlsx"), overwrite = TRUE)

# Human orthology of all tested proteins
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
  status_of <- function(cn, suffix) results[[cn]] %>%
    transmute(accession, reg = as.character(significance), lfc = logFC, fdr = adj.P.Val) %>%
    rename_with(~ paste0(.x, "_", suffix), -accession)
  
  all_df <- orth_tab %>%
    left_join(annot_test %>% select(accession, protein_desc, peptide_count, unique_peptides), by = "accession") %>%
    left_join(status_of("Diabetic_vs_Nondiabetic_1m", "1m"), by = "accession") %>%
    left_join(status_of("Diabetic_signature", "sig"), by = "accession") %>%
    mutate(Set = ifelse(reg_1m == "Not significant", "Not changed at 1 month",
                        "Changed in diabetic mice at 1 month"))
  
  all_tab <- all_df %>%
    arrange(desc(Set == "Changed in diabetic mice at 1 month"),
            factor(Orthology, levels = names(col_orth)), desc(identity)) %>%
    transmute(UniProt = accession, `Protein name` = protein_desc, `Gene name` = gene,
              Peptides = peptide_count, `Unique peptides` = unique_peptides,
              `Diabetic vs non-diabetic, 1 month` = reg_1m,
              `Log2 fold change (1 month)` = round(lfc_1m, 2), `FDR (1 month)` = signif(fdr_1m, 3),
              `Diabetic signature` = reg_sig,
              `Log2 fold change (diabetic signature)` = round(lfc_sig, 2),
              `FDR (diabetic signature)` = signif(fdr_sig, 3),
              Orthology, `Orthology (meaning)` = unname(orth_text[Orthology]),
              `Human ortholog(s)` = human_genes, `Human UniProt (aligned)` = human_acc,
              `Orthology support (n sources)` = support_n,
              `Identity (%)` = round(identity, 1),
              `Rodent-expanded family` = rodent_family(gene))
  
  summ <- function(d) d %>% summarise(
    Proteins = n(),
    `1:1 (%)` = round(100 * mean(Orthology == "1:1"), 1),
    `1:many or many:many (%)` = round(100 * mean(Orthology %in% c("1:many", "many:many")), 1),
    `many:1 (%)` = round(100 * mean(Orthology == "many:1"), 1),
    `No human ortholog (%)` = round(100 * mean(Orthology == "No human ortholog"), 1),
    `Median identity (%)` = round(median(identity, na.rm = TRUE), 1),
    `Identity >= 80% (%)` = round(100 * mean(identity >= 80, na.rm = TRUE), 1))
  summary_all <- bind_rows(all_df %>% summ() %>% mutate(Set = "All tested proteins"),
                           all_df %>% group_by(Set) %>% summ() %>% ungroup()) %>%
    relocate(Set)
  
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

save_heatmap <- function(ht, stem, width_mm, height_mm) {
  f <- file.path(FIG_DIR, stem); w <- width_mm / 25.4; h <- height_mm / 25.4
  if (identical(pdf_device, "pdf")) pdf(paste0(f, ".pdf"), width = w, height = h)
  else cairo_pdf(paste0(f, ".pdf"), width = w, height = h)
  draw(ht, merge_legend = TRUE); dev.off()
  tiff(paste0(f, ".tiff"), width = w, height = h, units = "in", res = tiff_dpi, compression = "lzw")
  draw(ht, merge_legend = TRUE); dev.off()
  png(paste0(f, ".png"), width = w, height = h, units = "in", res = 300)
  draw(ht, merge_legend = TRUE); dev.off()
}


unique_labels <- function(gene, acc) {
  dup <- duplicated(gene) | duplicated(gene, fromLast = TRUE)
  ifelse(dup, paste0(gene, " (", str_split_fixed(acc, ";", 2)[, 1], ")"), gene)
}
fdr_stars <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "ns")

# Volcano plots 

volcano_plot <- function(cn) {
  r <- results[[cn]] %>% mutate(label = unique_labels(gene_name, accession))
  # labels: top n_best per direction plus volcano_highlight when significant
  label_df <- bind_rows(
    r %>% filter(significance == "UP") %>% slice_min(adj.P.Val, n = n_best, with_ties = FALSE),
    r %>% filter(significance == "DOWN") %>% slice_min(adj.P.Val, n = n_best, with_ties = FALSE),
    r %>% filter(toupper(gene_name) %in% toupper(volcano_highlight), significance != "Not significant")) %>%
    distinct(accession, .keep_all = TRUE)
  # legend with the number of proteins per category
  n_cat <- table(factor(r$significance, levels = names(col_regul)))
  legend_labels <- setNames(paste0(names(col_regul), " (n = ", as.integer(n_cat), ")"), names(col_regul))
  
  ggplot(r, aes(logFC, -log10(adj.P.Val), color = significance)) +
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
}

for (cn in c("Diabetic_vs_Nondiabetic_1m", "Diabetic_vs_Nondiabetic_3m", "Diabetic_signature")) {
  save_fig(volcano_plot(cn), paste0("volcano_", cn), mm_onehalf, 100)
}

# Heatmap

main_hits <- significant(results[[main_contrast]])
main_time <- if (str_detect(main_contrast, "3m")) "3 months" else "1 month"

if (nrow(main_hits) >= 2) {
  idx <- which(time_f == main_time)
  idx <- idx[order(group[idx])]
  z <- t(scale(t(log_test[main_hits$accession, idx, drop = FALSE])))
  rownames(z) <- unique_labels(main_hits$gene_name, main_hits$accession)
  colnames(z) <- paste0(group_short[match(as.character(group[idx]), group_codes)], " ", rep_label[idx])
  grp_lab <- factor(group_labels[match(as.character(group[idx]), group_codes)],
                    levels = intersect(group_labels, group_labels[match(as.character(group[idx]), group_codes)]))
  ha <- HeatmapAnnotation(
    Disease = disease[idx], col = list(Disease = col_disease),
    annotation_name_gp = gpar(fontsize = base_pt - 1, fontface = "bold", fontfamily = font_family),
    annotation_legend_param = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                                   labels_gp = gpar(fontsize = base_pt - 1)),
    simple_anno_size = unit(3, "mm"))
  ht <- Heatmap(z, name = "Z-score", na_col = "grey85", col = col_zscore,
                top_annotation = ha, cluster_columns = FALSE,
                column_split = grp_lab, column_title = NULL, column_gap = unit(1, "mm"),
                clustering_distance_rows = "pearson", clustering_method_rows = "complete",
                row_dend_width = unit(8, "mm"),
                row_names_gp = gpar(fontsize = base_pt - 1, fontface = "italic", fontfamily = font_family),
                column_names_gp = gpar(fontsize = base_pt - 1, fontfamily = font_family),
                heatmap_legend_param = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                                            labels_gp = gpar(fontsize = base_pt - 1),
                                            legend_height = unit(20, "mm")))
  save_heatmap(ht, paste0("heatmap_", main_contrast), mm_single, 30 + 3.2 * nrow(main_hits))
}

# Diabetic signature (95% CI at 1 and 3 months)

sig_hits <- significant(results$Diabetic_signature)

if (nrow(sig_hits) > 0) {
  ci_df <- map_dfr(c(`1 month` = "Diabetic_vs_Nondiabetic_1m", `3 months` = "Diabetic_vs_Nondiabetic_3m"),
                   function(cn) topTable(fit2, coef = cn, number = Inf, sort.by = "none", confint = 0.95) %>%
                     rownames_to_column("accession") %>%
                     filter(accession %in% sig_hits$accession) %>%
                     select(accession, logFC, CI.L, CI.R),
                   .id = "Time") %>%
    left_join(sig_hits %>% transmute(accession, logFC_avg = logFC,
                                     plot_label = unique_labels(gene_name, accession)),
              by = "accession") %>%
    mutate(plot_label = fct_reorder(plot_label, logFC_avg), Time = factor(Time, levels = names(col_time)))
  
  p_ci <- ggplot(ci_df, aes(logFC, plot_label, color = Time, shape = Time)) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", color = "grey60", linewidth = 0.3) +
    geom_errorbar(aes(xmin = CI.L, xmax = CI.R), width = 0.3, orientation = "y",
                  position = position_dodge(width = 0.55), linewidth = 0.35) +
    geom_point(size = 1.6, position = position_dodge(width = 0.55)) +
    scale_color_manual(values = col_time) +
    scale_shape_manual(values = shape_time) +
    labs(x = expression(log[2]~fold~change~"(95% CI)"), y = NULL, color = NULL, shape = NULL) +
    theme_pub() +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "top", legend.margin = margin(0, 0, 0, 0))
  save_fig(p_ci, "diabetic_hits_consistency_CI", mm_single, 20 + 5.5 * nrow(sig_hits))
}

# Individual points

if (nrow(main_hits) > 0) {
  idx <- which(time_f == main_time)
  prot_levels <- unique_labels(main_hits$gene_name, main_hits$accession)
  dots_df <- as.data.frame(log_test[main_hits$accession, idx, drop = FALSE]) %>%
    rownames_to_column("accession") %>%
    pivot_longer(-accession, names_to = "sample", values_to = "log2_abundance") %>%
    mutate(i = match(sample, colnames(log_test)),
           Group = factor(group_short[match(as.character(group[i]), group_codes)], levels = group_short),
           Disease = disease[i]) %>%
    left_join(tibble(accession = main_hits$accession, protein = prot_levels), by = "accession") %>%
    mutate(protein = factor(protein, levels = prot_levels))
  present <- levels(droplevels(dots_df$Group))
  
  brackets <- dots_df %>%
    group_by(protein) %>%
    summarise(ymax = max(log2_abundance, na.rm = TRUE), ymin = min(log2_abundance, na.rm = TRUE), .groups = "drop") %>%
    mutate(span = pmax(ymax - ymin, 0.5),
           label = fdr_stars(main_hits$adj.P.Val[match(protein, prot_levels)]),
           x1 = 1, x2 = length(present),
           y = ymax + 0.10 * span, y_text = ymax + 0.17 * span, y_blank = ymax + 0.30 * span)
  
  p_dots <- ggplot(dots_df, aes(Group, log2_abundance)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.25, color = "black",
                 fun.min = mean, fun.max = mean, na.rm = TRUE) +
    geom_point(aes(fill = Disease), shape = 21, size = 1.6, stroke = 0.3, color = "black",
               position = position_jitter(width = 0.08, height = 0, seed = 1), na.rm = TRUE) +
    geom_segment(data = brackets, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = brackets, aes(x = x1, xend = x1, y = y, yend = y - 0.04 * span), inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = brackets, aes(x = x2, xend = x2, y = y, yend = y - 0.04 * span), inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = brackets, aes(x = (x1 + x2) / 2, y = y_text, label = label), inherit.aes = FALSE,
              size = (base_pt - 1) / ggplot2::.pt, family = font_family, vjust = 0) +
    geom_blank(data = brackets, aes(x = x1, y = y_blank), inherit.aes = FALSE) +
    scale_fill_manual(values = col_disease) +
    facet_wrap(~ protein, scales = "free_y", ncol = 5) +
    labs(x = NULL, y = expression(log[2]~normalized~abundance), fill = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_text(face = "bold.italic"),
          legend.position = "top", legend.margin = margin(0, 0, 0, 0))
  save_fig(p_dots, paste0("individual_points_", main_contrast),
           mm_double * 0.75, 25 + 42 * ceiling(nrow(main_hits) / 5))
}

# Translatability at 1 month

if (run_orthology && nrow(main_hits) > 0) {
  fig_df <- main_hits %>%
    select(accession, gene_name, logFC) %>%
    left_join(orth_tab %>% select(accession, Orthology, identity), by = "accession") %>%
    mutate(label = unique_labels(gene_name, accession),
           Identity = replace_na(identity, 0),          # no human ortholog = 0%
           label = fct_reorder(label, Identity),
           Direction = ifelse(logFC > 0, "Up", "Down"),
           Orthology = factor(Orthology, levels = names(col_orth)))
  
  p_orth <- ggplot(fig_df, aes(Identity, label)) +
    geom_segment(aes(x = 0, xend = Identity, yend = label), linewidth = 0.3, color = "grey60") +
    geom_point(aes(fill = Orthology, shape = Direction), size = 2, stroke = 0.3, color = "black") +
    scale_fill_manual(values = col_orth, drop = TRUE) +
    scale_shape_manual(values = c(Up = 24, Down = 25)) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
    guides(fill = guide_legend(override.aes = list(shape = 21))) +
    labs(x = "Identity with human ortholog (%)", y = NULL, fill = NULL, shape = NULL) +
    theme_pub() +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom", legend.box = "vertical",
          legend.margin = margin(0, 0, 0, 0))
  save_fig(p_orth, paste0("translatability_", main_contrast), mm_single, 30 + 4.5 * nrow(fig_df))
}

# PCA (diabetic vs non-diabetic at 1 month and at 3 months)


for (p in list(c("ND1", "D1"), c("ND3", "D3"))) {
  idx <- which(group %in% p)
  m <- log_test[, idx, drop = FALSE]
  m <- m[complete.cases(m), , drop = FALSE]
  m <- m[apply(m, 1, var) > 0, , drop = FALSE]
  pca <- prcomp(t(m), center = TRUE, scale. = TRUE)
  var_pc <- summary(pca)$importance[2, 1:2] * 100
  
  lbls <- group_labels[match(p, group_codes)]
  df <- as.data.frame(pca$x[, 1:2]) %>%
    mutate(Condition = factor(group_labels[match(as.character(group[idx]), group_codes)], levels = lbls),
           Pool = rep_label[idx])
  
  fill_p  <- setNames(unname(col_disease[ifelse(str_detect(lbls, "^Non-diabetic"), "Non-diabetic", "Diabetic")]), lbls)
  shape_p <- setNames(ifelse(str_detect(lbls, "1 month"), 21, 22), lbls)
  
  p_pca <- ggplot(df, aes(PC1, PC2, fill = Condition, shape = Condition)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.25) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.25) +
    geom_point(size = 2.2, color = "black", stroke = 0.3) +
    geom_text_repel(aes(label = Pool), size = label_mm, family = font_family,
                    min.segment.length = Inf, box.padding = 0.15, point.padding = 0.1, seed = 1, show.legend = FALSE) +
    scale_fill_manual(values = fill_p) +
    scale_shape_manual(values = shape_p) +
    labs(x = paste0("PC1 (", round(var_pc[1], 1), "%)"), y = paste0("PC2 (", round(var_pc[2], 1), "%)"),
         fill = NULL, shape = NULL) +
    theme_pub() + theme(legend.position = "top")
  save_fig(p_pca, paste0("PCA_", p[2], "_vs_", p[1]), mm_single, 80)
}