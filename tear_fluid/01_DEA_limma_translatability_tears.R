required_pkgs <- c("tidyverse", "openxlsx", "ggrepel", "limma", "ComplexHeatmap", "circlize")
missing_pkgs  <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Install the following packages first: ", paste(missing_pkgs, collapse = ", "))
}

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
if (!dir.exists(raw_dir)) stop("Input folder '", raw_dir, "' not found.")
OUT_DIR   <- "results_limma"
FIG_DIR   <- file.path(OUT_DIR, "figures")
TRANS_DIR <- file.path(OUT_DIR, "translatability")
for (d in c(OUT_DIR, FIG_DIR, TRANS_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Filtering and statistical parameters
filter_contaminants <- TRUE       # exclude keratins, digestion enzymes, and BSA/CON__
fdr_threshold       <- 0.05       # Benjamini-Hochberg FDR
lfc_threshold       <- log2(1.5)  # fold change > 1.5
min_valid_group     <- 2          # non-zero pools required in each group (of 3)

# Visualization and orthology options
n_best            <- 5
volcano_highlight <- c("Pdia3")
main_contrast     <- "Diabetic_vs_Nondiabetic_1m"
run_orthology     <- TRUE

mm_single <- 90; mm_onehalf <- 140; mm_double <- 190
base_pt     <- 8
label_mm    <- 7 / ggplot2::.pt
tiff_dpi    <- 1000
font_family <- "sans"
pdf_device  <- if (capabilities("cairo")) cairo_pdf else "pdf"

col_disease <- c("Non-diabetic" = "#7FBF7B", "Diabetic" = "#9970AB")
col_time    <- c("1 month" = "#E08214", "3 months" = "#404040")
shape_time  <- c("1 month" = 16, "3 months" = 15)
col_regul   <- c("UP" = "#B2182B", "DOWN" = "#2166AC", "Not significant" = "#BDBDBD")
col_zscore  <- colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B"))
orth_levels <- c("1:1", "1:many", "many:1", "many:many", "No human ortholog")

group_levels <- c("Control_1_mes", "STZ_1_mes", "Control_3_meses", "STZ_3_meses")
group_codes  <- c("ND1", "D1", "ND3", "D3")
group_labels <- c("Non-diabetic 1 month", "Diabetic 1 month",
                  "Non-diabetic 3 months", "Diabetic 3 months")
group_short  <- c("ND 1 mo", "D 1 mo", "ND 3 mo", "D 3 mo")

# Helpers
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

group_means_of <- function(mat, g) {
  ind <- outer(as.character(g), levels(g), "==") * 1
  colnames(ind) <- levels(g)
  na <- is.na(mat); filled <- mat; filled[na] <- 0
  s <- filled %*% ind
  n <- (!na) %*% ind
  s / ifelse(n == 0, NA_real_, n)
}

read_progenesis <- function(path) {
  block <- read_csv(path, col_names = FALSE, n_max = 1, col_types = cols(.default = "c"),
                    show_col_types = FALSE) %>% unlist() %>% as.character()
  for (i in seq_along(block)[-1]) if (is.na(block[i])) block[i] <- block[i - 1]
  dat <- read_csv(path, skip = 2, col_types = cols(.default = "c"),
                  name_repair = "minimal", show_col_types = FALSE)
  names(dat) <- make.unique(names(dat))
  list(
    annot = dat %>% transmute(accession = Accession,
                              peptide_count = to_num(`Peptide count`),
                              unique_peptides = to_num(`Unique peptides`),
                              description = Description),
    abund = dat[, which(block == "Normalized abundance")] %>%
      mutate(across(everything(), to_num)) %>%
      as.data.frame() %>%
      `rownames<-`(dat$Accession)
  )
}


# DATA IMPORT AND FILTERING

csv_files <- file.path(raw_dir, c("Control_1_mes_vs_STZ_1_mes_Total_proteins.csv",
                                  "Control_3_meses_vs_STZ_3_meses_Total_proteins.csv"))
parts <- map(csv_files, read_progenesis)

if (!setequal(parts[[1]]$annot$accession, parts[[2]]$annot$accession)) {
  warning("Accessions differ between 1-month and 3-month exports; restricting to shared accessions.")
  common_acc <- intersect(parts[[1]]$annot$accession, parts[[2]]$annot$accession)
  parts[[1]]$annot <- filter(parts[[1]]$annot, accession %in% common_acc)
}

annot_raw <- parts[[1]]$annot
abund_raw <- bind_cols(map(parts, ~ .x$abund[annot_raw$accession, , drop = FALSE]))
rownames(abund_raw) <- annot_raw$accession

samples <- read_csv(file.path(raw_dir, "sample_sheet.csv"), show_col_types = FALSE) %>%
  filter(!is.na(muestra), muestra != "")
missing_samples <- setdiff(samples$muestra, colnames(abund_raw))
if (length(missing_samples) > 0) {
  stop("Samples missing from abundance matrix: ", paste(missing_samples, collapse = ", "))
}
abund_raw <- abund_raw[, samples$muestra]

group <- factor(group_codes[match(samples$condition, group_levels)], levels = group_codes)
if (any(is.na(group))) stop("Unrecognized condition labels in sample_sheet.csv.")
rep_label <- paste0("N", ave(seq_along(group), group, FUN = seq_along))
disease   <- factor(ifelse(group %in% c("ND1", "ND3"), "Non-diabetic", "Diabetic"),
                    levels = c("Non-diabetic", "Diabetic"))
time_f    <- factor(ifelse(group %in% c("ND1", "D1"), "1 month", "3 months"),
                    levels = c("1 month", "3 months"))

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

# Log2 transformation; zeros treated as missing values
log_mat <- as.matrix(abund)
log_mat[log_mat <= 0] <- NA
log_mat <- log2(log_mat)

valid_per_group <- sapply(levels(group), function(g) rowSums(!is.na(log_mat[, group == g, drop = FALSE])))
testable   <- apply(valid_per_group, 1, function(v) all(v >= min_valid_group))
log_test   <- log_mat[testable, ]
annot_test <- annot[testable, ] %>%
  mutate(plot_label = unique_labels(gene_name, accession))

filtering_log <- tibble(
  Step = c(
    "Total quantified in Progenesis QI",
    "Removed: reverse/decoy",
    "Removed: no unique peptides",
    "Removed: keratins",
    "Removed: digestion enzymes (trypsin/chymotrypsin)",
    "Removed: exogenous BSA/CON",
    "Retained after quality & contaminant filtering",
    paste0("Removed: < ", min_valid_group, " valid pools in >=1 group"),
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


# DESIGN QC

run_order <- tibble(
  `Raw sample ID` = colnames(log_test),
  Group           = group_labels[match(as.character(group), group_codes)],
  `Time point`    = as.character(time_f),
  `Run number`    = suppressWarnings(as.integer(str_match(colnames(log_test), "HDMSE_(\\d+)_")[, 2]))
)
acquisition_order <- run_order %>%
  group_by(`Time point`, Group) %>%
  summarise(`First run` = min(`Run number`), `Last run` = max(`Run number`),
            Pools = n(), .groups = "drop") %>%
  arrange(`First run`)
time_blocks_overlap <- with(run_order, {
  r1 <- range(`Run number`[`Time point` == "1 month"])
  r3 <- range(`Run number`[`Time point` == "3 months"])
  !(r1[2] < r3[1] || r3[2] < r1[1])
})
acquisition_note <- if (isTRUE(time_blocks_overlap)) {
  "Run numbers of the two time points interleave: acquisition order is not confounded with time."
} else {
  paste("Run numbers of the two time points do not overlap: acquisition order is fully",
        "confounded with time point, so the 3-vs-1-month contrasts measure elapsed time",
        "and instrument drift together and cannot separate them. The diabetes contrasts",
        "compare groups acquired within one block and are not affected.")
}

cry_rows <- str_detect(annot_test$gene_name, regex("^Cry[abg]", ignore_case = TRUE))
crystallin_qc <- tibble(
  `Raw sample ID` = colnames(log_test),
  Group  = group_labels[match(as.character(group), group_codes)],
  Pool   = rep_label,
  `Crystallin entries detected` = colSums(!is.na(log_test[cry_rows, , drop = FALSE])),
  `Crystallin signal` = colSums(2^log_test[cry_rows, , drop = FALSE], na.rm = TRUE)
) %>%
  mutate(`Relative to non-diabetic 1 month` =
           round(`Crystallin signal` / mean(`Crystallin signal`[group == "ND1"]), 3),
         `Crystallin signal` = signif(`Crystallin signal`, 4))
crystallin_by_group <- crystallin_qc %>%
  group_by(Group) %>%
  summarise(`Crystallin entries (median)` = median(`Crystallin entries detected`),
            `Relative signal (min)` = min(`Relative to non-diabetic 1 month`),
            `Relative signal (max)` = max(`Relative to non-diabetic 1 month`),
            .groups = "drop")

# Presence/absence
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
  Diabetes_associated         = (D1 + D3) / 2 - (ND1 + ND3) / 2,
  Time_Nondiabetic           = ND3 - ND1,
  Time_Diabetic              = D3 - D1,
  Age_associated              = (ND3 + D3) / 2 - (ND1 + D1) / 2,
  Diabetes_by_age            = (D3 - ND3) - (D1 - ND1),
  levels = design
)

contrast_titles <- c(
  Diabetic_vs_Nondiabetic_1m = "Diabetic vs Non-diabetic (1 month)",
  Diabetic_vs_Nondiabetic_3m = "Diabetic vs Non-diabetic (3 months)",
  Diabetes_associated         = "Diabetes-associated changes (1 and 3 months combined)",
  Time_Nondiabetic           = "Age: 3 vs 1 month (non-diabetic)",
  Time_Diabetic              = "Age and diabetes duration: 3 vs 1 month (diabetic)",
  Age_associated              = "Age-associated changes: 3 vs 1 month (both groups combined)",
  Diabetes_by_age            = "Interaction: diabetes effect at 3 months minus at 1 month"
)

fit  <- lmFit(log_test, design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix), trend = TRUE, robust = TRUE)

results <- map(colnames(contrast_matrix), function(cn) {
  topTable(fit2, coef = cn, number = Inf, adjust.method = "BH", sort.by = "none") %>%
    rownames_to_column("accession") %>%
    left_join(annot_test %>% select(accession, gene_name, plot_label, protein_desc,
                                    peptide_count, unique_peptides),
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


# SPECIFICITY AGAINST AGE/TIME

pull_contrast <- function(cn, sfx) results[[cn]] %>%
  transmute(accession,
            lfc = logFC,
            fdr = adj.P.Val,
            dap = adj.P.Val < fdr_threshold & abs(logFC) > lfc_threshold) %>%
  rename_with(~ paste0(.x, "_", sfx), -accession)

gm <- as.data.frame(group_means_of(log_test, group))
names(gm) <- paste0("mean_", group_codes)
gm$accession <- rownames(log_test)

specificity <- annot_test %>%
  select(accession, gene_name, plot_label, protein_desc, peptide_count, unique_peptides) %>%
  left_join(pull_contrast("Diabetic_vs_Nondiabetic_1m", "d1"),  by = "accession") %>%
  left_join(pull_contrast("Diabetic_vs_Nondiabetic_3m", "d3"),  by = "accession") %>%
  left_join(pull_contrast("Diabetes_associated",         "sig"), by = "accession") %>%
  left_join(pull_contrast("Time_Nondiabetic",           "tnd"), by = "accession") %>%
  left_join(pull_contrast("Time_Diabetic",              "td"),  by = "accession") %>%
  left_join(gm, by = "accession") %>%
  mutate(
    diabetes_hit = dap_d1 | dap_sig,
    time_verdict = case_when(
      !diabetes_hit      ~ NA_character_,
      dap_tnd & dap_td   ~ "Also changes between 1 and 3 months in both arms",
      dap_tnd            ~ "Also changes with age in non-diabetic controls",
      dap_td             ~ "Also changes with age and diabetes duration in diabetic mice",
      TRUE               ~ "Not detectably age-dependent"
    ),
    frac_of_control_change = ifelse(abs(mean_ND3 - mean_ND1) > lfc_threshold,
                                    round((mean_D1 - mean_ND1) / (mean_ND3 - mean_ND1), 2),
                                    NA_real_),
    Crystallin = str_detect(gene_name, regex("^Cry[abg]", ignore_case = TRUE))
  )

specificity_summary <- specificity %>%
  filter(diabetes_hit) %>%
  count(`Time sensitivity` = time_verdict, name = "Proteins") %>%
  arrange(desc(Proteins))

specificity_table <- specificity %>%
  filter(diabetes_hit) %>%
  arrange(factor(time_verdict,
                 levels = c("Not detectably age-dependent",
                            "Also changes with age and diabetes duration in diabetic mice",
                            "Also changes with age in non-diabetic controls",
                            "Also changes between 1 and 3 months in both arms")),
          fdr_d1) %>%
  transmute(UniProt = accession, `Protein name` = protein_desc, `Gene name` = gene_name,
            Peptides = peptide_count, `Unique peptides` = unique_peptides,
            `Log2 fold change (diabetic vs non-diabetic, 1 month)` = round(lfc_d1, 2),
            `FDR (1 month)` = fmt_p(fdr_d1),
            `Log2 fold change (diabetes-associated)` = round(lfc_sig, 2),
            `FDR (diabetes-associated)` = fmt_p(fdr_sig),
            `Log2 fold change (3 vs 1 month, non-diabetic)` = round(lfc_tnd, 2),
            `FDR (3 vs 1 month, non-diabetic)` = fmt_p(fdr_tnd),
            `Log2 fold change (3 vs 1 month, diabetic)` = round(lfc_td, 2),
            `FDR (3 vs 1 month, diabetic)` = fmt_p(fdr_td),
            `Mean log2 abundance, non-diabetic 1 month` = round(mean_ND1, 2),
            `Mean log2 abundance, diabetic 1 month` = round(mean_D1, 2),
            `Mean log2 abundance, non-diabetic 3 months` = round(mean_ND3, 2),
            `Mean log2 abundance, diabetic 3 months` = round(mean_D3, 2),
            `Diabetic 1-month change as a fraction of the control 1-3 month change` =
              frac_of_control_change,
            Crystallin = ifelse(Crystallin, "Yes", "No"),
            `Time sensitivity` = time_verdict)

frac_stats <- specificity %>%
  filter(diabetes_hit, !is.na(frac_of_control_change),
         sign(mean_D1 - mean_ND1) == sign(mean_ND3 - mean_ND1)) %>%
  summarise(Proteins = n(),
            `Median fraction` = round(median(frac_of_control_change), 2),
            `Lower quartile`  = round(unname(quantile(frac_of_control_change, 0.25)), 2),
            `Upper quartile`  = round(unname(quantile(frac_of_control_change, 0.75)), 2))


# HUMAN ORTHOLOGY

orth_tab <- annot_test %>%
  transmute(accession, gene = gene_name, acc_main,
            human_genes = NA_character_, Orthology = NA_character_, support_n = NA_real_)

if (run_orthology) {
  if (!requireNamespace("babelgene", quietly = TRUE)) {
    stop("Install 'babelgene' or set run_orthology <- FALSE.")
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
  
  orth_tab <- orth_tab %>%
    select(accession, gene, acc_main) %>%
    left_join(orth_acc %>% select(accession, human_genes, Orthology, support_n), by = "accession")
}

orth_cols <- orth_tab %>%
  transmute(accession,
            `Human ortholog` = ifelse(is.na(Orthology) | human_genes == "", "None", human_genes),
            Orthology = ifelse(is.na(Orthology), "No human ortholog", Orthology))


# TABLES

header_style <- createStyle(textDecoration = "bold")
fold_change  <- function(lfc) round(ifelse(lfc >= 0, 2^lfc, -1 / 2^lfc), 2)

article_columns <- function(df, up_label, down_label, p_value = FALSE, time_context = FALSE) {
  out <- df %>%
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
              Regulation = case_when(significance == "UP" ~ up_label,
                                     significance == "DOWN" ~ down_label,
                                     TRUE ~ "Not significant"),
              `Human ortholog`, Orthology)
  if (time_context) {
    out <- out %>%
      left_join(specificity %>%
                  transmute(UniProt = accession,
                            `Log2 fold change (3 vs 1 month, non-diabetic)` = round(lfc_tnd, 2),
                            `FDR (3 vs 1 month, non-diabetic)` = fmt_p(fdr_tnd),
                            `Time sensitivity` = ifelse(is.na(time_verdict),
                                                        "Not a diabetes hit", time_verdict)),
                by = "UniProt")
  }
  if (p_value) out else select(out, -`p-value`)
}

significant <- function(r) {
  r %>% filter(significance != "Not significant") %>%
    arrange(significance, adj.P.Val, desc(abs(logFC)))
}

tables <- list()
diabetes_tables <- c(Diabetes_associated         = "Diabetes_associated",
                     Diabetic_vs_Nondiabetic_1m = "Diabetic_vs_Nondiabetic_1m",
                     Diabetic_vs_Nondiabetic_3m = "Diabetic_vs_Nondiabetic_3m")
for (tb in names(diabetes_tables)) {
  tables[[tb]] <- article_columns(significant(results[[diabetes_tables[[tb]]]]),
                                  "UP-REGULATED", "DOWN-REGULATED", time_context = TRUE)
}

diabetes_sig <- unique(unlist(map(diabetes_tables, ~ significant(results[[.x]])$accession)))
time_tables  <- c(`Non-diabetic` = "Time_Nondiabetic", Diabetic = "Time_Diabetic")
tables[["Age_related_only"]] <- map_dfr(names(time_tables), function(cond) {
  hits <- significant(results[[time_tables[[cond]]]]) %>% filter(!accession %in% diabetes_sig)
  article_columns(hits, "UP-REGULATED", "DOWN-REGULATED") %>%
    mutate(Condition = cond, .before = 1)
})

# Tables_tear.xlsx
wb <- createWorkbook()
for (tb in c("Diabetic_vs_Nondiabetic_1m", "Diabetes_associated",
             "Age_related_only", "Diabetic_vs_Nondiabetic_3m")) {
  addWorksheet(wb, tb)
  writeData(wb, tb, if (nrow(tables[[tb]]) > 0) tables[[tb]] else tibble(Note = "No significant proteins"),
            headerStyle = header_style)
  freezePane(wb, tb, firstRow = TRUE)
}
addWorksheet(wb, "Specificity_vs_time")
writeData(wb, "Specificity_vs_time",
          if (nrow(specificity_table) > 0) specificity_table else tibble(Note = "No diabetes hits"),
          headerStyle = header_style)
freezePane(wb, "Specificity_vs_time", firstRow = TRUE)
saveWorkbook(wb, file.path(OUT_DIR, "Tables_tear.xlsx"), overwrite = TRUE)

# Supplementary_tear_all_tested_proteins.xlsx
supp_sheets <- c(Diabetic_vs_Nondiabetic_1m = "Diabetic_vs_Nondiabetic_1m",
                 Diabetic_vs_Nondiabetic_3m = "Diabetic_vs_Nondiabetic_3m",
                 Diabetes_associated         = "Diabetes_associated",
                 Nondiabetic_3m_vs_1m       = "Time_Nondiabetic",
                 Diabetic_3m_vs_1m          = "Time_Diabetic",
                 Age_associated              = "Age_associated",
                 Diabetes_by_age            = "Diabetes_by_age")
sample_table <- tibble(Sample = paste0("Tear_", as.character(group), "_", rep_label),
                       `Raw sample ID` = colnames(log_test),
                       Group = group_labels[match(as.character(group), group_codes)],
                       Pool = rep_label)
log2_mat_out <- round(log_test, 4)
colnames(log2_mat_out) <- sample_table$Sample
log2_table <- data.frame(UniProt = rownames(log_test), `Gene name` = annot_test$gene_name,
                         log2_mat_out, check.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "Summary");          writeData(wb, "Summary", summary_table, headerStyle = header_style)
addWorksheet(wb, "Filtering_log");    writeData(wb, "Filtering_log", filtering_log, headerStyle = header_style)
addWorksheet(wb, "Removed_proteins"); writeData(wb, "Removed_proteins",
                                                if (nrow(removed_proteins) > 0) removed_proteins else tibble(Note = "None"),
                                                headerStyle = header_style)
for (sh in names(supp_sheets)) {
  tab <- results[[supp_sheets[[sh]]]] %>%
    arrange(significance, adj.P.Val, P.Value) %>%
    article_columns("UP-REGULATED", "DOWN-REGULATED", p_value = TRUE)
  addWorksheet(wb, sh)
  writeData(wb, sh, tab, headerStyle = header_style)
  freezePane(wb, sh, firstRow = TRUE)
}
addWorksheet(wb, "Specificity_vs_time")
writeData(wb, "Specificity_vs_time",
          if (nrow(specificity_table) > 0) specificity_table else tibble(Note = "No diabetes hits"),
          headerStyle = header_style)
freezePane(wb, "Specificity_vs_time", firstRow = TRUE)
addWorksheet(wb, "Specificity_summary")
writeData(wb, "Specificity_summary", specificity_summary, headerStyle = header_style)
writeData(wb, "Specificity_summary",
          if (nrow(frac_stats) > 0) frac_stats else tibble(Note = "No qualifying proteins"),
          startRow = nrow(specificity_summary) + 3, headerStyle = header_style)
writeData(wb, "Specificity_summary",
          tibble(Note = paste("Fraction = (mean D 1 month - mean ND 1 month) /",
                              "(mean ND 3 months - mean ND 1 month), over diabetes hits whose",
                              "control 1-3 month change exceeds the fold-change threshold and",
                              "runs in the same direction. Near or above 1 means diabetic mice at",
                              "1 month already match untreated controls at 3 months.")),
          startRow = nrow(specificity_summary) + 7, headerStyle = header_style)
addWorksheet(wb, "QC_acquisition_order")
writeData(wb, "QC_acquisition_order", acquisition_order, headerStyle = header_style)
writeData(wb, "QC_acquisition_order", tibble(Note = acquisition_note),
          startRow = nrow(acquisition_order) + 3, headerStyle = header_style)
writeData(wb, "QC_acquisition_order", run_order, startRow = nrow(acquisition_order) + 6,
          headerStyle = header_style)
addWorksheet(wb, "QC_crystallins")
writeData(wb, "QC_crystallins", crystallin_qc, headerStyle = header_style)
writeData(wb, "QC_crystallins", crystallin_by_group, startRow = nrow(crystallin_qc) + 3,
          headerStyle = header_style)
writeData(wb, "QC_crystallins",
          tibble(Note = paste("Crystallins are lens proteins. In tear fluid their level indexes",
                              "how much ocular-surface and lens material each collection picked up.",
                              "A reference group carrying far more crystallin than the others will",
                              "drive any contrast built on it, and that is a collection difference.")),
          startRow = nrow(crystallin_qc) + nrow(crystallin_by_group) + 6, headerStyle = header_style)
addWorksheet(wb, "Presence_absence")
writeData(wb, "Presence_absence", if (nrow(presence_absence) > 0) presence_absence else tibble(Note = "None"),
          headerStyle = header_style)
addWorksheet(wb, "Log2_abundance"); writeData(wb, "Log2_abundance", log2_table, headerStyle = header_style)
addWorksheet(wb, "Samples");        writeData(wb, "Samples", sample_table, headerStyle = header_style)
saveWorkbook(wb, file.path(OUT_DIR, "Supplementary_tear_all_tested_proteins.xlsx"), overwrite = TRUE)

# STRING_input_tear.xlsx
wb <- createWorkbook()
for (cn in c("Diabetic_vs_Nondiabetic_1m", "Diabetes_associated")) {
  addWorksheet(wb, cn)
  writeData(wb, cn, significant(results[[cn]]) %>%
              transmute(UniProt = accession, `Gene name` = gene_name,
                        `STRING accession` = pick_canonical_acc(accession),
                        `Log2 fold change` = round(logFC, 2), FDR = fmt_p(adj.P.Val),
                        Regulation = significance),
            headerStyle = header_style)
}
addWorksheet(wb, "Background")
writeData(wb, "Background", annot_test %>%
            transmute(UniProt = accession, `Gene name` = gene_name,
                      `STRING accession` = acc_main) %>%
            distinct(`STRING accession`, .keep_all = TRUE),
          headerStyle = header_style)
saveWorkbook(wb, file.path(OUT_DIR, "STRING_input_tear.xlsx"), overwrite = TRUE)

# Supplementary_orthology_all_proteins.xlsx
if (run_orthology) {
  rodent_family <- function(g) case_when(
    str_detect(g, "^Obp") ~ "Odorant-binding protein (lipocalin)",
    str_detect(g, "^Mup") ~ "Major urinary protein (lipocalin)",
    str_detect(g, "^Esp\\d") ~ "Exocrine-gland secreted peptide",
    str_detect(g, "^Scgb(1b|2b)") ~ "Androgen-binding protein (secretoglobin)",
    TRUE ~ NA_character_
  )
  orth_text <- c(
    "1:1"               = "One mouse gene, one human gene",
    "1:many"            = "One mouse gene, several human genes",
    "many:1"            = "Several mouse genes, one human gene",
    "many:many"         = "Several mouse and human genes",
    "No human ortholog" = "No human ortholog"
  )
  status_of <- function(cn, suffix) results[[cn]] %>%
    transmute(accession, reg = as.character(significance), lfc = logFC, fdr = adj.P.Val) %>%
    rename_with(~ paste0(.x, "_", suffix), -accession)
  
  all_df <- orth_tab %>%
    left_join(annot_test %>% select(accession, protein_desc, peptide_count, unique_peptides), by = "accession") %>%
    left_join(status_of("Diabetic_vs_Nondiabetic_1m", "1m"), by = "accession") %>%
    left_join(status_of("Diabetes_associated", "sig"), by = "accession") %>%
    mutate(Set = ifelse(reg_1m == "Not significant", "Not changed at 1 month",
                        "Changed in diabetic mice at 1 month"))
  
  all_tab <- all_df %>%
    arrange(desc(Set == "Changed in diabetic mice at 1 month"),
            factor(Orthology, levels = orth_levels), gene) %>%
    transmute(UniProt = accession, `Protein name` = protein_desc, `Gene name` = gene,
              Peptides = peptide_count, `Unique peptides` = unique_peptides,
              `Diabetic vs non-diabetic, 1 month` = reg_1m,
              `Log2 fold change (1 month)` = round(lfc_1m, 2), `FDR (1 month)` = fmt_p(fdr_1m),
              `Diabetes-associated` = reg_sig,
              `Log2 fold change (diabetes-associated)` = round(lfc_sig, 2),
              `FDR (diabetes-associated)` = fmt_p(fdr_sig),
              Orthology, `Orthology (meaning)` = unname(orth_text[Orthology]),
              `Human ortholog(s)` = ifelse(human_genes == "", "None", human_genes),
              `Orthology support (n sources)` = support_n,
              `Rodent-expanded family` = rodent_family(gene))
  
  summ <- function(d) d %>% summarise(
    Proteins = n(),
    `1:1 (%)` = round(100 * mean(Orthology == "1:1"), 1),
    `1:many or many:many (%)` = round(100 * mean(Orthology %in% c("1:many", "many:many")), 1),
    `many:1 (%)` = round(100 * mean(Orthology == "many:1"), 1),
    `No human ortholog (%)` = round(100 * mean(Orthology == "No human ortholog"), 1)
  )
  summary_all <- bind_rows(
    all_df %>% summ() %>% mutate(Set = "All tested tear proteins"),
    all_df %>% group_by(Set) %>% summ() %>% ungroup(),
    all_df %>% filter(reg_sig != "Not significant") %>% summ() %>% mutate(Set = "Diabetes-associated")
  ) %>% relocate(Set)
  
  wb <- createWorkbook()
  addWorksheet(wb, "Summary");      writeData(wb, "Summary", summary_all, headerStyle = header_style)
  addWorksheet(wb, "All_proteins"); writeData(wb, "All_proteins", all_tab, headerStyle = header_style)
  freezePane(wb, "All_proteins", firstRow = TRUE)
  saveWorkbook(wb, file.path(TRANS_DIR, "Supplementary_orthology_all_proteins.xlsx"), overwrite = TRUE)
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

fdr_stars <- function(q) case_when(q < 0.0001 ~ "****", q < 0.001 ~ "***",
                                   q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "ns")

# Volcano plots
volcano_plot <- function(cn) {
  is_time <- cn %in% c("Time_Nondiabetic", "Time_Diabetic", "Age_associated")
  reg_text <- c(UP = "UP", DOWN = "DOWN", `Not significant` = "Not significant")
  x_lab <- if (is_time) expression(log[2]~fold~change~"(3 vs 1 month)")
  else expression(log[2]~fold~change~"(diabetic vs non-diabetic)")
  r <- results[[cn]] %>% mutate(label = plot_label)
  label_df <- bind_rows(
    r %>% filter(significance == "UP")   %>% slice_min(adj.P.Val, n = n_best, with_ties = FALSE),
    r %>% filter(significance == "DOWN") %>% slice_min(adj.P.Val, n = n_best, with_ties = FALSE),
    r %>% filter(toupper(gene_name) %in% toupper(volcano_highlight), significance != "Not significant")
  ) %>% distinct(accession, .keep_all = TRUE)
  
  n_cat <- table(factor(r$significance, levels = names(col_regul)))
  legend_labels <- setNames(paste0(reg_text[names(col_regul)], " (n = ", as.integer(n_cat), ")"),
                            names(col_regul))
  
  ggplot(r, aes(logFC, -log10(adj.P.Val), color = significance)) +
    geom_point(alpha = 0.8, size = 1, stroke = 0) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = -log10(fdr_threshold), linetype = "dashed", linewidth = 0.3) +
    geom_text_repel(data = label_df, aes(label = label), size = label_mm, fontface = "italic",
                    family = font_family, show.legend = FALSE, max.overlaps = 30,
                    segment.size = 0.2, min.segment.length = 0, box.padding = 0.3) +
    scale_color_manual(values = col_regul, labels = legend_labels, drop = FALSE) +
    labs(x = x_lab, y = expression(-log[10]~FDR), color = NULL) +
    theme_pub() +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))
}

# Diabetes effect (both ages combined) and age effect (both groups combined),
# plus the 1-month (Figure 4B) and 3-month (supplementary) diabetes contrasts.
volcanoes <- list()
for (cn in c("Diabetes_associated", "Age_associated",
             "Diabetic_vs_Nondiabetic_1m", "Diabetic_vs_Nondiabetic_3m")) {
  volcanoes[[cn]] <- volcano_plot(cn)
  save_fig(volcanoes[[cn]], paste0("volcano_", cn), mm_onehalf, 100)
}

# Figure 4C: heatmap of the 1-month DAPs across the 1-month pools only.
# Z-scores are computed across the six pools shown, so the colour means "relative to
# the other 1-month pools"; the 3-month pools are not in the figure and not in the scale.
heatmap_groups <- c("ND1", "D1")
main_hits <- significant(results[[main_contrast]])

if (nrow(main_hits) >= 2) {
  idx <- which(group %in% heatmap_groups)
  idx <- idx[order(group[idx])]
  z <- t(scale(t(log_test[main_hits$accession, idx, drop = FALSE])))
  rownames(z) <- main_hits$plot_label
  colnames(z) <- paste0(group_short[match(as.character(group[idx]), group_codes)], " ", rep_label[idx])
  grp_lab <- droplevels(factor(group_labels[match(as.character(group[idx]), group_codes)],
                               levels = group_labels))
  # no Time annotation: every pool shown is from the same time point
  ha <- HeatmapAnnotation(
    Disease = droplevels(disease[idx]),
    col = list(Disease = col_disease),
    annotation_name_gp = gpar(fontsize = base_pt - 1, fontface = "bold", fontfamily = font_family),
    annotation_legend_param = list(
      Disease = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                     labels_gp = gpar(fontsize = base_pt - 1))),
    simple_anno_size = unit(3, "mm")
  )
  ht <- Heatmap(z, name = "Z-score", na_col = "grey85", col = col_zscore,
                width = unit(9 * ncol(z), "mm"),
                top_annotation = ha, cluster_columns = FALSE,
                column_split = grp_lab, column_title = NULL, column_gap = unit(1, "mm"),
                clustering_distance_rows = "pearson", clustering_method_rows = "complete",
                row_dend_width = unit(8, "mm"),
                row_names_gp = gpar(fontsize = base_pt - 1, fontface = "italic", fontfamily = font_family),
                column_names_gp = gpar(fontsize = base_pt - 1, fontfamily = font_family),
                heatmap_legend_param = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                                            labels_gp = gpar(fontsize = base_pt - 1),
                                            legend_height = unit(20, "mm")))
  save_heatmap(ht, paste0("heatmap_", main_contrast), mm_single * 1.3, 32 + 3.2 * nrow(main_hits))
}

# Diabetes-associated changes (95% CI at 1 and 3 months)
sig_hits <- significant(results$Diabetes_associated)

if (nrow(sig_hits) > 0) {
  ci_df <- map_dfr(c(`1 month` = "Diabetic_vs_Nondiabetic_1m", `3 months` = "Diabetic_vs_Nondiabetic_3m"),
                   function(cn) topTable(fit2, coef = cn, number = Inf, sort.by = "none", confint = 0.95) %>%
                     rownames_to_column("accession") %>%
                     filter(accession %in% sig_hits$accession) %>%
                     select(accession, logFC, CI.L, CI.R),
                   .id = "Time") %>%
    left_join(sig_hits %>% transmute(accession, logFC_avg = logFC, plot_label),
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

# Age-associated changes (A): effect of age in each group, 95% CI
age_hits <- significant(results$Age_associated)
n_age_ci <- 8   # strongest per direction, by FDR

if (nrow(age_hits) > 0) {
  age_sel <- bind_rows(
    age_hits %>% filter(significance == "UP")   %>% slice_min(adj.P.Val, n = n_age_ci, with_ties = FALSE),
    age_hits %>% filter(significance == "DOWN") %>% slice_min(adj.P.Val, n = n_age_ci, with_ties = FALSE))
  
  age_ci <- map_dfr(c(`Non-diabetic` = "Time_Nondiabetic", Diabetic = "Time_Diabetic"),
                    function(cn) topTable(fit2, coef = cn, number = Inf, sort.by = "none", confint = 0.95) %>%
                      rownames_to_column("accession") %>%
                      filter(accession %in% age_sel$accession) %>%
                      select(accession, logFC, CI.L, CI.R),
                    .id = "Group") %>%
    left_join(age_sel %>% transmute(accession, logFC_avg = logFC, plot_label), by = "accession") %>%
    mutate(plot_label = fct_reorder(plot_label, logFC_avg),
           Group = factor(Group, levels = names(col_disease)))
  
  p_age_ci <- ggplot(age_ci, aes(logFC, plot_label, color = Group, shape = Group)) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", color = "grey60", linewidth = 0.3) +
    geom_errorbar(aes(xmin = CI.L, xmax = CI.R), width = 0.3, orientation = "y",
                  position = position_dodge(width = 0.55), linewidth = 0.35) +
    geom_point(size = 1.6, position = position_dodge(width = 0.55)) +
    scale_color_manual(values = col_disease) +
    scale_shape_manual(values = c("Non-diabetic" = 16, "Diabetic" = 15)) +
    labs(x = expression(log[2]~fold~change~"(3 vs 1 month, 95% CI)"), y = NULL, color = NULL, shape = NULL) +
    theme_pub() +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "top", legend.margin = margin(0, 0, 0, 0))
  save_fig(p_age_ci, "age_hits_consistency_CI", mm_single, 20 + 5.5 * nrow(age_sel))
}

# Age-associated changes (B): heatmap of every age-associated protein across all 12 pools
if (nrow(age_hits) >= 2) {
  idx <- order(group)
  z <- t(scale(t(log_test[age_hits$accession, idx, drop = FALSE])))
  rownames(z) <- age_hits$plot_label
  colnames(z) <- paste0(group_short[match(as.character(group[idx]), group_codes)], " ", rep_label[idx])
  grp_lab <- factor(group_labels[match(as.character(group[idx]), group_codes)], levels = group_labels)
  ha_age <- HeatmapAnnotation(
    Time = time_f[idx], Disease = disease[idx],
    col = list(Time = col_time, Disease = col_disease),
    annotation_name_gp = gpar(fontsize = base_pt - 1, fontface = "bold", fontfamily = font_family),
    annotation_legend_param = list(
      Time    = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                     labels_gp = gpar(fontsize = base_pt - 1)),
      Disease = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                     labels_gp = gpar(fontsize = base_pt - 1))),
    simple_anno_size = unit(3, "mm")
  )
  ht_age <- Heatmap(z, name = "Z-score", na_col = "grey85", col = col_zscore,
                    top_annotation = ha_age, cluster_columns = FALSE,
                    column_split = grp_lab, column_title = NULL, column_gap = unit(1, "mm"),
                    row_split = factor(as.character(age_hits$significance), levels = c("UP", "DOWN")),
                    cluster_row_slices = FALSE,
                    row_title_gp = gpar(fontsize = base_pt - 1, fontface = "bold", fontfamily = font_family),
                    clustering_distance_rows = "pearson", clustering_method_rows = "complete",
                    row_dend_width = unit(8, "mm"),
                    row_names_gp = gpar(fontsize = base_pt - 2, fontface = "italic", fontfamily = font_family),
                    column_names_gp = gpar(fontsize = base_pt - 1, fontfamily = font_family),
                    heatmap_legend_param = list(title_gp = gpar(fontsize = base_pt - 1, fontface = "bold"),
                                                labels_gp = gpar(fontsize = base_pt - 1),
                                                legend_height = unit(20, "mm")))
  save_heatmap(ht_age, "heatmap_Age_associated", mm_onehalf, 40 + 2.4 * nrow(age_hits))
}

# Individual pool abundances (all four groups)
if (nrow(main_hits) > 0) {
  prot_levels <- main_hits$plot_label
  dots_df <- as.data.frame(log_test[main_hits$accession, , drop = FALSE]) %>%
    rownames_to_column("accession") %>%
    pivot_longer(-accession, names_to = "sample", values_to = "log2_abundance") %>%
    mutate(i = match(sample, colnames(log_test)),
           Group = factor(group_short[match(as.character(group[i]), group_codes)], levels = group_short),
           Disease = disease[i], Time = time_f[i]) %>%
    left_join(tibble(accession = main_hits$accession, protein = prot_levels), by = "accession") %>%
    mutate(protein = factor(protein, levels = prot_levels))
  
  span_df <- dots_df %>%
    group_by(protein, accession) %>%
    summarise(ymax = max(log2_abundance, na.rm = TRUE),
              ymin = min(log2_abundance, na.rm = TRUE), .groups = "drop") %>%
    mutate(span = pmax(ymax - ymin, 0.5))
  brackets <- bind_rows(
    span_df %>% mutate(x1 = 1, x2 = 2, bracket_time = "1 month"),
    span_df %>% mutate(x1 = 3, x2 = 4, bracket_time = "3 months")
  ) %>%
    left_join(specificity %>% select(accession, fdr_d1, fdr_d3), by = "accession") %>%
    mutate(label = ifelse(bracket_time == "1 month", fdr_stars(fdr_d1), fdr_stars(fdr_d3)),
           y = ymax + 0.10 * span, y_text = ymax + 0.17 * span, y_blank = ymax + 0.32 * span)
  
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
    # No free text on the artwork: the note about the brackets and the independence of
    # the two time points belongs in the figure caption, and the x axis already names
    # every group, so the colour key would only repeat it.
    labs(x = NULL, y = expression(log[2]~normalized~abundance), fill = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(face = "bold.italic"),
          legend.position = "none")
  save_fig(p_dots, paste0("individual_points_", main_contrast),
           mm_double, min(250, 30 + 40 * ceiling(nrow(main_hits) / 5)))
}

# PCA per time point
pcas <- list()
for (p in list(c("ND1", "D1"), c("ND3", "D3"))) {
  idx <- which(group %in% p)
  m <- log_test[, idx, drop = FALSE]
  m <- m[complete.cases(m), , drop = FALSE]
  m <- m[apply(m, 1, var) > 0, , drop = FALSE]
  # scale. = FALSE: the matrix is already log2, so a protein's spread is meaningful.
  # Unit-scaling would give a protein that varies 2% the same weight as one that
  # varies 8-fold, letting flat, noisy proteins drive the components.
  pca <- prcomp(t(m), center = TRUE, scale. = FALSE)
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
  pcas[[p[2]]] <- p_pca
  save_fig(p_pca, paste0("PCA_", p[2], "_vs_", p[1]), mm_single, 80)
}


# ASSEMBLED FIGURES, one per contrast

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  # & only works on an assembled patchwork, so the tags are added to each figure
  add_tags <- function(p) p + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = base_pt + 3, family = font_family))
  hm_grob <- function(ht) wrap_elements(full = grid::grid.grabExpr(draw(ht, merge_legend = TRUE)))
  
  # 1 month: PCA, volcano, heatmap of the 1-month pools
  if (exists("ht")) {
    hm1_h <- 32 + 3.2 * nrow(main_hits)
    fig_1m <- (pcas$D1 | volcanoes$Diabetic_vs_Nondiabetic_1m) / hm_grob(ht) +
      plot_layout(heights = c(85, hm1_h))
    fig_1m <- add_tags(fig_1m)
    save_fig(fig_1m, "Figure_contrast_1_month", mm_double, 85 + hm1_h + 5)
  }
  
  # 3 months: PCA and volcano (no proteins pass the thresholds, so no heatmap)
  fig_3m <- add_tags(pcas$D3 | volcanoes$Diabetic_vs_Nondiabetic_3m)
  save_fig(fig_3m, "Figure_contrast_3_months", mm_double, 85)
  
  # Diabetes-associated changes: volcano and 95% CI at 1 and 3 months
  if (exists("p_ci")) {
    fig_dia <- add_tags((volcanoes$Diabetes_associated | p_ci) + plot_layout(widths = c(1.15, 1)))
    save_fig(fig_dia, "Figure_contrast_diabetes_associated", mm_double,
             max(85, 20 + 5.5 * nrow(sig_hits)))
  }
  
  # Age-associated changes: volcano and 95% CI in each group, beside the heatmap
  if (exists("p_age_ci") && exists("ht_age")) {
    ci_h  <- 20 + 5.5 * nrow(age_sel)
    hmA_h <- 40 + 2.4 * nrow(age_hits)
    fig_age <- ((volcanoes$Age_associated / p_age_ci) + plot_layout(heights = c(90, ci_h))) |
      hm_grob(ht_age)
    fig_age <- add_tags(fig_age + plot_layout(widths = c(1, 1)))
    save_fig(fig_age, "Figure_contrast_age_associated", mm_double, max(90 + ci_h, hmA_h) + 5)
  }
} else {
  message("patchwork not installed: the single panels were written, the assembled figures were not.")
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info_tear.txt"))
