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
CACHE_DIR <- file.path(TRANS_DIR, "sequence_cache")   # UniProt sequences, downloaded once
for (d in c(OUT_DIR, FIG_DIR, TRANS_DIR, CACHE_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Statistical parameters (same as tear fluid)
fdr_threshold   <- 0.05        # Benjamini-Hochberg FDR
lfc_threshold   <- log2(1.5)   # fold change > 1.5
min_valid_group <- 2           # non-zero replicates required in every group (of 3)

# Human orthology 
run_orthology <- TRUE


mm_single <- 90; mm_onehalf <- 140
base_pt   <- 8
label_mm  <- 7 / ggplot2::.pt
tiff_dpi  <- 1000
font_family <- "sans"
pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"

col_disease <- c("Non-diabetic" = "#7FBF7B", "Diabetic" = "#9970AB")
col_regul   <- c("UP" = "#B2182B", "DOWN" = "#2166AC", "Not significant" = "#BDBDBD")
col_orth    <- c("1:1" = "#2166AC", "1:many" = "#67A9CF", "many:1" = "#67A9CF",
                 "many:many" = "#D1E5F0", "No human ortholog" = "#B2182B")

group_levels <- c("Control_3_meses", "STZ_3_meses")
group_codes  <- c("ND3", "D3")
group_labels <- c("Non-diabetic 3 months", "Diabetic 3 months")


# DATA IMPORT 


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

parts <- read_progenesis(file.path(raw_dir, "Control_3_meses_vs_STZ_3_meses_total_proteins.csv"))
annot <- parts$annot
abund <- parts$abund


samples <- read_csv(file.path(raw_dir, "sample_sheet_vitreous.csv"), show_col_types = FALSE) %>%
  filter(!is.na(muestra), muestra != "")
sample_cols <- map_chr(samples$muestra, function(s) {
  hit <- colnames(abund)[colnames(abund) == s | endsWith(colnames(abund), paste0("_", s))]
  if (length(hit) != 1) stop("Sample '", s, "' matches ", length(hit), " columns in the data.")
  hit
})
abund <- abund[, sample_cols]
colnames(abund) <- samples$muestra

group <- factor(group_codes[match(samples$condition, group_levels)], levels = group_codes)
if (any(is.na(group))) stop("Unknown condition names in sample_sheet_vitreous.csv")
rep_label <- paste0("N", ave(seq_along(group), group, FUN = seq_along))   # replicate N1-N3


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
a <- valid_per_group[, "ND3"]; b <- valid_per_group[, "D3"]
pa_idx <- which((a == 0 & b >= min_valid_group) | (b == 0 & a >= min_valid_group))
presence_absence <- tibble(UniProt = annot$accession[pa_idx],
                           `Protein name` = annot$protein_desc[pa_idx],
                           `Gene name` = annot$gene_name[pa_idx],
                           `Replicates detected (non-diabetic)` = a[pa_idx],
                           `Replicates detected (diabetic)` = b[pa_idx],
                           `Detected in` = ifelse(a[pa_idx] == 0, "Diabetic", "Non-diabetic"))


# LIMMA MODEL
# Moderated t-test with empirical Bayes 
# Benjamini-Hochberg FDR

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
contrast_matrix <- makeContrasts(Diabetic_vs_Nondiabetic_3m = D3 - ND3, levels = design)

fit  <- lmFit(log_test, design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix), trend = TRUE, robust = TRUE)


# RESULTS


res <- topTable(fit2, coef = "Diabetic_vs_Nondiabetic_3m", number = Inf, adjust.method = "BH", sort.by = "none") %>%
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
                        `Proteins quantified` = nrow(log_mat),
                        `Proteins tested` = nrow(res),
                        UP = sum(res$significance == "UP"), DOWN = sum(res$significance == "DOWN"),
                        `Detected in one group only` = nrow(presence_absence))
print(summary_table)


# HUMAN ORTHOLOGY AND SEQUENCE IDENTITY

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
  
  # Sequences from UniProt (saved in CACHE_DIR)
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
            `p-value` = signif(P.Value, 3),
            FDR = signif(adj.P.Val, 3),
            Regulation = case_when(significance == "UP" ~ "UP-REGULATED",
                                   significance == "DOWN" ~ "DOWN-REGULATED",
                                   TRUE ~ "Not significant"),
            `Human ortholog`, `Identity (%)`)

log2_table <- data.frame(UniProt = rownames(log_test), `Gene name` = annot_test$gene_name,
                         round(log_test, 4), check.names = FALSE)
sample_table <- tibble(Sample = colnames(log_test), Group = group_labels[match(as.character(group), group_codes)],
                       Replicate = rep_label)

wb <- createWorkbook()
addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary_table, headerStyle = header_style)
addWorksheet(wb, "Diabetic_vs_Nondiabetic_3m")
writeData(wb, "Diabetic_vs_Nondiabetic_3m", all_tested, headerStyle = header_style)
freezePane(wb, "Diabetic_vs_Nondiabetic_3m", firstRow = TRUE)
addWorksheet(wb, "Presence_absence")
writeData(wb, "Presence_absence", if (nrow(presence_absence) > 0) presence_absence else tibble(Note = "None"),
          headerStyle = header_style)
addWorksheet(wb, "Log2_abundance"); writeData(wb, "Log2_abundance", log2_table, headerStyle = header_style)
addWorksheet(wb, "Samples");        writeData(wb, "Samples", sample_table, headerStyle = header_style)
saveWorkbook(wb, file.path(OUT_DIR, "Supplementary_all_tested_proteins.xlsx"), overwrite = TRUE)

# Supplementary table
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
    left_join(res %>% select(accession, protein_desc, peptide_count, unique_peptides, logFC,
                             adj.P.Val, significance), by = "accession")
  
  all_tab <- all_df %>%
    arrange(significance, factor(Orthology, levels = names(col_orth)), desc(identity)) %>%
    transmute(UniProt = accession, `Protein name` = protein_desc, `Gene name` = gene,
              Peptides = peptide_count, `Unique peptides` = unique_peptides,
              `Diabetic vs non-diabetic, 3 months` = as.character(significance),
              `Log2 fold change (3 months)` = round(logFC, 2), `FDR (3 months)` = signif(adj.P.Val, 3),
              Orthology, `Orthology (meaning)` = unname(orth_text[Orthology]),
              `Human ortholog(s)` = human_genes, `Human UniProt (aligned)` = human_acc,
              `Orthology support (n sources)` = support_n,
              `Identity (%)` = round(identity, 1),
              `Rodent-expanded family` = rodent_family(gene))
  
  summary_all <- all_df %>% summarise(
    Set = "All tested vitreous proteins",
    Proteins = n(),
    `1:1 (%)` = round(100 * mean(Orthology == "1:1"), 1),
    `1:many or many:many (%)` = round(100 * mean(Orthology %in% c("1:many", "many:many")), 1),
    `many:1 (%)` = round(100 * mean(Orthology == "many:1"), 1),
    `No human ortholog (%)` = round(100 * mean(Orthology == "No human ortholog"), 1),
    `Median identity (%)` = round(median(identity, na.rm = TRUE), 1),
    `Identity >= 80% (%)` = round(100 * mean(identity >= 80, na.rm = TRUE), 1))
  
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

# Gene name, plus accession when several entries share a gene (e.g. Cryaa)
unique_labels <- function(gene, acc) {
  dup <- duplicated(gene) | duplicated(gene, fromLast = TRUE)
  ifelse(dup, paste0(gene, " (", str_split_fixed(acc, ";", 2)[, 1], ")"), gene)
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
pca <- prcomp(t(m), center = TRUE, scale. = TRUE)
var_pc <- summary(pca)$importance[2, 1:2] * 100

df <- as.data.frame(pca$x[, 1:2]) %>%
  mutate(Condition = factor(group_labels[match(as.character(group), group_codes)], levels = group_labels),
         Replicate = rep_label)

p_pca <- ggplot(df, aes(PC1, PC2, fill = Condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.25) +
  geom_point(shape = 22, size = 2.2, color = "black", stroke = 0.3) +   # square = 3 months, as in tear fluid
  geom_text_repel(aes(label = Replicate), size = label_mm, family = font_family,
                  min.segment.length = Inf, box.padding = 0.15, point.padding = 0.1, seed = 1, show.legend = FALSE) +
  scale_fill_manual(values = setNames(unname(col_disease), group_labels)) +
  labs(x = paste0("PC1 (", round(var_pc[1], 1), "%)"), y = paste0("PC2 (", round(var_pc[2], 1), "%)"),
       fill = NULL) +
  theme_pub() + theme(legend.position = "top")
save_fig(p_pca, "PCA_vitreous_D3_vs_ND3", mm_single, 80)
