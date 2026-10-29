required <- c("tidyverse", "openxlsx")
missing_pkg <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg) > 0) stop("Install these packages first: ", paste(missing_pkg, collapse = ", "))

suppressPackageStartupMessages({
  library(tidyverse)
  library(openxlsx)
})

# Run from the repository folder after the tear fluid and vitreous scripts
files <- c(`Tear fluid` = "tear_fluid/results_limma/translatability/Supplementary_orthology_all_proteins.xlsx",
           Vitreous     = "vitreous/results_limma/translatability/Supplementary_orthology_all_proteins.xlsx")
missing_files <- files[!file.exists(files)]
if (length(missing_files) > 0) stop("Run the tear fluid and vitreous scripts first: ", paste(missing_files, collapse = ", "))

OUT_DIR <- "results_orthology"
dir.create(OUT_DIR, showWarnings = FALSE)

mm_single <- 90
base_pt   <- 8
tiff_dpi  <- 1000
font_family <- "sans"
pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"

col_tissue <- c("Tear fluid" = "#007780", "Vitreous" = "#78CCCD")
orth_levels <- c("1:1", "many:1", "1:many or many:many", "No human ortholog")

orth <- imap_dfr(files, ~ read.xlsx(.x, sheet = "All_proteins", check.names = FALSE) %>%
                   transmute(Tissue = .y, Orthology))

summary_orth <- orth %>%
  mutate(Orthology = ifelse(Orthology %in% c("1:many", "many:many"), "1:many or many:many", Orthology),
         Orthology = factor(Orthology, levels = orth_levels)) %>%
  count(Tissue, Orthology, .drop = FALSE) %>%
  group_by(Tissue) %>%
  mutate(Proteins = sum(n), Percent = 100 * n / Proteins) %>%
  ungroup() %>%
  mutate(Tissue_label = paste0(Tissue, " (n = ", Proteins, ")"))
print(summary_orth)

col_label <- setNames(unname(col_tissue[distinct(summary_orth, Tissue, Tissue_label)$Tissue]),
                      distinct(summary_orth, Tissue, Tissue_label)$Tissue_label)

p <- ggplot(summary_orth, aes(Orthology, Percent, fill = Tissue_label)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, color = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f", Percent)), position = position_dodge(width = 0.75),
            vjust = -0.4, size = (base_pt - 1) / ggplot2::.pt, family = font_family) +
  scale_fill_manual(values = col_label) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_x_discrete(labels = c("1:1" = "1:1", "many:1" = "many:1",
                              "1:many or many:many" = "1:many or\nmany:many",
                              "No human ortholog" = "No human\northolog")) +
  labs(x = NULL, y = "Proteins (%)", fill = NULL) +
  theme_classic(base_size = base_pt, base_family = font_family) +
  theme(axis.text = element_text(color = "black", size = base_pt - 1),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size = base_pt - 1), legend.key.size = unit(3, "mm"),
        legend.position = "top", legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(2, 2, 2, 2, "mm"))

f <- file.path(OUT_DIR, "orthology_tear_vs_vitreous")
ggsave(paste0(f, ".pdf"), p, width = mm_single, height = 70, units = "mm", device = pdf_device)
ggsave(paste0(f, ".tiff"), p, width = mm_single, height = 70, units = "mm", dpi = tiff_dpi, compression = "lzw")
ggsave(paste0(f, ".png"), p, width = mm_single, height = 70, units = "mm", dpi = 300)

wb <- createWorkbook()
addWorksheet(wb, "Orthology_summary")
writeData(wb, "Orthology_summary",
          summary_orth %>% transmute(Tissue, Orthology, Proteins = n, `Percent (%)` = round(Percent, 1)),
          headerStyle = createStyle(textDecoration = "bold"))
saveWorkbook(wb, file.path(OUT_DIR, "orthology_tear_vs_vitreous.xlsx"), overwrite = TRUE)
