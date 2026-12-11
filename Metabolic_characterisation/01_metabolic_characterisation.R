required <- c("tidyverse", "readxl")
missing_pkg <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg) > 0) stop("Install these packages first: ", paste(missing_pkg, collapse = ", "))

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

has_emm <- requireNamespace("emmeans", quietly = TRUE)
if (!has_emm) warning("emmeans not installed; falling back to t-tests with Holm correction")

# Files and folders
XLSX    <- "Supplementary_Data_S1_metabolic_characterisation_final.xlsx"
if (!file.exists(XLSX)) stop("Workbook not found: ", XLSX)
OUT_DIR <- "results_metabolic"
FIG_DIR <- file.path(OUT_DIR, "figures")
for (d in c(OUT_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Parameters
# The schedule was monthly, not weekly. Counting from the day diabetes was confirmed
# (one week after the last of seven daily STZ injections), the post-onset points fall
# at 1.02, 2.07 and 2.99 months, so they are named as months rather than as the
# nominal 4, 8 and 12 weeks, which would understate each by up to a week.
TP_LEVELS      <- c("Baseline", "Onset", "1 month", "2 months", "3 months")
TP_AXIS        <- c("Baseline", "Onset", "1 mo", "2 mo", "3 mo")  # short, for the x axis
GTT_TP         <- "1 month"   # the tolerance test was run at the 1-month point
FAST_HOURS     <- 6
EQUAL_VARIANCE <- TRUE    # TRUE: Student's t-test; FALSE: Welch's t-test
WITH_TABLES    <- FALSE   # include mean/SEM/N tables below Figure 1
SHOW_LEGEND    <- FALSE
SHOW_FOOTNOTE  <- FALSE
EVEN_X         <- TRUE    # evenly spaced x-axis positions

mm_single <- 90; mm_onehalf <- 140; mm_double <- 190
base_pt     <- 8
font_family <- "sans"
pdf_device  <- if (capabilities("cairo")) cairo_pdf else "pdf"

lev_group   <- c("Non-diabetic", "Diabetic")
lab_group   <- c("Nondiabetic", "Diabetic")
col_group   <- setNames(c("#7FBF7B", "#9970AB"), lev_group)
shape_group <- setNames(c(21, 22), lev_group)
OUTLINE     <- "black"

axis_spec <- tribble(
  ~panel, ~ymin, ~ymax, ~ystep,
  "A",       20,    60,      5,
  "B",        0,    40,     10,
  "C",       20,    60,      5,
  "D",        0,    20,      5,
  "E",        0,    40,     10,
  "F",        0,  4000,   1000
)
ax <- function(p) as.list(axis_spec[axis_spec$panel == p, ])

# Helpers
`%||%` <- function(a, b) if (is.null(a)) b else a
se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
p_stars <- function(p) case_when(is.na(p) ~ "", p < 0.0001 ~ "****", p < 0.001 ~ "***",
                                 p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

need_cols <- function(d, cols, sheet) {
  miss <- setdiff(cols, names(d))
  if (length(miss) > 0)
    stop("Sheet '", sheet, "' is missing: ", paste(miss, collapse = ", "))
  invisible(TRUE)
}


# DATA

weight <- read_excel(XLSX, sheet = "Body_weight")
need_cols(weight, c("Group", "Time point", "Feeding state", "Body weight (g)"),
          "Body_weight")
weight <- weight %>%
  transmute(group = factor(Group, levels = lev_group),
            tp = factor(`Time point`, levels = TP_LEVELS),
            # an order index, not a duration; EVEN_X spaces the points evenly anyway
            week = as.integer(tp),
            feeding = `Feeding state`, weight = as.numeric(`Body weight (g)`)) %>%
  filter(!is.na(weight))
if (anyNA(weight$tp)) stop("Body_weight has a time point outside TP_LEVELS")

gluc <- read_excel(XLSX, sheet = "Glucose_monitoring")
need_cols(gluc, c("Group", "Time point", "Feeding state", "Blood glucose (mM)"),
          "Glucose_monitoring")
gluc <- gluc %>%
  transmute(group = factor(Group, levels = lev_group),
            tp = factor(`Time point`, levels = TP_LEVELS),
            week = as.integer(tp),
            feeding = `Feeding state`, gluc_mM = as.numeric(`Blood glucose (mM)`)) %>%
  filter(!is.na(gluc_mM))
if (anyNA(gluc$tp)) stop("Glucose_monitoring has a time point outside TP_LEVELS")
if (any(gluc$feeding != "Ad libitum"))
  warning("Non-'Ad libitum' entries found in Glucose_monitoring")

gtt_raw <- read_excel(XLSX, sheet = "Glucose_tolerance_test", skip = 1)
time_cols <- names(gtt_raw)[str_detect(names(gtt_raw), "^[0-9]+ min")]
need_cols(gtt_raw, c("Group", "Animal", time_cols), "Glucose_tolerance_test")
gtt <- gtt_raw %>%
  # Animal is a real identity on this sheet: one row is one mouse, and its seven
  # times are columns of that row. The monitoring sheets have no such column,
  # because measurements there cannot be tied to an individual across time points.
  mutate(id = paste(Group, Animal, sep = "_")) %>%
  pivot_longer(all_of(time_cols), names_to = ".t", values_to = "gluc_mM") %>%
  transmute(id, group = factor(Group, levels = lev_group),
            time_min = readr::parse_number(.t),
            gluc_mM = as.numeric(gluc_mM)) %>%
  filter(!is.na(gluc_mM))

auc <- gtt %>%
  arrange(id, time_min) %>%
  group_by(id, group) %>%
  summarise(auc = sum(diff(time_min) * (head(gluc_mM, -1) + tail(gluc_mM, -1)) / 2),
            .groups = "drop")


# STATISTICS

compare_within <- function(df, value, within) {
  d <- df %>%
    transmute(group, y = {{ value }}, x = as.numeric({{ within }})) %>%
    filter(!is.na(y)) %>%
    mutate(xf = factor(x, levels = sort(unique(x))))
  if (has_emm) {
    fit <- lm(y ~ group * xf, data = d)
    as.data.frame(emmeans::contrast(emmeans::emmeans(fit, ~ group | xf),
                                    "pairwise", adjust = "sidak")) %>%
      transmute(x = as.numeric(as.character(xf)), estimate, p.value,
                test = "Two-way ANOVA, Sidak") %>%
      mutate(stars = p_stars(p.value))
  } else {
    d %>% group_by(x) %>%
      summarise(p.value = tryCatch(t.test(y ~ group, var.equal = EQUAL_VARIANCE)$p.value,
                                   error = function(e) NA_real_),
                # negated so this matches emmeans' "pairwise" direction, Non-diabetic
                # minus Diabetic; diff() alone would report the opposite sign
                estimate = tryCatch(-unname(diff(tapply(y, droplevels(group), mean, na.rm = TRUE))),
                                    error = function(e) NA_real_),
                .groups = "drop") %>%
      mutate(p.value = p.adjust(p.value, "holm"),
             test = paste0(if (EQUAL_VARIANCE) "Student" else "Welch", " t-test, Holm"),
             stars = p_stars(p.value))
  }
}

anova_table <- function(df, value, within, label) {
  d <- df %>% transmute(group, y = {{ value }}, xf = factor({{ within }})) %>% filter(!is.na(y))
  as.data.frame(anova(lm(y ~ group * xf, data = d))) %>%
    rownames_to_column("term") %>%
    mutate(response = label, .before = 1)
}

endpoint_label <- paste0("Unpaired ", if (EQUAL_VARIANCE) "Student's" else "Welch", " t-test")
endpoint_test <- function(f, data) {
  tibble(test = endpoint_label,
         p.value = t.test(f, data = data, var.equal = EQUAL_VARIANCE)$p.value) %>%
    mutate(stars = p_stars(p.value))
}

test_day <- weight %>% filter(tp == GTT_TP)
fasting  <- gtt %>% filter(time_min == 0)

stats_weight  <- compare_within(weight, weight, week)
stats_gluc    <- compare_within(gluc, gluc_mM, week)
stats_gtt     <- compare_within(gtt, gluc_mM, time_min)
stats_auc     <- endpoint_test(auc ~ group, auc)
stats_fasting <- endpoint_test(gluc_mM ~ group, fasting)
stats_wt_day  <- endpoint_test(weight ~ group, test_day)
anova_all     <- bind_rows(
  anova_table(weight, weight, week, "Body weight (g)"),
  anova_table(gluc, gluc_mM, week, "Blood glucose, ad libitum (mM)"),
  anova_table(gtt, gluc_mM, time_min, "Tolerance test glucose (mM)")
)

walk2(list(stats_weight, stats_gluc, stats_gtt, stats_auc, stats_fasting, stats_wt_day, anova_all),
      c("weight_by_week", "glucose_by_week", "gtt_by_time", "gtt_auc",
        "fasting_glucose", "weight_on_test_day", "two_way_anova"),
      ~ write_csv(.x, file.path(OUT_DIR, paste0("stats_", .y, ".csv"))))


# FIGURES

theme_pub <- function(base_size = base_pt) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(axis.text = element_text(color = "black", size = base_size),
          axis.title = element_text(face = "bold", size = base_size + 1),
          axis.line = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks.length = unit(1.2, "mm"),
          legend.title = element_blank(),
          legend.text = element_text(size = base_size),
          legend.key.size = unit(3.5, "mm"),
          legend.background = element_blank(),
          legend.key = element_blank(),
          plot.title = element_blank(),
          plot.caption = element_text(size = base_size - 1, hjust = 0),
          plot.margin = margin(2, 2, 2, 2, "mm"))
}

save_fig <- function(p, stem, width_mm, height_mm) {
  f <- file.path(FIG_DIR, stem)
  ggsave(paste0(f, ".pdf"), p, width = width_mm, height = height_mm, units = "mm", device = pdf_device)
  ggsave(paste0(f, ".png"), p, width = width_mm, height = height_mm, units = "mm", dpi = 300)
  invisible(f)
}

group_key <- list(size = 2.6, alpha = 1, stroke = 0.4, colour = OUTLINE)
group_scales <- function() list(
  scale_shape_manual(values = shape_group, labels = lab_group, name = NULL),
  scale_fill_manual(values = col_group, labels = lab_group, name = NULL),
  guides(shape = guide_legend(override.aes = group_key),
         fill  = guide_legend(override.aes = group_key))
)

# Time course
timecourse <- function(df, value, xvar, stats, panel, ylab, xlab,
                       xlabels = NULL, caption = NULL, legend = SHOW_LEGEND) {
  a <- ax(panel); lo <- a$ymin; hi <- a$ymax; rng <- hi - lo
  d <- df %>% transmute(group, x = as.numeric({{ xvar }}), y = {{ value }}) %>% filter(!is.na(y))
  xlev <- sort(unique(d$x))
  d <- d %>% mutate(xi = if (EVEN_X) match(x, xlev) else x)
  xpos <- if (EVEN_X) seq_along(xlev) else xlev
  wid  <- max(diff(range(xpos)), 1)
  s <- d %>% group_by(group, xi) %>%
    summarise(m = mean(y), lo = m - se(y), hi = m + se(y), .groups = "drop")
  st <- stats %>% mutate(xi = if (EVEN_X) match(x, xlev) else x) %>%
    left_join(d %>% group_by(xi) %>% summarise(top = max(y), .groups = "drop"), by = "xi") %>%
    mutate(ybar = pmin(top + 0.055 * rng, hi - 0.085 * rng),
           ytext = ybar + 0.005 * rng) %>%
    filter(stars != "")
  dg <- position_dodge(width = wid * 0.03)
  p <- ggplot(d, aes(xi, y, shape = group, fill = group, group = group)) +
    geom_point(size = 0.9, stroke = 0.15, colour = OUTLINE, alpha = 0.40,
               position = position_jitterdodge(jitter.width = wid * 0.014,
                                               dodge.width = wid * 0.03, seed = 1),
               na.rm = TRUE, show.legend = FALSE) +
    geom_line(data = s, aes(y = m, colour = group), linewidth = 0.5,
              position = dg, inherit.aes = TRUE, show.legend = FALSE) +
    geom_errorbar(data = s, aes(x = xi, ymin = lo, ymax = hi, group = group),
                  width = wid * 0.035, linewidth = 0.4, colour = OUTLINE,
                  position = dg, inherit.aes = FALSE) +
    geom_point(data = s, aes(y = m), size = 2.3, stroke = 0.4, colour = OUTLINE,
               position = dg, inherit.aes = TRUE)
  if (nrow(st) > 0 && length(xlev) <= 5)
    p <- p + geom_segment(data = st, aes(x = xi - 0.22, xend = xi + 0.22, y = ybar, yend = ybar),
                          inherit.aes = FALSE, linewidth = 0.35)
  p + geom_text(data = st, aes(x = xi, y = ytext, label = stars), inherit.aes = FALSE,
                size = (base_pt + 1) / ggplot2::.pt, family = font_family, vjust = 0) +
    group_scales() +
    scale_colour_manual(values = col_group, guide = "none") +
    scale_y_continuous(limits = c(lo, hi), breaks = seq(lo, hi, a$ystep), expand = c(0, 0)) +
    scale_x_continuous(breaks = xpos, labels = xlabels %||% as.character(xlev),
                       expand = expansion(mult = 0.09)) +
    labs(x = xlab, y = ylab, caption = caption) +
    theme_pub() +
    theme(legend.position = if (legend) "right" else "none")
}

# Summary table panel
stats_table_panel <- function(d, value, title, digits = 2) {
  tab <- d %>% transmute(group, tp, y = {{ value }}) %>%
    filter(!is.na(y)) %>% group_by(group, tp) %>%
    summarise(Mean = mean(y), SEM = se(y), N = n(), .groups = "drop")
  wks <- levels(droplevels(tab$tp))
  xs  <- c(0, 1.10, 1.95, 2.62, 3.80, 4.65, 5.32)
  g1  <- xs[2:4]; g2 <- xs[5:7]
  ytitle <- 0; ygrp <- -0.85; yhdr <- -1.58; y0 <- -2.34; dy <- 0.70
  ydata  <- y0 - dy * (seq_along(wks) - 1)
  fmt <- function(v) formatC(v, format = "f", digits = digits)
  
  cells <- bind_rows(
    tibble(x = mean(range(xs)), y = ytitle, lab = title, face = "bold", hj = 0.5),
    tibble(x = mean(g1), y = ygrp, lab = lab_group[1], face = "plain", hj = 0.5),
    tibble(x = mean(g2), y = ygrp, lab = lab_group[2], face = "plain", hj = 0.5),
    tibble(x = xs, y = yhdr, lab = c("Time point", "Mean", "SEM", "N", "Mean", "SEM", "N"),
           face = "plain", hj = 0.5)
  )
  for (i in seq_along(wks)) {
    r1 <- tab %>% filter(group == lev_group[1], tp == wks[i])
    r2 <- tab %>% filter(group == lev_group[2], tp == wks[i])
    cells <- bind_rows(cells, tibble(
      x = xs, y = ydata[i],
      lab = c(wks[i],
              fmt(r1$Mean), fmt(r1$SEM), as.character(r1$N),
              fmt(r2$Mean), fmt(r2$SEM), as.character(r2$N)),
      face = "plain", hj = 0.5))
  }
  pad <- 0.42
  rules <- tibble(
    x    = c(min(xs) - pad, min(xs) - pad, min(g1) - 0.3, min(g2) - 0.3,
             min(xs) - pad, min(xs) - pad),
    xend = c(max(xs) + pad, max(xs) + pad, max(g1) + 0.3, max(g2) + 0.3,
             max(xs) + pad, max(xs) + pad),
    y    = c(ytitle + 0.52, ytitle - 0.44, ygrp - 0.30, ygrp - 0.30,
             yhdr - 0.34, min(ydata) - 0.42),
    size = c(0.5, 0.35, 0.3, 0.3, 0.35, 0.5))
  
  ggplot() +
    geom_segment(data = rules, aes(x = x, xend = xend, y = y, yend = y, linewidth = I(size)),
                 colour = OUTLINE) +
    geom_text(data = cells, aes(x, y, label = lab, fontface = face, hjust = hj),
              size = (base_pt - 1) / ggplot2::.pt, family = font_family) +
    scale_x_continuous(expand = expansion(mult = 0.02)) +
    scale_y_continuous(expand = expansion(add = 0.35)) +
    theme_void(base_family = font_family) +
    theme(plot.margin = margin(5, 2, 1, 2, "mm"))
}

# Grouped dot plot
grouped_dots <- function(df, value, xvar, stats, panel, ylab, xlab,
                         xlabels = NULL, legend = SHOW_LEGEND) {
  a <- ax(panel); lo <- a$ymin; hi <- a$ymax; rng <- hi - lo
  d <- df %>% transmute(group, x = as.numeric({{ xvar }}), y = {{ value }}) %>% filter(!is.na(y))
  xlev <- sort(unique(d$x)); d <- d %>% mutate(xi = match(x, xlev))
  s <- d %>% group_by(group, xi) %>%
    summarise(m = mean(y), lo = m - se(y), hi = m + se(y), .groups = "drop")
  st <- stats %>% mutate(xi = match(x, xlev)) %>%
    left_join(d %>% group_by(xi) %>% summarise(top = max(y), .groups = "drop"), by = "xi") %>%
    mutate(ybar = pmin(top + 0.06 * rng, hi - 0.085 * rng), ytext = ybar + 0.005 * rng) %>%
    filter(stars != "")
  dg <- position_dodge(width = 0.62)
  ggplot(d, aes(xi, y, shape = group, fill = group, group = group)) +
    geom_point(size = 1.4, stroke = 0.25, colour = OUTLINE, alpha = 0.85,
               position = position_jitterdodge(jitter.width = 0.16, dodge.width = 0.62,
                                               seed = 1), na.rm = TRUE, show.legend = TRUE) +
    stat_summary(fun = mean, geom = "crossbar", fun.min = mean, fun.max = mean,
                 width = 0.42, linewidth = 0.45, colour = OUTLINE, fill = NA,
                 position = dg, na.rm = TRUE, show.legend = FALSE) +
    geom_errorbar(data = s, aes(x = xi, ymin = lo, ymax = hi, group = group),
                  width = 0.18, linewidth = 0.4, colour = OUTLINE,
                  position = dg, inherit.aes = FALSE) +
    geom_segment(data = st, aes(x = xi - 0.3, xend = xi + 0.3, y = ybar, yend = ybar),
                 inherit.aes = FALSE, linewidth = 0.35) +
    geom_text(data = st, aes(x = xi, y = ytext, label = stars), inherit.aes = FALSE,
              size = (base_pt + 1) / ggplot2::.pt, family = font_family, vjust = 0) +
    group_scales() +
    scale_y_continuous(limits = c(lo, hi), breaks = seq(lo, hi, a$ystep), expand = c(0, 0)) +
    scale_x_continuous(breaks = seq_along(xlev),
                       labels = xlabels %||% as.character(xlev),
                       expand = expansion(mult = 0.16)) +
    labs(x = xlab, y = ylab) +
    theme_pub() +
    theme(legend.position = if (legend) "right" else "none")
}

# Two-group dot plot
twogroup <- function(df, value, stars, panel, ylab) {
  a <- ax(panel); lo <- a$ymin; hi <- a$ymax; rng <- hi - lo
  d <- df %>% transmute(group, y = {{ value }}) %>% filter(!is.na(y))
  s <- d %>% group_by(group) %>%
    summarise(m = mean(y), lo = m - se(y), hi = m + se(y), .groups = "drop")
  ybar <- min(max(d$y) + 0.07 * rng, hi - 0.075 * rng)
  ggplot(d, aes(group, y)) +
    stat_summary(fun = mean, geom = "crossbar", fun.min = mean, fun.max = mean,
                 width = 0.55, linewidth = 0.4, colour = OUTLINE, fill = NA, na.rm = TRUE) +
    geom_errorbar(data = s, aes(x = group, ymin = lo, ymax = hi), width = 0.2,
                  linewidth = 0.4, colour = OUTLINE, inherit.aes = FALSE) +
    geom_point(aes(shape = group, fill = group), size = 1.7, stroke = 0.3, colour = OUTLINE,
               position = position_jitter(width = 0.11, height = 0, seed = 1), na.rm = TRUE) +
    annotate("segment", x = 1, xend = 2, y = ybar, yend = ybar, linewidth = 0.35) +
    annotate("text", x = 1.5, y = ybar + 0.005 * rng, label = stars, vjust = 0,
             size = (base_pt + 1) / ggplot2::.pt, family = font_family) +
    group_scales() +
    scale_y_continuous(limits = c(lo, hi), breaks = seq(lo, hi, a$ystep), expand = c(0, 0)) +
    scale_x_discrete(labels = lab_group) +
    labs(x = NULL, y = ylab) +
    theme_pub() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1, size = base_pt))
}

# Standalone panels
DAGGER <- "\u2020"
wk <- sort(unique(weight$week))
f1A <- timecourse(weight, weight, week, stats_weight, "A", "Body Weight (g)", "Time point",
                  xlabels = ifelse(TP_LEVELS[wk] == GTT_TP,
                                   paste0(TP_AXIS[wk], DAGGER), TP_AXIS[wk]),
                  caption = if (SHOW_FOOTNOTE)
                    paste0(DAGGER, " measured after a ", FAST_HOURS,
                           " h fast, on the day of the tolerance test"))
save_fig(f1A, "Fig1A_body_weight", mm_single * 1.15, 62)

f1B <- grouped_dots(gluc, gluc_mM, week, stats_gluc, "B", "Blood glucose (mM)",
                    "Time point", xlabels = TP_AXIS[sort(unique(gluc$week))])
save_fig(f1B, "Fig1B_glucose_ad_libitum", mm_single * 1.15, 60)

f2A <- twogroup(test_day, weight, stats_wt_day$stars, "C", "Body Weight (g)")
save_fig(f2A, "Fig2A_weight_on_test_day", mm_single * 0.72, 64)

f2B <- twogroup(fasting, gluc_mM, stats_fasting$stars, "D", "Blood glucose (mM)")
save_fig(f2B, "Fig2B_fasting_glucose", mm_single * 0.72, 64)

f2C <- timecourse(gtt, gluc_mM, time_min, stats_gtt, "E", "Blood glucose (mM)", "Time (min)")
save_fig(f2C, "Fig2C_tolerance_test", mm_single * 1.15, 62)

f2D <- twogroup(auc, auc, stats_auc$stars, "F", expression(bold(Glucose~AUC~(mM%.%min))))
save_fig(f2D, "Fig2D_tolerance_test_AUC", mm_single * 0.72, 64)

# Assembled figures
# free() arrived in patchwork 1.3.0; with an older one this block would fail at that
# call rather than be skipped, so the version is checked, not just the package.
has_pw <- requireNamespace("patchwork", quietly = TRUE) &&
  utils::packageVersion("patchwork") >= "1.3.0"
if (has_pw) {
  library(patchwork)
  tag <- theme(plot.tag = element_text(face = "bold", size = base_pt + 3))
  shared <- if (SHOW_LEGEND) {
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.box.margin = margin(-2, 0, 0, 0))
  } else {
    theme(legend.position = "none")
  }
  gathered  <- if (SHOW_LEGEND) "collect" else "keep"
  legend_mm <- if (SHOW_LEGEND) 6 else 0
  
  if (WITH_TABLES) {
    tA <- stats_table_panel(weight, weight,  "Body weight (g)")
    tB <- stats_table_panel(gluc,   gluc_mM, "Blood glucose (mM)")
    fig1 <- ((f1A | f1B) / (tA | tB)) +
      plot_layout(heights = c(2.0, 1), guides = gathered) +
      plot_annotation(tag_levels = list(c("A", "B", "", ""))) & tag & shared
    h1 <- 112 + legend_mm
  } else {
    fig1 <- (f1A | f1B) + plot_layout(guides = gathered) +
      plot_annotation(tag_levels = "A") & tag & shared
    h1 <- 70 + legend_mm
  }
  ggsave(file.path(FIG_DIR, "Figure_1_monitoring.pdf"), fig1,
         width = mm_double, height = h1, units = "mm", device = pdf_device)
  ggsave(file.path(FIG_DIR, "Figure_1_monitoring.png"), fig1,
         width = mm_double, height = h1, units = "mm", dpi = 300)
  
  fig2 <- (f2A | f2B) / (free(f2C, type = "label", side = "b") | f2D) +
    plot_layout(guides = gathered) +
    plot_annotation(tag_levels = "A") & tag & shared
  h2 <- 144 + legend_mm
  ggsave(file.path(FIG_DIR, "Figure_2_tolerance_test.pdf"), fig2,
         width = mm_double, height = h2, units = "mm", device = pdf_device)
  ggsave(file.path(FIG_DIR, "Figure_2_tolerance_test.png"), fig2,
         width = mm_double, height = h2, units = "mm", dpi = 300)
} else {
  message("Assembled figures skipped: patchwork >= 1.3.0 is needed for free(). ",
          "The six standalone panels were written anyway.")
}


# SUMMARY TABLES

summary_weight <- weight %>% group_by(tp, feeding, group) %>%
  summarise(Mean = round(mean(weight), 2), SEM = round(se(weight), 2), N = n(), .groups = "drop")
summary_gluc <- gluc %>% group_by(tp, group) %>%
  summarise(Mean = round(mean(gluc_mM), 2), SEM = round(se(gluc_mM), 2), N = n(), .groups = "drop")
summary_gtt <- gtt %>% group_by(group, time_min) %>%
  summarise(Mean = round(mean(gluc_mM), 2), SEM = round(se(gluc_mM), 2), N = n(), .groups = "drop")
summary_auc <- auc %>% group_by(group) %>%
  summarise(Mean = round(mean(auc), 1), SEM = round(se(auc), 1), N = n(), .groups = "drop")

walk2(list(summary_weight, summary_gluc, summary_gtt, summary_auc),
      c("body_weight", "glucose", "tolerance_test", "tolerance_test_auc"),
      ~ write_csv(.x, file.path(OUT_DIR, paste0("summary_", .y, ".csv"))))

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info_metabolic.txt"))
