####################################################################################################
#### Diagnostic accuracy of anti-HlyE and LPS antibodies in typhoid intestinal perforation in Niger
#### medRxiv 2026.10.06.26364924  (doi:10.64898/2026.10.06.26364924)
####
#### Reproduces the tables and figures of the manuscript from the public de-identified dataset
#### (dataset/TIP public dataset_deidentified.xlsx; Dryad doi:10.5061/dryad.kprr4xhn8).
####
#### Cohorts
####   - Full cohort            : all participants with non-missing case status
####                              (TIP, case = 1; controls with a confirmed alternative etiology, case = 0)
####   - Longitudinal sub-cohort: participants with all 4 antigen-isotypes non-missing at BOTH
####                              presentation and convalescence (= "primary analysis cohort")
####
#### Run from the repository root:  Rscript R/tip_analysis.R
#### Outputs are written to results/tables and results/figures.
####################################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(pROC)
  library(ggsci)
  library(gridExtra)
  library(ggpubr)
})

set.seed(123)

data_file <- file.path("dataset", "TIP public dataset_deidentified.xlsx")
if (!file.exists(data_file))
  stop("Cannot find ", data_file, ". Run this script from the repository root.")

outdir <- "results"
figdir <- file.path(outdir, "figures")
tabdir <- file.path(outdir, "tables")
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)
dir.create(tabdir, showWarnings = FALSE, recursive = TRUE)

save_tab <- function(df, stem) {
  write.csv(df, file.path(tabdir, paste0(stem, ".csv")), row.names = FALSE)
  invisible(df)
}

# PDF device that can draw Unicode (the ≥ in the age labels). The default pdf() device
# replaces it with ">=". Quartz on macOS, Cairo elsewhere.
pdf_dev <- if (capabilities("aqua")) {
  function(filename, width, height, ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
} else {
  grDevices::cairo_pdf
}

save_fig <- function(p, stem, width = 8, height = 7) {
  ggsave(plot = p, file.path(figdir, paste0(stem, ".pdf")), width = width, height = height, device = pdf_dev)
  ggsave(plot = p, file.path(figdir, paste0(stem, ".png")), width = width, height = height, dpi = 300)
}

log_lines <- character()
say <- function(...) {
  msg <- paste0(...)
  log_lines <<- c(log_lines, msg)
  cat(msg, "\n")
}
show <- function(df, title) {
  say("\n--- ", title, " ---")
  out <- capture.output(print(as.data.frame(df), row.names = FALSE))
  log_lines <<- c(log_lines, out)
  cat(out, sep = "\n")
}

####################################################################################################
#### 1. READ DATA  (one row per participant -> one row per participant x timepoint)
####################################################################################################

raw <- read_excel(data_file, sheet = "Compiled data") %>%
  mutate(id = row_number(), .before = 1)

# Public dataset coding: cohort 1 = TIP, 0 = control (confirmed alternative etiology),
# 2 = excluded (possible typhoid-related disease without confirmed perforation; case is NA).
stopifnot(all(is.na(raw$case) == (raw$cohort == 2)))

df.all <- raw %>%
  pivot_longer(cols = matches("^(hlye|lps)_ig[ag][12]$"),
               names_to = c("marker", "Timepoint"), names_pattern = "^(.*)([12])$",
               values_to = "value") %>%
  mutate(marker = recode(marker, hlye_iga = "HlyE IgA", hlye_igg = "HlyE IgG",
                         lps_iga = "LPS IgA", lps_igg = "LPS IgG"),
         Timepoint = as.integer(Timepoint)) %>%
  pivot_wider(names_from = marker, values_from = value) %>%
  # a participant has a row at a timepoint only if at least one assay was measured then
  filter(!(is.na(`HlyE IgA`) & is.na(`HlyE IgG`) & is.na(`LPS IgA`) & is.na(`LPS IgG`))) %>%
  mutate(
    tip        = factor(case),
    cohort_cat = factor(cohort, levels = c(0, 1), labels = c("Controls", "TIP")),
    age.cat    = factor(ifelse(age_patient < 10, "under10", "over10"),
                        levels = c("under10", "over10")),
    Sex        = factor(Sex, levels = c("Female", "Male"))
  )

say("Participants: ", nrow(raw), " | participant-timepoint rows: ", nrow(df.all))

# analysis frame: drop the excluded participants (case is NA)
df.comb <- df.all %>% filter(!is.na(case))

df.long <- df.comb %>%
  pivot_longer(cols = c("HlyE IgA", "HlyE IgG", "LPS IgA", "LPS IgG"),
               names_to = "antigen_iso", values_to = "Normalized") %>%
  separate(antigen_iso, c("antigen", "abisotype"), sep = " ", remove = FALSE) %>%
  mutate(antigen = tolower(antigen), abisotype = tolower(abisotype),
         antigen_iso = factor(antigen_iso,
                              levels = c("HlyE IgA", "HlyE IgG", "LPS IgA", "LPS IgG")))

####################################################################################################
#### 2. COHORTS  (Fig 1 flow counts)
####################################################################################################

ids_cc <- df.comb %>%
  filter(!is.na(`HlyE IgA`) & !is.na(`HlyE IgG`) & !is.na(`LPS IgA`) & !is.na(`LPS IgG`)) %>%
  group_by(id) %>%
  summarise(n_tp = n_distinct(Timepoint), .groups = "drop") %>%
  filter(n_tp == 2) %>%
  pull(id)

df.cc      <- df.comb %>% filter(id %in% ids_cc)
df.cc.long <- df.long %>% filter(id %in% ids_cc)

enrolled <- df.all %>% filter(Timepoint == 1)

flow <- tibble(
  Group = c("Enrolled with evaluable baseline IgA",
            "TIP",
            "Controls: confirmed alternative etiology",
            "Excluded: possible typhoid-related disease without confirmed perforation",
            "Full cohort (TIP + controls)",
            "Longitudinal sub-cohort (primary analysis cohort)",
            "  ... TIP",
            "  ... Controls"),
  n = c(nrow(enrolled),
        sum(enrolled$cohort == 1),
        sum(enrolled$cohort == 0),
        sum(enrolled$cohort == 2),
        sum(enrolled$cohort %in% c(0, 1)),
        length(ids_cc),
        df.cc %>% filter(Timepoint == 1, tip == 1) %>% nrow(),
        df.cc %>% filter(Timepoint == 1, tip == 0) %>% nrow())
) %>%
  mutate(pct_of_enrolled = sprintf("%.0f%%", 100 * n / nrow(enrolled)))

save_tab(flow, "Fig1_flow_counts")
show(flow, "Fig 1 flow counts")

# blood cultures among the excluded group (quoted in the Results text)
excl_bcx <- enrolled %>%
  filter(cohort == 2) %>%
  summarise(n = n(),
            bc_performed = sum(bc_performed == 1, na.rm = TRUE),
            styphi_pos   = sum(s_typhi == 1, na.rm = TRUE))
say("\nExcluded group: n = ", excl_bcx$n,
    "; blood cultures performed = ", excl_bcx$bc_performed,
    "; S. Typhi positive = ", excl_bcx$styphi_pos,
    sprintf(" (%.0f%%)", 100 * excl_bcx$styphi_pos / excl_bcx$bc_performed))

####################################################################################################
#### 3. TABLE 1 — participant characteristics
####################################################################################################

med_iqr <- function(x) sprintf("%.0f (%.0f-%.0f)", median(x, na.rm = TRUE),
                               quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
n_pct   <- function(k, N) sprintf("%d (%.0f)", k, 100 * k / N)

describe_cohort <- function(d, label) {
  d1 <- d %>% filter(Timepoint == 1)
  parts <- list(TIP = d1 %>% filter(tip == 1),
                Control = d1 %>% filter(tip == 0),
                Total = d1)
  row <- function(name, f) {
    tibble(Parameter = name,
           TIP = f(parts$TIP), Control = f(parts$Control), Total = f(parts$Total))
  }
  bind_rows(
    tibble(Parameter = label,
           TIP = paste0("n = ", nrow(parts$TIP)),
           Control = paste0("n = ", nrow(parts$Control)),
           Total = paste0("n = ", nrow(parts$Total))),
    row("Age (years)",       function(x) med_iqr(x$age_patient)),
    row("<10 years (%)",     function(x) n_pct(sum(x$age_patient < 10), nrow(x))),
    row(">=10 years (%)",    function(x) n_pct(sum(x$age_patient >= 10), nrow(x))),
    row("Female (%)",        function(x) n_pct(sum(x$Sex == "Female", na.rm = TRUE), nrow(x))),
    row("Male (%)",          function(x) n_pct(sum(x$Sex == "Male", na.rm = TRUE), nrow(x))),
    row("Blood culture performed (%)",
        function(x) n_pct(sum(x$bc_performed == 1, na.rm = TRUE), nrow(x))),
    row("Salmonella Typhi positive (%)*",
        function(x) {
          bc <- sum(x$bc_performed == 1, na.rm = TRUE)
          n_pct(sum(x$s_typhi == 1, na.rm = TRUE), bc)
        })
  )
}

table1 <- bind_rows(
  describe_cohort(df.comb, "Full cohort"),
  tibble(Parameter = "", TIP = "", Control = "", Total = ""),
  describe_cohort(df.cc, "Longitudinal sub-cohort (Primary analysis cohort)")
)
save_tab(table1, "Table1_participant_characteristics")
show(table1, "Table 1")

t1_tests <- function(d, label) {
  d1 <- d %>% filter(Timepoint == 1)
  bc <- d1 %>% filter(bc_performed == 1)
  tibble(
    Cohort = label,
    `Age, TIP vs control (Mann-Whitney p)` =
      format.pval(wilcox.test(age_patient ~ tip, data = d1)$p.value, digits = 3, eps = 1e-4),
    `Sex, TIP vs control (Fisher p)` =
      format.pval(fisher.test(table(d1$tip, d1$Sex))$p.value, digits = 3, eps = 1e-4),
    `Blood culture performed, TIP vs control (Fisher p)` =
      format.pval(fisher.test(table(d1$tip, replace_na(d1$bc_performed == 1, FALSE)))$p.value,
                  digits = 3, eps = 1e-4),
    `S. Typhi positivity, TIP vs control (Fisher p)` =
      format.pval(fisher.test(table(bc$tip, replace_na(bc$s_typhi == 1, FALSE)))$p.value,
                  digits = 3, eps = 1e-4)
  )
}
table1_tests <- bind_rows(t1_tests(df.comb, "Full cohort"),
                          t1_tests(df.cc, "Longitudinal sub-cohort"))
save_tab(table1_tests, "Table1_comparative_tests")
show(table1_tests, "Table 1 comparative tests")

####################################################################################################
#### 4. TABLE S1 — diagnoses of excluded participants and of controls
####################################################################################################

diagnosis_counts <- function(d) {
  d %>%
    mutate(Diagnosis = ifelse(tolower(`surgical diagnosis`) == "other" &
                                !is.na(other_presumed_diagnosis) & other_presumed_diagnosis != "0",
                              str_trim(as.character(other_presumed_diagnosis)),
                              `surgical diagnosis`)) %>%
    mutate(Diagnosis = str_to_sentence(Diagnosis)) %>%
    count(Diagnosis, name = "n") %>%
    arrange(desc(n), Diagnosis)
}

tableS1 <- diagnosis_counts(enrolled %>% filter(cohort == 2)) %>%
  bind_rows(tibble(Diagnosis = "Total", n = sum(enrolled$cohort == 2)))
save_tab(tableS1, "TableS1_excluded_participants")
show(tableS1, "Table S1: excluded participants")

tableS1b <- diagnosis_counts(enrolled %>% filter(cohort == 0))
save_tab(tableS1b, "TableS1b_control_diagnoses")
show(tableS1b, "Table S1b: control diagnoses")

####################################################################################################
#### 5. FIGURE 2 + TABLE S2 — distribution of baseline antibody responses
####################################################################################################

sig_map <- list(cutpoints = c(0, 1e-4, 1e-3, 1e-2, 0.05, 1),
                symbols = c("****", "***", "**", "*", "ns"))

boxplot_theme <- theme_classic() +
  theme(axis.title.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.title = element_blank(),
        strip.background = element_blank())

## --- Fig 2A: TIP vs controls, primary analysis cohort, baseline -------------------------------
fig2a <- df.cc.long %>%
  filter(Timepoint == 1) %>%
  ggplot(aes(x = cohort_cat, y = Normalized, fill = cohort_cat)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~antigen_iso, nrow = 1) +
  scale_y_continuous(trans = "log10") +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     comparisons = list(c("Controls", "TIP")),
                     symnum.args = sig_map, size = 3.2) +
  scale_fill_nejm(labels = c("Controls", "TIP")) +
  boxplot_theme + theme(axis.text.x = element_blank()) +
  ylab("ELISA units")
save_fig(fig2a, "Fig2A_boxplots_byCohort", width = 9, height = 4)

## --- Fig 2B: age-stratified ------------------------------------------------------------------
fig2b <- df.cc.long %>%
  filter(Timepoint == 1) %>%
  ggplot(aes(x = age.cat, y = Normalized, fill = cohort_cat)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~antigen_iso, nrow = 1) +
  scale_y_continuous(trans = "log10") +
  scale_x_discrete(labels = c("<10", "≥10")) +
  stat_compare_means(aes(group = cohort_cat), method = "wilcox.test",
                     label = "p.signif", symnum.args = sig_map, size = 3.2) +
  scale_fill_nejm(labels = c("Controls", "TIP")) +
  boxplot_theme +
  ylab("ELISA units")
save_fig(fig2b, "Fig2B_boxplots_byAge", width = 9, height = 4)

fig2 <- arrangeGrob(fig2a, fig2b, ncol = 1)
save_fig(fig2, "Fig2", width = 9, height = 8.5)

## --- p-values behind Figure 2 -----------------------------------------------------------------
p_fmt <- function(p) ifelse(p < 1e-4, "<0.0001", sprintf("%.4f", p))

mw_summary <- function(d) {
  d %>% summarise(
    n_TIP = sum(tip == 1), n_Controls = sum(tip == 0),
    median_TIP = median(Normalized[tip == 1], na.rm = TRUE),
    median_Controls = median(Normalized[tip == 0], na.rm = TRUE),
    p = wilcox.test(Normalized ~ tip)$p.value, .groups = "drop")
}

mw_table <- function(d) {
  bind_rows(
    d %>% group_by(antigen_iso) %>% mw_summary() %>% mutate(Stratum = "All ages", .before = 1),
    d %>% group_by(antigen_iso, age.cat) %>% mw_summary() %>%
      mutate(Stratum = ifelse(age.cat == "under10", "<10 years", ">=10 years"), .before = 1) %>%
      select(-age.cat)
  ) %>%
    mutate(across(starts_with("median"), ~ sprintf("%.1f", .x)), p = p_fmt(p)) %>%
    rename(Antigen_isotype = antigen_iso)
}

fig2_pvals <- mw_table(df.cc.long %>% filter(Timepoint == 1))
save_tab(fig2_pvals, "Fig2_pvalues_MannWhitney")
show(fig2_pvals, "Fig 2 Mann-Whitney comparisons (primary analysis cohort, baseline)")

## --- Table S2: blood-culture-confirmed vs not, among TIP cases --------------------------------
tableS2 <- df.cc.long %>%
  filter(Timepoint == 1, tip == 1) %>%
  mutate(bcx = ifelse(replace_na(s_typhi == 1, FALSE), "BCxpos", "BCxneg")) %>%
  group_by(antigen_iso) %>%
  summarise(n_BCxpos = sum(bcx == "BCxpos"),
            n_BCxneg = sum(bcx == "BCxneg"),
            median_BCxpos = median(Normalized[bcx == "BCxpos"], na.rm = TRUE),
            median_BCxneg = median(Normalized[bcx == "BCxneg"], na.rm = TRUE),
            p = wilcox.test(Normalized ~ bcx)$p.value, .groups = "drop") %>%
  mutate(across(starts_with("median"), ~ sprintf("%.1f", .x)), p = p_fmt(p)) %>%
  rename(Antigen_isotype = antigen_iso)
save_tab(tableS2, "TableS2_BCx_confirmed_vs_not")
show(tableS2, "Table S2: BCx-confirmed vs not BCx-confirmed TIP cases (Mann-Whitney)")

####################################################################################################
#### 6. ROC ANALYSIS — helper functions
####################################################################################################

get_roc_stats <- function(roc_obj, model_name, age_group) {
  auc_val <- as.numeric(roc_obj$auc)
  ci_auc  <- ci.auc(roc_obj)                          # DeLong
  set.seed(123)
  ci_coords <- ci.coords(roc_obj, x = "best", best.method = "youden",
                         ret = c("threshold", "sensitivity", "specificity", "youden"),
                         best.policy = "random")      # 2000 stratified bootstrap replicates
  thr <- coords(roc_obj, x = "best", best.method = "youden",
                transpose = FALSE, best.policy = "random")$threshold[1]
  fmt <- function(est, low, high)
    paste0(sprintf("%.3f", est), " (", sprintf("%.3f", low), "-", sprintf("%.3f", high), ")")

  # Balanced accuracy at the Youden-optimal threshold: mean of the sensitivity and specificity
  # in the adjacent columns; the interval is the bootstrap distribution of (sens + spec)/2.
  # pROC returns "youden" as sensitivity + specificity, hence the /2.
  bal_acc <- (ci_coords$sensitivity[2] + ci_coords$specificity[2]) / 2
  data.frame(
    Model = model_name, AgeGroup = age_group,
    N = length(roc_obj$cases) + length(roc_obj$controls),
    N_TIP = length(roc_obj$cases), N_Controls = length(roc_obj$controls),
    AUC_95CI = fmt(auc_val, ci_auc[1], ci_auc[3]),
    Sensitivity_95CI = fmt(ci_coords$sensitivity[2], ci_coords$sensitivity[1], ci_coords$sensitivity[3]),
    Specificity_95CI = fmt(ci_coords$specificity[2], ci_coords$specificity[1], ci_coords$specificity[3]),
    BalancedAccuracy_95CI = fmt(bal_acc, ci_coords$youden[1] / 2, ci_coords$youden[3] / 2),
    Youden_threshold = sprintf("%.1f", thr),
    stringsAsFactors = FALSE
  )
}

# the 7 models (4 single markers + 3 logistic-regression combinations) for one data frame;
# IgA-only (3 models) when four_ab = FALSE
build_rocs <- function(d, four_ab = TRUE) {
  out <- list()
  out$`HlyE IgA` <- roc(tip ~ `HlyE IgA`, data = d, ci = TRUE, quiet = TRUE)
  out$`LPS IgA`  <- roc(tip ~ `LPS IgA`,  data = d, ci = TRUE, quiet = TRUE)
  m.iga <- glm(tip ~ `HlyE IgA` + `LPS IgA`, family = "binomial", data = d)
  out$`Combined IgA (HlyE+LPS)` <- roc(m.iga$y, m.iga$fitted.values, ci = TRUE, quiet = TRUE)
  if (four_ab) {
    out$`HlyE IgG` <- roc(tip ~ `HlyE IgG`, data = d, ci = TRUE, quiet = TRUE)
    out$`LPS IgG`  <- roc(tip ~ `LPS IgG`,  data = d, ci = TRUE, quiet = TRUE)
    m.igg <- glm(tip ~ `HlyE IgG` + `LPS IgG`, family = "binomial", data = d)
    out$`Combined IgG (HlyE+LPS)` <- roc(m.igg$y, m.igg$fitted.values, ci = TRUE, quiet = TRUE)
    m.all <- glm(tip ~ `HlyE IgA` + `HlyE IgG` + `LPS IgA` + `LPS IgG`, family = "binomial", data = d)
    out$`Combined 4-Ab` <- roc(m.all$y, m.all$fitted.values, ci = TRUE, quiet = TRUE)
    out <- out[c("HlyE IgA", "HlyE IgG", "LPS IgA", "LPS IgG",
                 "Combined IgA (HlyE+LPS)", "Combined IgG (HlyE+LPS)", "Combined 4-Ab")]
  }
  out
}

build_strata <- function(d, four_ab = TRUE) {
  list("All ages"   = build_rocs(d, four_ab),
       "<10 years"  = build_rocs(d %>% filter(age_patient < 10), four_ab),
       ">=10 years" = build_rocs(d %>% filter(age_patient >= 10), four_ab))
}

roc_table <- function(roclist_by_stratum) {
  map_dfr(names(roclist_by_stratum), function(stratum) {
    rl <- roclist_by_stratum[[stratum]]
    map_dfr(names(rl), ~ get_roc_stats(rl[[.x]], .x, stratum))
  })
}

roc_panel <- function(rl, title) {
  labs_ <- map_chr(names(rl), function(nm) {
    r <- rl[[nm]]
    sprintf("%s, AUC %.2f (%.2f-%.2f)", nm, r$auc[1], r$ci[1], r$ci[3])
  })
  ggroc(unname(rl), size = 0.7) +
    theme_bw() +
    geom_abline(intercept = 1, slope = 1, linetype = "dashed", colour = "grey60") +
    scale_x_reverse(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
    scale_color_nejm(name = "", labels = labs_) +
    labs(title = title, x = "Specificity", y = "Sensitivity") +
    theme(legend.position = c(0.66, 0.24),
          legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
          legend.text = element_text(size = 7.5),
          legend.key.size = unit(0.8, "lines"),
          plot.title = element_text(size = 12, face = "bold"))
}

####################################################################################################
#### 7. TABLE 2 + FIGURE 3 — primary analysis cohort, baseline
####################################################################################################

rocs_main <- build_strata(df.cc %>% filter(Timepoint == 1))

say("\nCalculating Table 2 (bootstrap CIs) ...")
table2 <- roc_table(rocs_main)
save_tab(table2, "Table2_diagnostic_performance_baseline")
show(table2, "Table 2: diagnostic performance, primary analysis cohort at baseline")

fig3a <- roc_panel(rocs_main[["All ages"]],   "A. All ages")
fig3b <- roc_panel(rocs_main[["<10 years"]],  "B. <10 years")
fig3c <- roc_panel(rocs_main[[">=10 years"]], "C. ≥10 years")
save_fig(fig3a, "Fig3A_ROC_allages", 6, 6)
save_fig(fig3b, "Fig3B_ROC_under10", 6, 6)
save_fig(fig3c, "Fig3C_ROC_over10", 6, 6)
save_fig(arrangeGrob(fig3a, fig3b, fig3c, nrow = 1), "Fig3", width = 16, height = 5.6)

####################################################################################################
#### 8. FIGURE S1 + TABLE S3 — full cohort, IgA assays only
####################################################################################################

rocs_supp <- build_strata(df.comb %>% filter(Timepoint == 1), four_ab = FALSE)

say("\nCalculating Table S3 (full cohort, IgA) ...")
tableS3 <- roc_table(rocs_supp)
save_tab(tableS3, "TableS3_diagnostic_performance_fullcohort_IgA")
show(tableS3, "Table S3: IgA performance, full cohort at baseline")

d.iga <- df.long %>% filter(Timepoint == 1, abisotype == "iga")

figS1a <- d.iga %>%
  ggplot(aes(x = cohort_cat, y = Normalized, fill = cohort_cat)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~antigen_iso, nrow = 1) +
  scale_y_continuous(trans = "log10") +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     comparisons = list(c("Controls", "TIP")),
                     symnum.args = sig_map, size = 3.2) +
  scale_fill_nejm(labels = c("Controls", "TIP")) +
  boxplot_theme + theme(axis.text.x = element_blank()) +
  ylab("ELISA units") + labs(title = "A. All ages")

figS1b <- d.iga %>%
  ggplot(aes(x = age.cat, y = Normalized, fill = cohort_cat)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~antigen_iso, nrow = 1) +
  scale_y_continuous(trans = "log10") +
  scale_x_discrete(labels = c("<10", "≥10")) +
  stat_compare_means(aes(group = cohort_cat), method = "wilcox.test",
                     label = "p.signif", symnum.args = sig_map, size = 3.2) +
  scale_fill_nejm(labels = c("Controls", "TIP")) +
  boxplot_theme +
  ylab("ELISA units") + labs(title = "B. By age stratum")

figS1c <- roc_panel(rocs_supp[["All ages"]],   "C. ROC, all ages")
figS1d <- roc_panel(rocs_supp[["<10 years"]],  "D. ROC, <10 years")
figS1e <- roc_panel(rocs_supp[[">=10 years"]], "E. ROC, ≥10 years")

figS1 <- arrangeGrob(
  arrangeGrob(figS1a, figS1b, nrow = 1),
  arrangeGrob(figS1c, figS1d, figS1e, nrow = 1),
  nrow = 2, heights = c(1, 1.05))
save_fig(figS1, "FigS1_fullcohort_IgA", width = 14, height = 10)

figS1_pvals <- mw_table(d.iga) %>% mutate(Antigen_isotype = droplevels(Antigen_isotype))
save_tab(figS1_pvals, "FigS1_pvalues_fullcohort_IgA")
show(figS1_pvals, "Fig S1 Mann-Whitney comparisons (full cohort, baseline IgA)")

####################################################################################################
#### 9. FIGURE S2 + TABLE S4 — convalescence
####################################################################################################

figS2a <- df.cc.long %>%
  mutate(tp = factor(Timepoint, levels = c(1, 2),
                     labels = c("Presentation", "Convalescence"))) %>%
  ggplot(aes(x = tp, y = Normalized, fill = cohort_cat)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~antigen_iso, nrow = 1) +
  scale_y_continuous(trans = "log10") +
  stat_compare_means(aes(group = cohort_cat), method = "wilcox.test",
                     label = "p.signif", symnum.args = sig_map, size = 3.2) +
  scale_fill_nejm(labels = c("Controls", "TIP")) +
  theme_classic() +
  theme(axis.title.x = element_blank(), legend.position = "bottom",
        legend.title = element_blank(), strip.background = element_blank()) +
  ylab("ELISA units") + labs(title = "A. Antibody levels by timepoint")

figS2b <- df.cc.long %>%
  ggplot(aes(x = factor(Timepoint), y = Normalized, group = id, color = cohort_cat)) +
  geom_line(alpha = 0.45, linewidth = 0.35) +
  facet_wrap(~antigen_iso, nrow = 1) +
  scale_x_discrete(labels = c("Present.", "Conval."), expand = c(0.06, 0.06)) +
  scale_y_continuous(trans = "log10") +
  scale_color_nejm(name = "") +
  theme_classic() +
  theme(axis.title.x = element_blank(), legend.position = "bottom",
        strip.background = element_blank()) +
  ylab("ELISA units") + labs(title = "B. Paired individual trajectories")

save_fig(arrangeGrob(figS2a, figS2b, ncol = 1), "FigS2_convalescent", width = 11, height = 9)

rocs_t2 <- build_strata(df.cc %>% filter(Timepoint == 2))

say("\nCalculating convalescent diagnostic performance ...")
tableS4a <- roc_table(rocs_t2)
save_tab(tableS4a, "TableS4a_diagnostic_performance_convalescence")
show(tableS4a, "Table S4a: diagnostic performance at convalescence")

# presentation vs convalescence AUC (all ages). As in the manuscript analysis, roc.test is run
# with paired = FALSE, i.e. the two timepoints are compared as independent samples.
tableS4b <- tibble(
  Model = names(rocs_main[["All ages"]]),
  AUC_presentation = map_chr(rocs_main[["All ages"]],
                             ~ sprintf("%.3f (%.3f-%.3f)", .x$auc[1], .x$ci[1], .x$ci[3])),
  AUC_convalescence = map_chr(rocs_t2[["All ages"]],
                              ~ sprintf("%.3f (%.3f-%.3f)", .x$auc[1], .x$ci[1], .x$ci[3])),
  `DeLong p (unpaired)` = map2_chr(rocs_main[["All ages"]], rocs_t2[["All ages"]],
                                   ~ p_fmt(roc.test(.x, .y, method = "delong",
                                                    paired = FALSE)$p.value))
)
save_tab(tableS4b, "TableS4b_AUC_presentation_vs_convalescence")
show(tableS4b, "Table S4b: AUC, presentation vs convalescence (all ages)")

####################################################################################################
#### 10. SESSION LOG
####################################################################################################

writeLines(log_lines, file.path(outdir, "analysis_log.txt"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("\nDone. Outputs in:", outdir, "\n")
