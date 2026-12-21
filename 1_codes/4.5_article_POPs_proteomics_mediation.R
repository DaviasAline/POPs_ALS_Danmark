# A.Davias 
# Code pour figures et tableaux article POPs-proteomic et ALS mediation

source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")
results_POPs_proteomic <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.8_results_POPs_proteomic.rds")
results_mediation <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.9_results_mediation.rds")

lm_suffix <- "_sd" 
lm_scale_text <- if (lm_suffix == "_sd") "log-transformed" else "untransformed"
footer_lm <- paste0(
  "1All models are adjusted for baseline age and sex (except sex-stratified models), and for ALS status (except ALS-stratified models). ",
  "Adjusted models further account for smoking, body mass index, cholesterol, marital status and education. 
    2Estimated change in plasma protein level (NPX) associated with a one standard deviation increase in pre-disease ", lm_scale_text, " POP concentration. 
    3CI: Confidence interval. Only associations with a raw p-value < 0.05 (in at least one displayed model) are shown. 
    Green: positive association (p < 0.05); orange: negative association (p < 0.05).")

col_vars   <- c("Beta", "95% CI", "p-value", "FDR-corrected p-value")
col_green  <- "#CDEBC5"
col_orange <- "#FDD9B5"


# Fonction : data = main_results_lm filtré ; key = "model" ou "analysis" ; tags = valeurs de key à afficher ; labels = en-têtes
make_lm_table <- function(data, key, tags, labels, fdr_only = FALSE, note = NULL) {
  filter_col  <- if (fdr_only) "q.value_raw" else "p.value_raw"                 # critère de filtrage des lignes
  phrase_p    <- "a raw p-value < 0.05 (in at least one displayed model) are shown."
  stopifnot(grepl(phrase_p, footer_lm, fixed = TRUE))                           # base R : pas de masquage possible
  footer_text <- if (fdr_only) {
    sub(phrase_p, 
        "an FDR-corrected p-value < 0.05 (in at least one displayed model) are shown; FDR-corrected p-values < 0.05 are in bold.", 
        footer_lm, fixed = TRUE)
  } else footer_lm
  
  wide <- data |>
    group_by(exposure, outcome) |>
    filter(any(.data[[filter_col]] < 0.05, na.rm = TRUE)) |>                    # garde les couples avec au moins un p (ou q) < 0.05
    ungroup() |>
    arrange(exposure, outcome_group, outcome) |>
    select(all_of(key), exposure, outcome_group, outcome, 
           all_of(col_vars), estimate_raw, p.value_raw, q.value_raw) |>
    pivot_wider(names_from = all_of(key), 
                values_from = c(all_of(col_vars), estimate_raw, p.value_raw, q.value_raw))
  
  stopifnot("Aucune association ne passe le filtre" = nrow(wide) > 0)
  
  col_keys <- c("exposure", "outcome_group", "outcome", 
                paste0(rep(col_vars, times = length(tags)), "_", rep(tags, each = length(col_vars))))
  
  ft <- flextable(wide, col_keys = col_keys) |>
    set_header_labels(values = as.list(setNames(
      c("Pre-disease exposures", "Protein groups", "Proteins", rep(col_vars, length(tags))), col_keys))) |>
    add_header_row(values = c("Pre-disease exposures", "Protein groups", "Proteins", labels), 
                   colwidths = c(1, 1, 1, rep(length(col_vars), length(tags))), top = TRUE) |>
    add_footer_lines(c(footer_text, note)) |>
    theme_vanilla() |>
    align(align = "center", part = "all") |>
    merge_v(j = 1:3, part = "body") |>
    merge_v(j = 1:3, part = "header") |>
    bold(j = 1:3, part = "body") |>
    align(j = 1:3, align = "left", part = "all") |> 
    flextable::font(fontname = "Calibri", part = "all") |> 
    fontsize(size = 10, part = "all") |>
    padding(padding.top = 0, padding.bottom = 0, part = "all")
  
  # coloration et gras, bloc par bloc
  for (tg in tags) {
    p_col <- paste0("p.value_raw_", tg)
    q_col <- paste0("q.value_raw_", tg)
    b_col <- paste0("estimate_raw_", tg)
    cols  <- paste0(col_vars, "_", tg)
    i_pos <- as.formula(paste0("~ !is.na(`", p_col, "`) & `", p_col, "` < 0.05 & `", b_col, "` > 0"))
    i_neg <- as.formula(paste0("~ !is.na(`", p_col, "`) & `", p_col, "` < 0.05 & `", b_col, "` < 0"))
    i_sig <- as.formula(paste0("~ !is.na(`", p_col, "`) & `", p_col, "` < 0.05"))
    i_q   <- as.formula(paste0("~ !is.na(`", q_col, "`) & `", q_col, "` < 0.05"))
    ft <- ft |>
      bg(i = i_pos, j = cols, bg = col_green,  part = "body") |>
      bg(i = i_neg, j = cols, bg = col_orange, part = "body") |>
      bold(i = i_sig, j = paste0("p-value_", tg), part = "body")
    if (fdr_only) ft <- ft |> bold(i = i_q, j = paste0("FDR-corrected p-value_", tg), part = "body")
  }
  ft
}

## Tableaux (lm ajustés, filtrés sur FDR < 0.05 dans au moins une colonne affichée) ----
### Table 1 : unipolluant, tous les sujets + par statut ALS ----
table_1 <- make_lm_table(
  data = results_POPs_proteomic$main$main_results_lm |> 
    filter(analysis %in% c("main", "sensi_als_cases", "sensi_als_controls") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_als_cases", "sensi_als_controls"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nCases (N = 166)", "Sensitivity analysis\nControls (N = 332)"), 
  fdr_only = TRUE)

### Table 2 : copolluants, tous les sujets + par statut ALS ----
table_2 <- make_lm_table(
  data = results_POPs_proteomic$main$main_results_lm |> 
    filter(analysis %in% c("copollutant", "copollutant_als_cases", "copollutant_als_controls") & model == "adjusted"),
  key = "analysis", tags = c("copollutant", "copollutant_als_cases", "copollutant_als_controls"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nCases (N = 166)", "Sensitivity analysis\nControls (N = 332)"), 
  fdr_only = TRUE, 
  note = "4Copollutant models include all POP groups simultaneously (PCB-4 excluded).")

### Supplementary Table 1 : tous les sujets + par sexe ----
supplementary_table_1 <- make_lm_table(
  data = results_POPs_proteomic$main$main_results_lm |> 
    filter(analysis %in% c("main", "sensi_sex_m", "sensi_sex_f") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_sex_m", "sensi_sex_f"), 
  labels = c("Main analysis (N = 498)", "Sensitivity analysis\nMales (N = 303)", "Sensitivity analysis\nFemales (N = 195)"), 
  fdr_only = TRUE)

### Supplementary Table 2 : tous les sujets + sans outliers ----
supplementary_table_2 <- make_lm_table(
  data = results_POPs_proteomic$main$main_results_lm |> 
    filter(analysis %in% c("main", "sensi_outliers") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_outliers"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nwithout outlier sets"), 
  fdr_only = TRUE)

## Figures (volcano plots, lm ajustés) ----
### Figure 1 : POPs_sd_proteomic_figure_sensi_als ----
figure_1 <- results_POPs_proteomic$sensi_als$POPs_sd_proteomic_figure_sensi_als

### Figure 2 : copolluants, tous les sujets + par statut ALS  ----
figure_2 <- results_POPs_proteomic$copol$POPs_sd_proteomic_figure_forest_copol_als 

### Supplementary Figure 2 : sensi by sex ---- 
supplementary_figure_1 <- POPs_sd_proteomic_figure_sensi_sex

## Export ----
### Tableaux : un seul .docx en paysage ----
save_as_docx(
  values = list("Table 1" = table_1, 
                "Table 2" = table_2, 
                "Supplementary Table 1" = supplementary_table_1, 
                "Supplementary Table 2" = supplementary_table_2) |> 
    map(function(ft) fit_to_width(autofit(ft), max_width = 9)),
  path = "~/Documents/POP_ALS_2025_02_03/2_output/5.Article_POPs_proteomics_ALS_occurence/tables.docx",
  pr_section = officer::prop_section(page_size = officer::page_size(orient = "landscape")))

### Figures (1 et Supp. 1 : objets déjà créés en 1D) ----
ggsave("~/Documents/POP_ALS_2025_02_03/2_output/5.Article_POPs_proteomics_ALS_occurence/figure_1.png", 
       figure_1, 
       width = 14, height = 22, dpi = 300, limitsize = FALSE)
ggsave("~/Documents/POP_ALS_2025_02_03/2_output/5.Article_POPs_proteomics_ALS_occurence/figure_2.png", 
       figure_2, 
       width = 14, height = 20, dpi = 300, limitsize = FALSE)
ggsave("~/Documents/POP_ALS_2025_02_03/2_output/5.Article_POPs_proteomics_ALS_occurence/supplementary_figure_1.png", 
       supplementary_figure_1, 
       width = 14, height = 22, dpi = 300, limitsize = FALSE)
