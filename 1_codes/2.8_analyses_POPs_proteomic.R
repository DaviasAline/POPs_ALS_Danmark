# Aline Davias
# July 08, 2026
# Analysis of proteomic levels depending on POPs exposure and mediation analyses

# Data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")

# Préparation des données ----
bdd_danish <- bdd_danish |>
  mutate(across(all_of(c(POPs_group, POPs_included)),                           # log-exposures standardisées (_sd)
                ~as.numeric(scale(log(.x))),
                .names = "{.col}_sd"))

bdd_danish <- bdd_danish |>
  mutate(across(all_of(POPs_group),                                             # exposures brutes standardisées (_z)
                ~as.numeric(scale(.x)),
                .names = "{.col}_z"))

# PARTIE 1 : Associations entre POPs et proteins ----

## Paramètres ----
outlier_k <- 4                                                                  # seuil |z| (sur l'exposition brute) pour la sensibilité sans outliers
lm_suffix <- "_sd"                                                              # échelle des lm : "_sd" = log-SD ; "_z" = SD des valeurs brutes
lm_scale_text <- if (lm_suffix == "_sd") "log-transformed" else "untransformed"

## Covariables ----
cov_base       <- "sex + baseline_age + as.factor(als)"
cov_adj        <- paste(cov_base, "smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i", sep = " + ")

cov_base_nosex <- "baseline_age + as.factor(als)"                               # sensibilité par sexe : pas d'ajustement sur sex
cov_adj_nosex  <- paste(cov_base_nosex, "smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i", sep = " + ")

cov_base_noals <- "sex + baseline_age"                                          # sensibilité par statut ALS : pas d'ajustement sur als
cov_adj_noals  <- paste(cov_base_noals, "smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i", sep = " + ")

## Fonctions utilitaires ----
remove_outlier_sets <- function(expo, data = bdd_danish) {                      # exclusion du set entier si un membre est outlier
  z_expo <- as.numeric(scale(data[[expo]]))
  sets_outliers <- unique(data$match[which(abs(z_expo) > outlier_k)])
  data[!(data$match %in% sets_outliers), ]
}

fit_lm_term <- function(expo, out, covs, data, analysis_name, model_name) {     # lm + extraction du terme d'exposition
  terme <- paste0(expo, lm_suffix)
  formule <- as.formula(paste0(out, " ~ ", terme, " + ", covs))
  lm(formule, data = data) |> 
    tidy(conf.int = TRUE) |> 
    filter(term == terme) |> 
    mutate(analysis = analysis_name, 
           model = model_name)
}

## Préparation des combinaisons de variables ----
analysis_grid_uni <- expand_grid(
  exposure = POPs_group,
  outcome = proteomic)                                                          

analysis_grid_copol <- tibble(outcome = proteomic)                            


## 1A. MODELES GAM (EDF, p-value du lissé) ----
main_results_gam_uni <- analysis_grid_uni |>
  mutate(
    # base model main             
    base_model = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_base))
      mgcv::gam(formule, data = bdd_danish, method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "main", 
               model = "base")}),
    
    # adjusted model main
    adjusted_model = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_adj))
      mgcv::gam(formule, data = bdd_danish, method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "main", 
               model = "adjusted")}), 
    
    # base model sensi sex female 
    base_model_sensi_sex_f = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_base_nosex))
      mgcv::gam(formule, data = bdd_danish |> filter(sex == "Female"), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_sex_f", 
               model = "base")}),
    
    # adjusted model sensi sex female 
    adjusted_model_sensi_sex_f = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_adj_nosex))
      mgcv::gam(formule, data = bdd_danish |> filter(sex == "Female"), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_sex_f", 
               model = "adjusted")}), 
    
    # base model sensi sex male 
    base_model_sensi_sex_m = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_base_nosex))
      mgcv::gam(formule, data = bdd_danish |> filter(sex == "Male"), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_sex_m", 
               model = "base")}),
    
    # adjusted model sensi sex male 
    adjusted_model_sensi_sex_m = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_adj_nosex))
      mgcv::gam(formule, data = bdd_danish |> filter(sex == "Male"), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_sex_m", 
               model = "adjusted")}), 
    
    # base model sensi als cases 
    base_model_sensi_als_cases = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_base_noals))
      mgcv::gam(formule, data = bdd_danish |> filter(als == 1), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_als_cases", 
               model = "base")}),
    
    # adjusted model sensi als cases 
    adjusted_model_sensi_als_cases = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_adj_noals))
      mgcv::gam(formule, data = bdd_danish |> filter(als == 1), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_als_cases", 
               model = "adjusted")}), 
    
    # base model sensi als controls  
    base_model_sensi_als_controls = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_base_noals))
      mgcv::gam(formule, data = bdd_danish |> filter(als == 0), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_als_controls", 
               model = "base")}),
    
    # adjusted model sensi als controls (= modèle A -> B pour la médiation)
    adjusted_model_sensi_als_controls = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_adj_noals))
      mgcv::gam(formule, data = bdd_danish |> filter(als == 0), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_als_controls", 
               model = "adjusted")}),
    
    # base model sensi outliers
    base_model_sensi_outliers = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_base))
      mgcv::gam(formule, data = remove_outlier_sets(exp), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_outliers", 
               model = "base")}),
    
    # adjusted model sensi outliers
    adjusted_model_sensi_outliers = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ s(", exp, ") + ", cov_adj))
      mgcv::gam(formule, data = remove_outlier_sets(exp), method = "REML") |> 
        tidy(parametric = FALSE) |> 
        filter(term == paste0("s(", exp, ")")) |> 
        mutate(analysis = "sensi_outliers", 
               model = "adjusted")})) |>
  pivot_longer(
    cols = c(base_model, adjusted_model, 
             base_model_sensi_sex_f, adjusted_model_sensi_sex_f, 
             base_model_sensi_sex_m, adjusted_model_sensi_sex_m, 
             base_model_sensi_als_cases, adjusted_model_sensi_als_cases, 
             base_model_sensi_als_controls, adjusted_model_sensi_als_controls, 
             base_model_sensi_outliers, adjusted_model_sensi_outliers), 
    names_to = NULL, 
    values_to = "model_summary") |>
  unnest(model_summary) |>
  select(-term)

### GAM copollutant (adjusted uniquement, pas de sensibilité outliers) ----
copollutant_formula <- paste0("s(", setdiff(POPs_group, "PCB_4"), ")", collapse = " + ")

main_results_gam_copol <- analysis_grid_copol |>
  mutate(
    adjusted_model = map(outcome, function(out) {
      formule <- as.formula(paste0(out, " ~ ", copollutant_formula, " + ", cov_adj))
      mgcv::gam(formule, data = bdd_danish, method = "REML") |> 
        tidy(parametric = FALSE) |> 
        mutate(exposure = str_remove_all(term, "^s\\(|\\)$")) |>               # "s(OCP_HCB)" -> "OCP_HCB"
        select(-term) |> 
        mutate(analysis = "copollutant", model = "adjusted")
    })) |> 
  pivot_longer(
    cols = c(adjusted_model), 
    names_to = NULL, 
    values_to = "model_summary") |>
  unnest(model_summary)

### FDR et mise en forme (GAM) ----
main_results_gam <- bind_rows(main_results_gam_uni, main_results_gam_copol) |>
  group_by(model, analysis) |>
  mutate(q.value_raw = p.adjust(p.value, method = "fdr")) |>
  ungroup() |>
  mutate(
    exposure_raw = exposure,                                                    # noms bruts, nécessaires pour refaire les GAM dans les figures
    outcome_raw = outcome,
    edf_raw = edf, 
    EDF = sprintf("%.1f", edf),
    p.value_raw = p.value, 
    "p-value" = ifelse(p.value < 0.01, "<0.01", number(p.value, accuracy = 0.01, decimal.mark = ".")), 
    "FDR-corrected p-value" = ifelse(q.value_raw < 0.01, "<0.01", number(q.value_raw, accuracy = 0.01, decimal.mark = ".")), 
    is_q_significant = if_else(q.value_raw < 0.05, "FDR-corrected p-value < 0.05", "FDR-corrected p-value ≥ 0.05"),
    is_p_significant = if_else(p.value_raw < 0.05, "p-value < 0.05", "p-value ≥ 0.05"),
    outcome_group = case_when(str_detect(outcome, 'proteomic_immun_res') ~ "Immune response", 
                              str_detect(outcome, 'proteomic_metabolism') ~ "Metabolism", 
                              str_detect(outcome, 'proteomic_neuro_explo') ~ "Neuro-exploratory"), 
    outcome = str_replace(outcome, "proteomic_metabolism_|proteomic_neuro_explo_|proteomic_immun_res_", ""), 
    exposure_group = fct_recode(exposure, 
                                "OCP" = "OCP_HCB",
                                "OCP" = "OCP_β_HCH",
                                "PCB" = "PCB_4",
                                "PCB" = "PCB_DL",
                                "PCB" = "PCB_NDL",
                                "OCP" = "Σchlordane",
                                "OCP" = "ΣDDT",
                                "PBDE" = "ΣPBDE"), 
    exposure = fct_recode(exposure, 
                          "HCB" = "OCP_HCB",
                          "β-HCH" = "OCP_β_HCH",
                          "PCB-4" = "PCB_4",
                          "PCB-DL" = "PCB_DL",
                          "PCB-NDL" = "PCB_NDL")) |>
  select(
    analysis, model,
    exposure_group, exposure, exposure_raw,
    outcome_group, outcome, outcome_raw,
    EDF, edf_raw, statistic,      
    "p-value", p.value_raw, 
    "FDR-corrected p-value", q.value_raw, 
    is_p_significant, is_q_significant)

rm(main_results_gam_uni, main_results_gam_copol, copollutant_formula)


## 1B. MODELES LINEAIRES (Beta, IC) ----
main_results_lm_uni <- analysis_grid_uni |>
  mutate(
    base_model = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_base, bdd_danish, "main", "base")}),
    
    adjusted_model = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_adj, bdd_danish, "main", "adjusted")}),
    
    base_model_sensi_sex_f = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_base_nosex, bdd_danish |> filter(sex == "Female"), "sensi_sex_f", "base")}),
    
    adjusted_model_sensi_sex_f = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_adj_nosex, bdd_danish |> filter(sex == "Female"), "sensi_sex_f", "adjusted")}),
    
    base_model_sensi_sex_m = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_base_nosex, bdd_danish |> filter(sex == "Male"), "sensi_sex_m", "base")}),
    
    adjusted_model_sensi_sex_m = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_adj_nosex, bdd_danish |> filter(sex == "Male"), "sensi_sex_m", "adjusted")}),
    
    base_model_sensi_als_cases = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_base_noals, bdd_danish |> filter(als == 1), "sensi_als_cases", "base")}),
    
    adjusted_model_sensi_als_cases = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_adj_noals, bdd_danish |> filter(als == 1), "sensi_als_cases", "adjusted")}),
    
    base_model_sensi_als_controls = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_base_noals, bdd_danish |> filter(als == 0), "sensi_als_controls", "base")}),
    
    adjusted_model_sensi_als_controls = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_adj_noals, bdd_danish |> filter(als == 0), "sensi_als_controls", "adjusted")}),
    
    base_model_sensi_outliers = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_base, remove_outlier_sets(expo), "sensi_outliers", "base")}),
    
    adjusted_model_sensi_outliers = map2(exposure, outcome, function(expo, out) {
      fit_lm_term(expo, out, cov_adj, remove_outlier_sets(expo), "sensi_outliers", "adjusted")})) |> 
  pivot_longer(
    cols = c(base_model, adjusted_model, 
             base_model_sensi_sex_f, adjusted_model_sensi_sex_f, 
             base_model_sensi_sex_m, adjusted_model_sensi_sex_m, 
             base_model_sensi_als_cases, adjusted_model_sensi_als_cases, 
             base_model_sensi_als_controls, adjusted_model_sensi_als_controls, 
             base_model_sensi_outliers, adjusted_model_sensi_outliers), 
    names_to = NULL, 
    values_to = "model_summary") |>
  unnest(model_summary) |>
  select(-term)

### lm copollutant (adjusted uniquement) : tous les sujets + par statut ALS ----
copollutant_terms_lm <- paste0(setdiff(POPs_group, "PCB_4"), lm_suffix)
copollutant_formula_lm <- paste(copollutant_terms_lm, collapse = " + ")

fit_lm_copol <- function(out, covs, data, analysis_name) {                      # lm copolluants + extraction des termes d'exposition
  formule <- as.formula(paste0(out, " ~ ", copollutant_formula_lm, " + ", covs))
  lm(formule, data = data) |> 
    tidy(conf.int = TRUE) |> 
    filter(term %in% copollutant_terms_lm) |> 
    mutate(exposure = str_remove(term, paste0(lm_suffix, "$"))) |>              # "OCP_HCB_sd" -> "OCP_HCB"
    select(-term) |> 
    mutate(analysis = analysis_name, model = "adjusted")
}

main_results_lm_copol <- analysis_grid_copol |>
  mutate(
    adjusted_model = map(outcome, function(out) {
      fit_lm_copol(out, cov_adj, bdd_danish, "copollutant")}),
    
    adjusted_model_als_cases = map(outcome, function(out) {
      fit_lm_copol(out, cov_adj_noals, bdd_danish |> filter(als == 1), "copollutant_als_cases")}),
    
    adjusted_model_als_controls = map(outcome, function(out) {
      fit_lm_copol(out, cov_adj_noals, bdd_danish |> filter(als == 0), "copollutant_als_controls")})) |> 
  pivot_longer(
    cols = c(adjusted_model, adjusted_model_als_cases, adjusted_model_als_controls), 
    names_to = NULL, 
    values_to = "model_summary") |>
  unnest(model_summary)

### FDR et mise en forme (lm) ----
main_results_lm <- bind_rows(main_results_lm_uni, main_results_lm_copol) |>
  group_by(model, analysis) |>
  mutate(q.value_raw = p.adjust(p.value, method = "fdr")) |>
  ungroup() |>
  mutate(
    exposure_raw = exposure,
    outcome_raw = outcome,
    estimate_raw = estimate,
    conf.low_raw = conf.low,
    conf.high_raw = conf.high,
    Beta = sprintf("%.3f", estimate),
    "95% CI" = paste(sprintf("%.3f", conf.low), ", ", sprintf("%.3f", conf.high), sep = ''),
    p.value_raw = p.value, 
    "p-value" = ifelse(p.value < 0.01, "<0.01", number(p.value, accuracy = 0.01, decimal.mark = ".")), 
    "FDR-corrected p-value" = ifelse(q.value_raw < 0.01, "<0.01", number(q.value_raw, accuracy = 0.01, decimal.mark = ".")), 
    is_q_significant = if_else(q.value_raw < 0.05, "FDR-corrected p-value < 0.05", "FDR-corrected p-value ≥ 0.05"),
    is_p_significant = if_else(p.value_raw < 0.05, "p-value < 0.05", "p-value ≥ 0.05"),
    outcome_group = case_when(str_detect(outcome, 'proteomic_immun_res') ~ "Immune response", 
                              str_detect(outcome, 'proteomic_metabolism') ~ "Metabolism", 
                              str_detect(outcome, 'proteomic_neuro_explo') ~ "Neuro-exploratory"), 
    outcome = str_replace(outcome, "proteomic_metabolism_|proteomic_neuro_explo_|proteomic_immun_res_", ""), 
    exposure_group = fct_recode(exposure, 
                                "OCP" = "OCP_HCB",
                                "OCP" = "OCP_β_HCH",
                                "PCB" = "PCB_4",
                                "PCB" = "PCB_DL",
                                "PCB" = "PCB_NDL",
                                "OCP" = "Σchlordane",
                                "OCP" = "ΣDDT",
                                "PBDE" = "ΣPBDE"), 
    exposure = fct_recode(exposure, 
                          "HCB" = "OCP_HCB",
                          "β-HCH" = "OCP_β_HCH",
                          "PCB-4" = "PCB_4",
                          "PCB-DL" = "PCB_DL",
                          "PCB-NDL" = "PCB_NDL")) |>
  select(
    analysis, model,
    exposure_group, exposure, exposure_raw,
    outcome_group, outcome, outcome_raw,
    Beta, estimate_raw, conf.low_raw, conf.high_raw, "95% CI", 
    "p-value", p.value_raw, 
    "FDR-corrected p-value", q.value_raw, 
    is_p_significant, is_q_significant)

rm(analysis_grid_uni, analysis_grid_copol, 
   main_results_lm_uni, main_results_lm_copol, 
   copollutant_terms_lm, copollutant_formula_lm)


## 1C. TABLEAUX FLEXTABLE (lm, filtrés sur p < 0.05) ----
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

### POPs_sd_proteomic_table ----
POPs_sd_proteomic_table <- make_lm_table(
  data = main_results_lm |> filter(analysis == "main" & model %in% c("base", "adjusted")),
  key = "model", tags = c("base", "adjusted"), 
  labels = c("Base model", "Adjusted model"))

### POPs_sd_proteomic_table_copol ----
POPs_sd_proteomic_table_copol <- make_lm_table(
  data = main_results_lm |> filter(analysis == "copollutant" & model == "adjusted"),
  key = "model", tags = "adjusted", 
  labels = "Copollutant adjusted model")

### POPs_sd_proteomic_table_sensi_sex ----
POPs_sd_proteomic_table_sensi_sex <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("main", "sensi_sex_m", "sensi_sex_f") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_sex_m", "sensi_sex_f"), 
  labels = c("Main analysis (N = 498)", "Sensitivity analysis\nMales (N = 303)", "Sensitivity analysis\nFemales (N = 195)"))

### POPs_sd_proteomic_table_sensi_als ----
POPs_sd_proteomic_table_sensi_als <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("main", "sensi_als_cases", "sensi_als_controls") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_als_cases", "sensi_als_controls"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nCases (N = 166)", "Sensitivity analysis\nControls (N = 332)"))

### POPs_sd_proteomic_table_sensi_outliers ----
POPs_sd_proteomic_table_sensi_outliers <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("main", "sensi_outliers") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_outliers"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nwithout outlier sets"))


## 1D. FOREST PLOTS ET VOLCANO PLOTS (lm) ----
x_label_forest <- paste0("Beta (95% CI), NPX per SD increase in ", lm_scale_text, " exposure")
exposure_order <- c("PCB-DL", "PCB-NDL", "Σchlordane", "HCB", "ΣDDT", "β-HCH", "ΣPBDE")

### POPs_sd_proteomic_figure_forest ----
POPs_sd_proteomic_figure_forest <- 
  main_results_lm |>
  filter(!exposure %in% c("PCB-4")) |>
  filter(analysis == "main" & model == "adjusted") |>
  filter(p.value_raw < 0.05) |>
  mutate(exposure = fct_relevel(exposure, exposure_order)) |>
  ggplot(aes(x = estimate_raw, y = outcome, color = is_q_significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_pointrange(aes(xmin = conf.low_raw, xmax = conf.high_raw), size = 0.4) +
  facet_wrap(~ exposure, ncol = 4, scales = "free_y") +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3",
                                "FDR-corrected p-value ≥ 0.05" = "gray40")) +
  labs(x = x_label_forest, y = "Proteins", color = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "gray80", fill = NA, linewidth = 0.5))

### POPs_sd_proteomic_figure_forest_copol ----
POPs_sd_proteomic_figure_forest_copol <- 
  main_results_lm |>
  filter(!exposure %in% c("PCB-4")) |>
  filter(analysis %in% c("main", "copollutant") & model == "adjusted") |>
  group_by(exposure, outcome) |>
  filter(any(analysis == "copollutant" & p.value_raw < 0.05)) |>
  ungroup() |>
  mutate(exposure = fct_relevel(exposure, exposure_order), 
         analysis = fct_recode(fct_relevel(analysis, "main", "copollutant"), 
                               "Unipollutant" = "main", "Copollutant" = "copollutant")) |>
  ggplot(aes(x = estimate_raw, y = outcome, color = analysis)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_pointrange(aes(xmin = conf.low_raw, xmax = conf.high_raw), size = 0.4, 
                  position = position_dodge(width = 0.5)) +
  facet_wrap(~ exposure, ncol = 4, scales = "free_y") +
  scale_color_manual(values = c("Unipollutant" = "gray40", "Copollutant" = "firebrick3")) +
  labs(x = x_label_forest, y = "Proteins", color = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "gray80", fill = NA, linewidth = 0.5))

### POPs_sd_proteomic_figure (volcano) ----
POPs_sd_proteomic_figure <- 
  main_results_lm |>
  filter(analysis == "main" & model == "adjusted") |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(aes(label = outcome), size = 2.5, max.overlaps = 20, segment.color = 'grey50') +
  facet_wrap(~ exposure, scales = "fixed", ncol = 3) +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank())

### POPs_sd_proteomic_figure_copol (volcano) ----
POPs_sd_proteomic_figure_copol <- 
  main_results_lm |>
  filter(!exposure %in% c("PCB-4")) |>
  filter(analysis %in% c("main", "copollutant") & model == "adjusted") |>
  mutate(analysis = fct_relevel(analysis, "main", "copollutant")) |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(aes(label = outcome), size = 2.5, max.overlaps = 20, segment.color = 'grey50') +
  facet_wrap(exposure ~ analysis, scales = "fixed", ncol = 2, nrow = 7) +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank())

### POPs_sd_proteomic_figure_forest_copol_als (volcano) ----
POPs_sd_proteomic_figure_forest_copol_als <- 
  main_results_lm |>
  filter(model == "adjusted" & analysis %in% c("copollutant", "copollutant_als_cases", "copollutant_als_controls")) |>
  mutate(analysis = fct_recode(analysis,
                               "Main analysis\n(N = 498)" = "copollutant",
                               "Sensitivity analysis\nCases (N = 166)" = "copollutant_als_cases",    
                               "Sensitivity analysis\nControls (N = 332)" = "copollutant_als_controls"), 
         analysis = fct_relevel(analysis, 
                                "Main analysis\n(N = 498)",
                                "Sensitivity analysis\nCases (N = 166)",
                                "Sensitivity analysis\nControls (N = 332)")) |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(aes(label = outcome), size = 2.5, max.overlaps = 20, segment.color = 'grey50') +
  facet_grid(exposure ~ analysis, scales = "fixed", switch = "y") +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.text = element_text(face = "bold"),
        strip.text.y.left = element_text(angle = 0, hjust = 1), 
        strip.placement = "outside")

### POPs_sd_proteomic_figure_sensi_sex (volcano) ----
POPs_sd_proteomic_figure_sensi_sex <- 
  main_results_lm |>
  filter(model == "adjusted" & analysis %in% c("main", "sensi_sex_m", "sensi_sex_f")) |>
  mutate(analysis = fct_recode(analysis,
                               "Main analysis\n(N = 498)" = "main",
                               "Sensitivity analysis\nMales (N = 303)" = "sensi_sex_m", 
                               "Sensitivity analysis\nFemales (N = 195)" = "sensi_sex_f"), 
         analysis = fct_relevel(analysis, 
                                "Main analysis\n(N = 498)",
                                "Sensitivity analysis\nMales (N = 303)",
                                "Sensitivity analysis\nFemales (N = 195)")) |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(aes(label = outcome), size = 2.5, max.overlaps = 20, segment.color = 'grey50') +
  facet_grid(exposure ~ analysis, scales = "fixed", switch = "y") +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.text = element_text(face = "bold"), 
        strip.text.y.left = element_text(angle = 0, hjust = 1),
        strip.placement = "outside")

### POPs_sd_proteomic_figure_sensi_als (volcano) ----
POPs_sd_proteomic_figure_sensi_als <- 
  main_results_lm |>
  filter(model == "adjusted" & analysis %in% c("main", "sensi_als_cases", "sensi_als_controls")) |>
  mutate(analysis = fct_recode(analysis,
                               "Main analysis\n(N = 498)" = "main",
                               "Sensitivity analysis\nCases (N = 166)" = "sensi_als_cases",    
                               "Sensitivity analysis\nControls (N = 332)" = "sensi_als_controls"), 
         analysis = fct_relevel(analysis, 
                                "Main analysis\n(N = 498)",
                                "Sensitivity analysis\nCases (N = 166)",
                                "Sensitivity analysis\nControls (N = 332)")) |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(aes(label = outcome), size = 2.5, max.overlaps = 20, segment.color = 'grey50') +
  facet_grid(exposure ~ analysis, scales = "fixed", switch = "y") +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.text = element_text(face = "bold"),
        strip.text.y.left = element_text(angle = 0, hjust = 1), 
        strip.placement = "outside")


## 1E. FIGURES GAM (p < 0.05, avec EDF et p) ----
gam_pairs <- main_results_gam |>
  filter(analysis == "main" & model == "adjusted") |>
  filter(p.value_raw < 0.05)

gam_curves <- gam_pairs |>
  mutate(curve = map2(exposure_raw, outcome_raw, function(expo, out) {
    formule <- as.formula(paste0(out, " ~ s(", expo, ") + ", cov_adj))
    modele <- mgcv::gam(formule, data = bdd_danish, method = "REML")
    pred <- predict(modele, type = "terms", terms = paste0("s(", expo, ")"), se.fit = TRUE)
    tibble(x = modele$model[[expo]],
           fit = as.numeric(pred$fit[, 1]),
           se = as.numeric(pred$se.fit[, 1]))})) |>
  unnest(curve) |>
  mutate(panel = paste0(outcome, "\nEDF = ", EDF, ", ", 
                        ifelse(p.value_raw < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p.value_raw)))))

POPs_gam_figures <- gam_curves |>
  split(droplevels(gam_curves$exposure)) |>                                     # une figure par exposition
  map(function(d) {
    ggplot(d, aes(x = x, y = fit)) +
      geom_ribbon(aes(ymin = fit - 1.96 * se, ymax = fit + 1.96 * se), alpha = 0.2) +
      geom_line(linewidth = 0.8) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_rug(sides = "b", alpha = 0.3) +
      facet_wrap(~ panel, scales = "free", ncol = 4) +
      labs(x = paste0(unique(as.character(d$exposure)), " (untransformed concentration)"), 
           y = "Partial effect on protein level (NPX)") +
      theme_minimal(base_size = 11) +
      theme(panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "gray80", fill = NA, linewidth = 0.5),
            strip.text = element_text(face = "bold", size = 9))})

# Exemple : POPs_gam_figures[["HCB"]]


## ASSEMBLAGE ET EXPORT ----
results_POPs_proteomic <- list(
  main = list(main_results_gam = main_results_gam,                              # GAM
              main_results_lm = main_results_lm,                                # lm
              POPs_sd_proteomic_table = POPs_sd_proteomic_table, 
              POPs_sd_proteomic_figure = POPs_sd_proteomic_figure,
              POPs_sd_proteomic_figure_forest = POPs_sd_proteomic_figure_forest,
              POPs_gam_figures = POPs_gam_figures), 
  sensi_sex = list(POPs_sd_proteomic_table_sensi_sex = POPs_sd_proteomic_table_sensi_sex,
                   POPs_sd_proteomic_figure_sensi_sex = POPs_sd_proteomic_figure_sensi_sex),
  sensi_als = list(POPs_sd_proteomic_table_sensi_als = POPs_sd_proteomic_table_sensi_als,
                   POPs_sd_proteomic_figure_sensi_als = POPs_sd_proteomic_figure_sensi_als), 
  sensi_outliers = list(POPs_sd_proteomic_table_sensi_outliers = POPs_sd_proteomic_table_sensi_outliers),
  copol = list(POPs_sd_proteomic_table_copol = POPs_sd_proteomic_table_copol, 
               POPs_sd_proteomic_figure_copol = POPs_sd_proteomic_figure_copol,
               POPs_sd_proteomic_figure_forest_copol = POPs_sd_proteomic_figure_forest_copol, 
               POPs_sd_proteomic_figure_forest_copol_als = POPs_sd_proteomic_figure_forest_copol_als))

saveRDS(results_POPs_proteomic, file = "~/Documents/POP_ALS_2025_02_03/2_output/2.8_results_POPs_proteomic.rds")


# PARTIE 2 : MEDIATION HCB -> PROTEINES -> ALS ----
# Notation : A = exposition (HCB) ; M = médiateur (protéine) ; Y = outcome (ALS, cas/témoin)
#   A -> M   : effet de l'HCB sur la protéine (lm chez les témoins)
#   M -> Y  : effet de la protéine sur l'ALS, ajusté sur l'HCB (glm logistique, échantillon complet)

## Paramètres ----
mediation_scales <- c(main = "_sd",                                             # HCB log-transformé standardisé (cohérent avec la partie 1) : dépistage, choix des médiateurs, bootstrap
                      sensi_raw = "_z")                                         # sensibilité : HCB brut standardisé (échelle de l'association A -> Y publiée)
n_boot <- 1000                                                                  # nombre de tirages bootstrap
p_max_boot <- 0.10                                                              # seuil p_max pour choisir les protéines bootstrappées (à fixer AVANT de regarder)
set.seed(1996)

stopifnot(all(paste0(setdiff(POPs_group, "PCB_4"), "_z") %in% names(bdd_danish)),
          all(paste0(setdiff(POPs_group, "PCB_4"), "_sd") %in% names(bdd_danish)))

## Fonction : A -> M (lm chez les témoins) et M -> Y | A (glm logistique, échantillon complet) ----
fit_mediation <- function(data, prot, suffix) {
  hcb_term <- paste0("OCP_HCB", suffix)
  pops <- paste0(setdiff(POPs_group, "PCB_4"), suffix, collapse = " + ")        # copolluants, même échelle que HCB
  
  f_am  <- as.formula(paste0(prot, " ~ ", pops, " + ", cov_adj_noals))
  f_my <- as.formula(paste0("als ~ ", prot, " + ", pops, " + ", cov_adj_noals))
  
  m_am  <- lm(f_am, data = data[data$als == 0, ])                               # témoins uniquement
  m_my <- glm(f_my, family = binomial, data = data)                           # échantillon complet
  
  s_am  <- coef(summary(m_am))
  s_my <- coef(summary(m_my))
  
  tibble(beta_AM  = s_am[hcb_term, "Estimate"],                                 # NPX par SD de HCB
         se_AM    = s_am[hcb_term, "Std. Error"],
         p_AM     = s_am[hcb_term, "Pr(>|t|)"],
         beta_MY  = s_my[prot, "Estimate"],                                    # log-OR par NPX
         se_MY    = s_my[prot, "Std. Error"],
         p_MY     = s_my[prot, "Pr(>|z|)"],
         direct   = s_my[hcb_term, "Estimate"],                                 # effet direct (log-OR par SD de HCB)
         indirect = s_am[hcb_term, "Estimate"] * s_my[prot, "Estimate"])       # effet indirect (log-OR par SD de HCB)
}
fit_mediation_safe <- possibly(fit_mediation, otherwise = NULL)                 # un tirage qui échoue est ignoré

## Dépistage sur les 276 protéines, pour les 2 échelles ----
mediation_grid <- expand_grid(scale = names(mediation_scales),
                              outcome = proteomic)                              

mediation_results <- mediation_grid |>
  mutate(res = map2(scale, outcome, function(sc, out) {
    fit_mediation(bdd_danish, out, mediation_scales[[sc]])})) |>
  unnest(res)

mediation_AM  <- mediation_results |> select(scale, outcome, beta_AM, se_AM, p_AM)
mediation_MY <- mediation_results |> select(scale, outcome, beta_MY, se_MY, p_MY, direct)

## Croisement A -> M et M -> Y : p_max (signification conjointe) + FDR, par échelle ----
mediation_selection <- mediation_AM |>
  left_join(mediation_MY, by = c("scale", "outcome")) |>
  mutate(p_max = pmax(p_AM, p_MY)) |>
  group_by(scale) |>
  mutate(q_max = p.adjust(p_max, method = "fdr")) |>                            # FDR sur les 276 protéines, séparément par échelle
  ungroup() |>
  mutate(indirect = beta_AM * beta_MY,                                          # log-OR par SD de HCB
         OR_indirect = exp(indirect),
         sign_concordant = sign(beta_AM) == sign(beta_MY),
         outcome_group = case_when(str_detect(outcome, 'proteomic_immun_res') ~ "Immune response",
                                   str_detect(outcome, 'proteomic_metabolism') ~ "Metabolism",
                                   str_detect(outcome, 'proteomic_neuro_explo') ~ "Neuro-exploratory"),
         outcome_label = str_replace(outcome, "proteomic_metabolism_|proteomic_neuro_explo_|proteomic_immun_res_", ""),
         is_selected_fdr = q_max < 0.05,
         is_selected_boot = p_max < p_max_boot) |>
  arrange(scale, p_max)

# Visualisation rapide ----
mediation_selection |> filter(scale == "main") |> select(outcome_label, beta_AM, p_AM, beta_MY, p_MY, p_max, q_max) |> head(20) |> View()
mediation_selection |> filter(scale == "main", is_selected_boot) |> View()

## Protéines retenues pour le bootstrap (choisies sur l'analyse principale, HCB log-SD) ----
proteins_boot <- mediation_selection |>
  filter(scale == "main", is_selected_boot) |>
  pull(outcome)
length(proteins_boot)                                                           # vérifie qu'il y a des protéines (ou augmenter p_max_boot ou arrêter ici) 

## Tirages bootstrap par set : on rééchantillonne les sets (cas + 2 témoins) avec remise ----
idx_by_set <- split(seq_len(nrow(bdd_danish)), bdd_danish$match)
boot_idx <- map(seq_len(n_boot), function(b) {
  sets_tires <- sample(names(idx_by_set), size = length(idx_by_set), replace = TRUE)
  unlist(idx_by_set[sets_tires], use.names = FALSE)})                           # les mêmes tirages servent à toutes les protéines et aux 2 échelles

## Bootstrap : ré-estimation de A -> M et M -> Y à chaque tirage ----
mediation_boot_raw <- expand_grid(scale = names(mediation_scales),
                                  outcome = proteins_boot) |>
  mutate(boot = map2(scale, outcome, function(sc, out) {
    map(boot_idx, function(idx) {
      fit_mediation_safe(bdd_danish[idx, ], out, mediation_scales[[sc]])}) |>
      bind_rows(.id = "b")}))

## Verification ----
mediation_boot_raw |>                                                           # pas d’instabilité. Les avertissements viennent de quelques tirages à probabilités proches de 0 ou 1, sans conséquence sur les estimations.
  mutate(diag = map(boot, function(d) {
    tibble(n_valid = nrow(d),
           max_abs_beta_MY = max(abs(d$beta_MY)),
           max_se_MY = max(d$se_MY),
           q99_abs_beta_MY = quantile(abs(d$beta_MY), 0.99))})) |>
  select(scale, outcome, diag) |>
  unnest(diag) |>
  arrange(desc(max_se_MY))

## Résumé : estimation ponctuelle + IC percentile 95 % ----
mediation_boot_summary <- mediation_boot_raw |>
  mutate(boot_summary = map(boot, function(d) {
    tibble(n_boot_valid = nrow(d),
           indirect_low  = quantile(d$indirect, 0.025, na.rm = TRUE),
           indirect_high = quantile(d$indirect, 0.975, na.rm = TRUE),
           direct_low    = quantile(d$direct, 0.025, na.rm = TRUE),
           direct_high   = quantile(d$direct, 0.975, na.rm = TRUE))})) |>
  select(-boot) |>
  unnest(boot_summary) |>
  left_join(mediation_selection |>
              select(scale, outcome, outcome_group, outcome_label,
                     beta_AM, p_AM, beta_MY, p_MY, direct, indirect, p_max, q_max),
            by = c("scale", "outcome")) |>
  mutate(OR_indirect = exp(indirect),
         OR_indirect_low = exp(indirect_low),
         OR_indirect_high = exp(indirect_high),
         ci_indirect_excludes_null = indirect_low > 0 | indirect_high < 0,
         ci_direct_excludes_null = direct_low > 0 | direct_high < 0) |>
  select(scale, outcome_group, outcome_label,
         beta_AM, p_AM, beta_MY, p_MY, p_max, q_max,
         indirect, indirect_low, indirect_high, OR_indirect, OR_indirect_low, OR_indirect_high, ci_indirect_excludes_null,
         direct, direct_low, direct_high, ci_direct_excludes_null,
         n_boot_valid) |>
  arrange(scale, p_max)

# Comparaison main (log-SD) vs sensibilité (brut) pour les protéines bootstrappées ----
mediation_boot_summary |> select(scale, outcome_label, indirect, indirect_low, indirect_high, ci_indirect_excludes_null) |> View()


## Effet total HCB -> ALS : même ajustement que M -> Y (copolluants + covariables), sans la protéine ----
# Contrôle de cohérence : effet total ≈ effet direct + effet indirect (log-OR par SD de HCB)
mediation_total <- map2(names(mediation_scales), mediation_scales, function(sc, suffix) {
  pops <- paste0(setdiff(POPs_group, "PCB_4"), suffix, collapse = " + ")
  glm(as.formula(paste0("als ~ ", pops, " + ", cov_adj_noals)), family = binomial, data = bdd_danish) |>
    tidy(conf.int = TRUE) |>
    filter(term == paste0("OCP_HCB", suffix)) |>
    mutate(scale = sc)}) |>
  bind_rows() |>
  select(scale, estimate, conf.low, conf.high, p.value)


## Export ----
results_mediation <- list(mediation_selection = mediation_selection,
                          mediation_boot_summary = mediation_boot_summary, 
                          mediation_total = mediation_total)
saveRDS(results_mediation, file = "~/Documents/POP_ALS_2025_02_03/2_output/2.9_results_mediation.rds")

# PARTIE 3 : TABLEAUX ET FIGURES POUR L'ARTICLE ----
stopifnot(lm_suffix == "_sd")                            

## Tableaux (lm ajustés, filtrés sur FDR < 0.05 dans au moins une colonne affichée) ----
### Table 1 : unipolluant, tous les sujets + par statut ALS ----
table_1 <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("main", "sensi_als_cases", "sensi_als_controls") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_als_cases", "sensi_als_controls"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nCases (N = 166)", "Sensitivity analysis\nControls (N = 332)"), 
  fdr_only = TRUE)

### Table 2 : copolluants, tous les sujets + par statut ALS ----
table_2 <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("copollutant", "copollutant_als_cases", "copollutant_als_controls") & model == "adjusted"),
  key = "analysis", tags = c("copollutant", "copollutant_als_cases", "copollutant_als_controls"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nCases (N = 166)", "Sensitivity analysis\nControls (N = 332)"), 
  fdr_only = TRUE, 
  note = "4Copollutant models include all POP groups simultaneously (PCB-4 excluded).")

### Supplementary Table 1 : tous les sujets + par sexe ----
supplementary_table_1 <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("main", "sensi_sex_m", "sensi_sex_f") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_sex_m", "sensi_sex_f"), 
  labels = c("Main analysis (N = 498)", "Sensitivity analysis\nMales (N = 303)", "Sensitivity analysis\nFemales (N = 195)"), 
  fdr_only = TRUE)

### Supplementary Table 2 : tous les sujets + sans outliers ----
supplementary_table_2 <- make_lm_table(
  data = main_results_lm |> filter(analysis %in% c("main", "sensi_outliers") & model == "adjusted"),
  key = "analysis", tags = c("main", "sensi_outliers"), 
  labels = c("Main analysis\n(N = 498)", "Sensitivity analysis\nwithout outlier sets"), 
  fdr_only = TRUE)

## Figures (volcano plots, lm ajustés) ----
### Figure 1 : POPs_sd_proteomic_figure_sensi_als ----
figure_1 <- POPs_sd_proteomic_figure_sensi_als

### Figure 2 : copolluants, tous les sujets + par statut ALS  ----
figure_2 <- POPs_sd_proteomic_figure_forest_copol_als 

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
