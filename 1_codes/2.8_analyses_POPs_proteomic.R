# Aline Davias
# July 08, 2026
# Analysis of proteomic levels depending on POPs exposure

# Data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")

# Préparation des données ----
bdd_danish <- bdd_danish |>
  mutate(across(all_of(c(POPs_group, POPs_included)),                           # creation of standardized log-exposures
                ~as.numeric(scale(log(.x))),
                .names = "{.col}_sd"))  

# Préparation des combinaisons de variables ----
analysis_grid_uni <- expand_grid(
  exposure = POPs_group_sd,
  outcome = proteomic)

analysis_grid_copol <- tibble(outcome = proteomic)

# Automatisation  ----
main_results_uni <- analysis_grid_uni |>
  mutate(
    # base model main             
    base_model = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + as.factor(als) + birth_year + sex"))
      lm(formule, data = bdd_danish) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "main", 
               model = "base")}),
    
    # adjusted model main
    adjusted_model = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, "  + as.factor(als) + birth_year + sex + smoking_2cat_i + bmi"))
      lm(formule, data = bdd_danish) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "main", 
               model = "adjusted")}), 
    
    # base model sensi sex female 
    base_model_sensi_sex_f = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + as.factor(als) + birth_year"))
      lm(formule, data = bdd_danish |> filter(sex == "Female")) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_sex_f", 
               model = "base")}),
    
    # adjusted model sensi sex female 
    adjusted_model_sensi_sex_f = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, "  + as.factor(als) + birth_year + smoking_2cat_i + bmi"))
      lm(formule, data = bdd_danish |> filter(sex == "Female")) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_sex_f", 
               model = "adjusted")}), 
    
    # base model sensi sex male 
    base_model_sensi_sex_m = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + as.factor(als) + birth_year"))
      lm(formule, data = bdd_danish |> filter(sex == "Male")) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_sex_m", 
               model = "base")}),
    
    # adjusted model sensi sex male 
    adjusted_model_sensi_sex_m = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, "  + as.factor(als) + birth_year + smoking_2cat_i + bmi"))
      lm(formule, data = bdd_danish |> filter(sex == "Male")) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_sex_m", 
               model = "adjusted")}), 
    
    # base model sensi als cases 
    base_model_sensi_als_cases = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + birth_year + sex"))
      lm(formule, data = bdd_danish |> filter(als == 1)) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_als_cases", 
               model = "base")}),
    
    # adjusted model sensi als cases 
    adjusted_model_sensi_als_cases = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + birth_year + sex + smoking_2cat_i + bmi"))
      lm(formule, data = bdd_danish |> filter(als == 1)) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_als_cases", 
               model = "adjusted")}), 
    
    
    # base model sensi als controls  
    base_model_sensi_als_controls = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + birth_year + sex"))
      lm(formule, data = bdd_danish |> filter(als == 0)) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_als_controls", 
               model = "base")}),
    
    # adjusted model sensi als controls 
    adjusted_model_sensi_als_controls = map2(exposure, outcome, function(exp, out) {
      formule <- as.formula(paste0(out, " ~ ", exp, " + birth_year + sex + smoking_2cat_i + bmi"))
      lm(formule, data = bdd_danish |> filter(als == 0)) |> 
        tidy(conf.int = TRUE) |> 
        filter(term == exp) |> 
        mutate(analysis = "sensi_als_controls", 
               model = "adjusted")

    })) |> 
  pivot_longer(
    cols = c(base_model, adjusted_model, 
             base_model_sensi_sex_f, adjusted_model_sensi_sex_f, 
             base_model_sensi_sex_m, adjusted_model_sensi_sex_m, 
             base_model_sensi_als_cases, adjusted_model_sensi_als_cases, 
             base_model_sensi_als_controls, adjusted_model_sensi_als_controls), 
    names_to = NULL, 
    values_to = "model_summary") |>
  unnest(model_summary) |>
  select(-term)



copollutant_formula <- paste(setdiff(POPs_group_sd, "PCB_4_sd"), collapse = " + ")

main_results_copol <- analysis_grid_copol |>
  mutate(
    # base model copollutant
    base_model = map(outcome, function(out) {
      formule <- as.formula(paste0(out, " ~ ", copollutant_formula, " + as.factor(als) + birth_year + sex"))
      lm(formule, data = bdd_danish) |> 
        tidy(conf.int = TRUE) |> 
        filter(term %in% setdiff(POPs_group_sd, "PCB_4_sd")) |> 
        rename(exposure = term) |> 
        mutate(analysis = "copollutant", model = "base")
    }),
    
    # adjusted model copollutant
    adjusted_model = map(outcome, function(out) {
      formule <- as.formula(paste0(out, " ~ ", copollutant_formula, " + as.factor(als) + birth_year + sex + smoking_2cat_i + bmi"))
      lm(formule, data = bdd_danish) |> 
        tidy(conf.int = TRUE) |> 
        filter(term %in% setdiff(POPs_group_sd, "PCB_4_sd")) |> 
        rename(exposure = term) |> 
        mutate(analysis = "copollutant", model = "adjusted")
    })) |> 
  pivot_longer(
    cols = c(base_model, adjusted_model), 
    names_to = NULL, 
    values_to = "model_summary") |>
  unnest(model_summary)


# Correction for mutiple testing (FDR) ----
main_results <- bind_rows(main_results_uni, main_results_copol) |>
  group_by(model, analysis) |>
  mutate(q.value_raw = p.adjust(p.value, method = "fdr")) |>
  ungroup() |>
  mutate(
    estimate_raw = estimate, 
    estimate = sprintf("%.2f", estimate),
    conf.low = sprintf("%.2f", conf.low),
    conf.high = sprintf("%.2f", conf.high),
    p.value_raw = p.value, 
    "p-value" = ifelse(p.value < 0.01, "<0.01", number(p.value, accuracy = 0.01, decimal.mark = ".")), 
    "FDR-corrected p-value" = ifelse(q.value_raw < 0.01, "<0.01", number(q.value_raw, accuracy = 0.01, decimal.mark = ".")), 
    "95% CI" = paste(conf.low, ", ", conf.high, sep = ''), 
    is_q_significant = if_else(q.value_raw < 0.05, "FDR-corrected p-value < 0.05", "FDR-corrected p-value ≥ 0.05"),
    is_p_significant = if_else(p.value_raw < 0.05, "p-value < 0.05", "p-value ≥ 0.05"),
    outcome_group = case_when(str_detect(outcome, 'proteomic_immun_res') ~ "Immune response", 
                              str_detect(outcome, 'proteomic_metabolism') ~ "Metabolism", 
                              str_detect(outcome, 'proteomic_neuro_explo') ~ "Neuro-exploratory"), 
    outcome = str_replace(outcome, "proteomic_metabolism_|proteomic_neuro_explo_|proteomic_immun_res_", ""), 
    exposure_group = fct_recode(exposure, 
                                "OCP" = "OCP_HCB_sd",
                                "OCP" = "OCP_β_HCH_sd",
                                "PCB" = "PCB_4_sd",
                                "PCB" = "PCB_DL_sd",
                                "PCB" = "PCB_NDL_sd",
                                "OCP" = "Σchlordane_sd",
                                "OCP" = "ΣDDT_sd",
                                "PBDE" = "ΣPBDE_sd"), 
    exposure = str_replace(exposure, "_sd", ""), 
    exposure = fct_recode(exposure, 
                          "HCB" = "OCP_HCB",
                          "β-HCH" = "OCP_β_HCH",
                          "PCB-4" = "PCB_4",
                          "PCB-DL" = "PCB_DL",
                          "PCB-NDL" = "PCB_NDL")) |>
  select(
    analysis, 
    model,
    exposure_group, exposure,
    outcome_group, outcome,
    Beta = estimate, estimate_raw,      
    conf.low, conf.high, "95% CI", 
    "p-value", p.value_raw, 
    "FDR-corrected p-value", q.value_raw, 
    is_p_significant, is_q_significant)


rm(analysis_grid_uni, analysis_grid_copol, copollutant_formula, main_results_uni, main_results_copol)

# Visualisation ----
# main_results |> 
#   filter(q.value_raw <0.05) |> 
#   filter(model == "adjusted") |> 
#   View()
# main_results |> 
#   filter(outcome == "NEFL") |> 
#   filter(model == "adjusted") |> 
#   filter(p.value_raw <0.05) |> 
#   View()

## POPs_sd_proteomic_table ----
POPs_sd_proteomic_table <-                                                       # select both base and adjusted results
  main_results |>
  filter(analysis == "main" & 
           model %in% c("base", "adjusted")) |>            
  group_by(exposure, outcome) |>                                                      # select explanatory vars significant                
  filter(any(q.value_raw < 0.05, na.rm = TRUE)) |>                     
  ungroup() |>
  select(model, exposure, outcome_group, outcome, Beta, "95% CI", "p-value", "FDR-corrected p-value") |>
  pivot_wider(names_from = "model", values_from = c("Beta", "95% CI", "p-value", "FDR-corrected p-value")) |>
  select(exposure, outcome_group, outcome, contains("base"), contains("adjusted")) |>
  rename("Beta" = "Beta_base", "95% CI" = "95% CI_base", "p-value" = "p-value_base", "FDR-corrected p-value" = "FDR-corrected p-value_base", 
         "Beta " = "Beta_adjusted", "95% CI " = "95% CI_adjusted", "p-value " = "p-value_adjusted", "FDR-corrected p-value " = "FDR-corrected p-value_adjusted") |>
  flextable() |>
  add_footer_lines(
    "1All models are adjusted for birth year and sex. Adjusted models further account for smoking and body mass index. 
    2Estimated increase of plasma protein level (NPX) associated with a one standard deviation increase in pre-disease log-transformed POP.
    3CI: Confidence interval.") |>
  add_header(
    "exposure" = "Pre-disease exposures", 
    "outcome_group" = "Protein groups", 
    "outcome" = "Proteins", 
    "Beta" = "Base model", "95% CI" = "Base model", "p-value" = "Base model", "FDR-corrected p-value" = "Base model", 
    "Beta " = "Adjusted model", "95% CI " = "Adjusted model", "p-value " = "Adjusted model", "FDR-corrected p-value " = "Adjusted model") |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  align(align = "center", part = "all") |>
  merge_v(j = 1:3) |>
  bold(j = 1:3, part = "body") |>
  align(j = 1:3, align = "left", part = "all") |> 
  merge_at(j = "outcome", part = "header") |>
  merge_at(j = "exposure", part = "header") |>
  merge_at(j = "outcome_group", part = "header") |>
  flextable::font(fontname = "Calibri", part = "all") |> 
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")

## POPs_sd_proteomic_table_copol ----
POPs_sd_proteomic_table_copol <-                                                       # select both base and adjusted results
  main_results |>
  filter(analysis == "copollutant" & 
           model %in% c("base", "adjusted")) |>            
  group_by(exposure, outcome) |>                                                      # select explanatory vars significant                
  filter(any(q.value_raw < 0.05, na.rm = TRUE)) |>                     
  ungroup() |>
  select(model, exposure, outcome_group, outcome, Beta, "95% CI", "p-value", "FDR-corrected p-value") |>
  pivot_wider(names_from = "model", values_from = c("Beta", "95% CI", "p-value", "FDR-corrected p-value")) |>
  select(exposure, outcome_group, outcome, contains("base"), contains("adjusted")) |>
  rename("Beta" = "Beta_base", "95% CI" = "95% CI_base", "p-value" = "p-value_base", "FDR-corrected p-value" = "FDR-corrected p-value_base", 
         "Beta " = "Beta_adjusted", "95% CI " = "95% CI_adjusted", "p-value " = "p-value_adjusted", "FDR-corrected p-value " = "FDR-corrected p-value_adjusted") |>
  flextable() |>
  add_footer_lines(
    "1All models are adjusted for birth year and sex. Adjusted models further account for smoking and body mass index. 
    2Estimated increase of plasma protein level (NPX) associated with a one standard deviation increase in pre-disease log-transformed POP.
    3CI: Confidence interval.") |>
  add_header(
    "exposure" = "Pre-disease exposures", 
    "outcome_group" = "Protein groups", 
    "outcome" = "Proteins", 
    "Beta" = "Base model", "95% CI" = "Base model", "p-value" = "Base model", "FDR-corrected p-value" = "Base model", 
    "Beta " = "Adjusted model", "95% CI " = "Adjusted model", "p-value " = "Adjusted model", "FDR-corrected p-value " = "Adjusted model") |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  align(align = "center", part = "all") |>
  merge_v(j = 1:3) |>
  bold(j = 1:3, part = "body") |>
  align(j = 1:3, align = "left", part = "all") |> 
  merge_at(j = "outcome", part = "header") |>
  merge_at(j = "exposure", part = "header") |>
  merge_at(j = "outcome_group", part = "header") |>
  flextable::font(fontname = "Calibri", part = "all") |> 
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")

## POPs_sd_NfL_table ----
POPs_sd_NfL_table <-                                                       # select both base and adjusted results
  main_results |>
  filter(analysis == "main" & 
           outcome == "NEFL" &   # ou autre prot 
           model %in% c("base", "adjusted")) |>    
  mutate(outcome = fct_recode(outcome, "Neurofilament light polypeptide" = "NEFL")) |>        
  select(model, exposure, outcome, Beta, "95% CI", "p-value", "FDR-corrected p-value") |>
  pivot_wider(names_from = "model", values_from = c("Beta", "95% CI", "p-value", "FDR-corrected p-value")) |>
  select(exposure, outcome, contains("base"), contains("adjusted")) |>
  rename("Beta" = "Beta_base", "95% CI" = "95% CI_base", "p-value" = "p-value_base", "FDR-corrected p-value" = "FDR-corrected p-value_base", 
         "Beta " = "Beta_adjusted", "95% CI " = "95% CI_adjusted", "p-value " = "p-value_adjusted", "FDR-corrected p-value " = "FDR-corrected p-value_adjusted") |>
  flextable() |>
  add_footer_lines(
    "1All models are adjusted for birth year and sex. Adjusted models further account for smoking and body mass index. 
    2Estimated increase of plasma protein level (NPX) associated with a one standard deviation increase in pre-disease log-transformed POP.
    3CI: Confidence interval.") |>
  add_header(
    "exposure" = "Pre-disease exposures", 
    "outcome" = "Protein", 
    "Beta" = "Base model", "95% CI" = "Base model", "p-value" = "Base model", "FDR-corrected p-value" = "Base model", 
    "Beta " = "Adjusted model", "95% CI " = "Adjusted model", "p-value " = "Adjusted model", "FDR-corrected p-value " = "Adjusted model") |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  align(align = "center", part = "all") |>
  merge_v(j = "outcome") |>
  bold(j = "outcome", part = "body") |>
  align(j = "outcome", align = "left", part = "all") |> 
  merge_at(j = "outcome", part = "header") |>
  merge_v(j = "exposure") |>
  bold(j = "exposure", part = "body") |>
  align(j = "exposure", align = "left", part = "all") |> 
  merge_at(j = "exposure", part = "header") |>
  flextable::font(fontname = "Calibri", part = "all") |> 
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")



## POPs_sd_proteomic_figure ----
POPs_sd_proteomic_figure <- 
  main_results |>
  filter(analysis == "main" & model == "adjusted") |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(
    aes(label = outcome),
    size = 2.5,
    max.overlaps = 20,
    segment.color = 'grey50') +
  facet_wrap(~ exposure, scales = "fixed", ncol = 3) +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom", 
    legend.title = element_blank())

## POPs_sd_proteomic_figure_copol ----
POPs_sd_proteomic_figure_copol <- 
  main_results |>
  filter(!exposure %in% c("PCB-4")) |>
  filter(analysis %in% c("main", "copollutant") & model == "adjusted") |>
  mutate(analysis = fct_relevel(analysis, "main", "copollutant")) |>
  ggplot(aes(x = estimate_raw, y = -log10(p.value_raw))) +
  geom_point(aes(color = is_q_significant), alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray60", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray40", alpha = 0.3) +
  geom_text_repel(
    aes(label = outcome),
    size = 2.5,
    max.overlaps = 20,
    segment.color = 'grey50') +
  facet_wrap(exposure~analysis, scales = "fixed", ncol = 2, nrow = 7) +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom", 
    legend.title = element_blank())

## POPs_sd_proteomic_figure_forest ----
POPs_sd_proteomic_figure_forest <- 
  main_results |>
  filter(!exposure %in% c("PCB-4")) |>
  filter(analysis == "main" & model == "adjusted") |>
  filter(outcome %in% outcome[is_q_significant == "FDR-corrected p-value < 0.05"]) |>
  mutate(exposure = fct_relevel(exposure, "PCB-DL", "PCB-NDL", "Σchlordane", "HCB", "ΣDDT", "β-HCH", "ΣPBDE")) |>
  mutate(across(c(estimate_raw, conf.low, conf.high), as.numeric)) |>
  ggplot(aes(x = estimate_raw, y = outcome, color = is_q_significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), size = 0.4) +
  facet_wrap(~ exposure, ncol = 4) +
  scale_color_manual(values = c(
    "FDR-corrected p-value < 0.05" = "firebrick3",
    "FDR-corrected p-value ≥ 0.05" = "gray40")) +
  labs(x = "Beta (95% CI)", y = "Proteins", color = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 0.5))

## POPs_sd_proteomic_figure_forest_copol ----
POPs_sd_proteomic_figure_forest_copol <- 
  main_results |>
  filter(!exposure %in% c("PCB-4")) |>
  filter(analysis %in% c("main", "copollutant") & model == "adjusted") |>
  filter(outcome %in% outcome[is_q_significant == "FDR-corrected p-value < 0.05"]) |>
  mutate(exposure = fct_relevel(exposure, "PCB-DL", "PCB-NDL", "Σchlordane", "HCB", "ΣDDT", "β-HCH", "ΣPBDE"), 
         analysis = fct_relevel(analysis, "main", "copollutant")) |>
  mutate(across(c(estimate_raw, conf.low, conf.high), as.numeric)) |>
  ggplot(aes(x = estimate_raw, y = outcome, color = is_q_significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), size = 0.4) +
  facet_wrap(exposure ~ analysis, ncol = 2, nrow = 7) +
  scale_color_manual(values = c(
    "FDR-corrected p-value < 0.05" = "firebrick3",
    "FDR-corrected p-value ≥ 0.05" = "gray40")) +
  labs(x = "Beta (95% CI)", y = "Proteins", color = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 0.5))

## POPs_sd_proteomic_table_sensi_sex ----
POPs_sd_proteomic_table_sensi_sex <-                                                       # select adjusted results
  main_results |>
  filter(analysis %in% c("main", "sensi_sex_f", "sensi_sex_m") & 
           model == "adjusted") |>            
  group_by(exposure, outcome) |>                                                      # select explanatory vars significant                
  filter(any(q.value_raw < 0.05, na.rm = TRUE)) |>                     
  ungroup() |>
  select(analysis, exposure, outcome_group, outcome, Beta, "95% CI", "p-value", "FDR-corrected p-value") |>
  pivot_wider(names_from = "analysis", values_from = c("Beta", "95% CI", "p-value", "FDR-corrected p-value")) |>
  select(exposure, outcome_group, outcome, contains("main"), contains("sensi_sex_m"), contains("sensi_sex_f")) |>
  rename("Beta" = "Beta_main", "95% CI" = "95% CI_main", "p-value" = "p-value_main", "FDR-corrected p-value" = "FDR-corrected p-value_main", 
         " Beta " = "Beta_sensi_sex_m", " 95% CI " = "95% CI_sensi_sex_m", " p-value " = "p-value_sensi_sex_m", " FDR-corrected p-value " = "FDR-corrected p-value_sensi_sex_m", 
         "Beta " = "Beta_sensi_sex_f", "95% CI " = "95% CI_sensi_sex_f", "p-value " = "p-value_sensi_sex_f", "FDR-corrected p-value " = "FDR-corrected p-value_sensi_sex_f") |>
  flextable() |>
  add_footer_lines(
    "1All models are adjusted for birth year and sex. Adjusted models further account for smoking and body mass index. 
    2Estimated increase of plasma protein level (NPX) associated with a one standard deviation increase in pre-disease log-transformed POP.
    3CI: Confidence interval.") |>
  add_header(
    "exposure" = "Pre-disease exposures", 
    "outcome_group" = "Protein groups", 
    "outcome" = "Proteins", 
    "Beta" = "Main analysis (N = 498)", "95% CI" = "Main analysis (N = 498)", "p-value" = "Main analysis (N = 498)", "FDR-corrected p-value" = "Main analysis (N = 498)",
    " Beta " = "Sensitivity analysis\nMales (N = 303)", " 95% CI " = "Sensitivity analysis\nMales (N = 303)", " p-value " = "Sensitivity analysis\nMales (N = 303)", " FDR-corrected p-value " = "Sensitivity analysis\nMales (N = 303)", 
    "Beta " = "Sensitivity analysis\nFemales (N = 195)", "95% CI " = "Sensitivity analysis\nFemales (N = 195)", "p-value " = "Sensitivity analysis\nFemales (N = 195)", "FDR-corrected p-value " = "Sensitivity analysis\nFemales (N = 195)") |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  align(align = "center", part = "all") |>
  merge_v(j = 1:3) |>
  bold(j = 1:3, part = "body") |>
  align(j = 1:3, align = "left", part = "all") |> 
  merge_at(j = "outcome", part = "header") |>
  merge_at(j = "exposure", part = "header") |>
  merge_at(j = "outcome_group", part = "header") |>
  bold(i = ~ as.numeric(gsub("<", "", `FDR-corrected p-value`)) < 0.05, j = "FDR-corrected p-value", part = "body") |>
  bold(i = ~ as.numeric(gsub("<", "", `FDR-corrected p-value `)) < 0.05, j = "FDR-corrected p-value ", part = "body") |>
  bold(i = ~ as.numeric(gsub("<", "", ` FDR-corrected p-value `)) < 0.05, j = " FDR-corrected p-value ", part = "body") |>
  flextable::font(fontname = "Calibri", part = "all") |> 
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")

## POPs_sd_proteomic_figure_sensi_sex ----
POPs_sd_proteomic_figure_sensi_sex <- 
  main_results |>
  filter(model == "adjusted" & 
           analysis %in% c("main",  "sensi_sex_m", "sensi_sex_f")) |>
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
  geom_text_repel(
    aes(label = outcome),
    size = 2.5,
    max.overlaps = 20,
    segment.color = 'grey50') +
  facet_grid(exposure ~ analysis, scales = "fixed", switch = "y") +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom", 
    legend.title = element_blank(),
    strip.text = element_text(face = "bold"), 
    strip.text.y.left = element_text(angle = 0, hjust = 1), # angle = 0 rend le texte horizontal
    strip.placement = "outside")

## POPs_sd_proteomic_table_sensi_als ----
POPs_sd_proteomic_table_sensi_als <-                                                       # select adjusted results
  main_results |>
  filter(analysis %in% c("main", "sensi_als_cases", "sensi_als_controls") & 
           model == "adjusted") |>            
  group_by(exposure, outcome) |>                                                      # select explanatory vars significant                
  filter(any(q.value_raw < 0.05, na.rm = TRUE)) |>                     
  ungroup() |>
  select(analysis, exposure, outcome_group, outcome, Beta, "95% CI", "p-value", "FDR-corrected p-value") |>
  pivot_wider(names_from = "analysis", values_from = c("Beta", "95% CI", "p-value", "FDR-corrected p-value")) |>
  select(exposure, outcome_group, outcome, contains("main"), contains("sensi_als_cases"), contains("sensi_als_controls")) |>
  rename("Beta" = "Beta_main", "95% CI" = "95% CI_main", "p-value" = "p-value_main", "FDR-corrected p-value" = "FDR-corrected p-value_main", 
         "Beta " = "Beta_sensi_als_cases", "95% CI " = "95% CI_sensi_als_cases", "p-value " = "p-value_sensi_als_cases", "FDR-corrected p-value " = "FDR-corrected p-value_sensi_als_cases", 
         " Beta " = "Beta_sensi_als_controls", " 95% CI " = "95% CI_sensi_als_controls", " p-value " = "p-value_sensi_als_controls", " FDR-corrected p-value " = "FDR-corrected p-value_sensi_als_controls") |>
  flextable() |>
  add_footer_lines(
    "1All models are adjusted for birth year and sex. Adjusted models further account for smoking and body mass index. 
    2Estimated increase of plasma protein level (NPX) associated with a one standard deviation increase in pre-disease log-transformed POP.
    3CI: Confidence interval.") |>
  add_header(
    "exposure" = "Pre-disease exposures", 
    "outcome_group" = "Protein groups", 
    "outcome" = "Proteins", 
    "Beta" = "Main analysis\n(N = 498)", "95% CI" = "Main analysis\n(N = 498)", "p-value" = "Main analysis\n(N = 498)", "FDR-corrected p-value" = "Main analysis\n(N = 498)", 
    "Beta " = "Sensitivity analysis\nCases (N = 166)", "95% CI " = "Sensitivity analysis\nCases (N = 166)", "p-value " = "Sensitivity analysis\nCases (N = 166)", "FDR-corrected p-value " = "Sensitivity analysis\nCases (N = 166)",
    " Beta " = "Sensitivity analysis\nControls (N = 332)", " 95% CI " = "Sensitivity analysis\nControls (N = 332)", " p-value " = "Sensitivity analysis\nControls (N = 332)", " FDR-corrected p-value " = "Sensitivity analysis\nControls (N = 332)") |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  align(align = "center", part = "all") |>
  merge_v(j = 1:3) |>
  bold(j = 1:3, part = "body") |>
  align(j = 1:3, align = "left", part = "all") |> 
  merge_at(j = "outcome", part = "header") |>
  merge_at(j = "exposure", part = "header") |>
  merge_at(j = "outcome_group", part = "header") |>
  bold(i = ~ as.numeric(gsub("<", "", `FDR-corrected p-value`)) < 0.05, j = "FDR-corrected p-value", part = "body") |>
  bold(i = ~ as.numeric(gsub("<", "", `FDR-corrected p-value `)) < 0.05, j = "FDR-corrected p-value ", part = "body") |>
  bold(i = ~ as.numeric(gsub("<", "", ` FDR-corrected p-value `)) < 0.05, j = " FDR-corrected p-value ", part = "body") |>
  flextable::font(fontname = "Calibri", part = "all") |> 
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")

## POPs_sd_proteomic_figure_sensi_als ----
POPs_sd_proteomic_figure_sensi_als <- 
  main_results |>
  filter(model == "adjusted" & 
           analysis %in% c("main", "sensi_als_cases", "sensi_als_controls")) |>
  mutate(
    analysis = fct_recode(analysis,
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
  geom_text_repel(
    aes(label = outcome),
    size = 2.5,
    max.overlaps = 20,
    segment.color = 'grey50') +
  facet_grid(exposure ~ analysis, scales = "fixed", switch = "y") +
  scale_color_manual(values = c("FDR-corrected p-value < 0.05" = "firebrick3", 
                                "FDR-corrected p-value ≥ 0.05" = "black")) +
  labs(x = "Beta", y = "-log10(p-value)") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom", 
    legend.title = element_blank(),
    strip.text = element_text(face = "bold"),
    strip.text.y.left = element_text(angle = 0, hjust = 1), 
    strip.placement = "outside")

# Assemblage ----
results_POPs_proteomic <- list(
  main = list(main_results = main_results, 
              POPs_sd_proteomic_table = POPs_sd_proteomic_table, 
              POPs_sd_proteomic_figure = POPs_sd_proteomic_figure, 
              POPs_sd_NfL_table = POPs_sd_NfL_table, 
              POPs_sd_proteomic_figure_forest = POPs_sd_proteomic_figure_forest), 
  sensi_sex = list(POPs_sd_proteomic_table_sensi_sex = POPs_sd_proteomic_table_sensi_sex, 
                   POPs_sd_proteomic_figure_sensi_sex = POPs_sd_proteomic_figure_sensi_sex),
  sensi_als = list(POPs_sd_proteomic_table_sensi_als = POPs_sd_proteomic_table_sensi_als, 
                   POPs_sd_proteomic_figure_sensi_als = POPs_sd_proteomic_figure_sensi_als), 
  copol = list(POPs_sd_proteomic_table_copol = POPs_sd_proteomic_table_copol, 
               POPs_sd_proteomic_figure_copol = POPs_sd_proteomic_figure_copol, 
               POPs_sd_proteomic_figure_forest_copol = POPs_sd_proteomic_figure_forest_copol))

# Export ----
saveRDS(results_POPs_proteomic, file = "~/Documents/POP_ALS_2025_02_03/2_output/2.8_results_POPs_proteomic.rds")

rm(main_results, 
   POPs_sd_proteomic_table, 
   POPs_sd_proteomic_figure, 
   POPs_sd_proteomic_figure_forest, 
   POPs_sd_NfL_table, 
   POPs_sd_proteomic_table_sensi_sex, 
   POPs_sd_proteomic_figure_sensi_sex, 
   POPs_sd_proteomic_table_sensi_als, 
   POPs_sd_proteomic_figure_sensi_als, 
   POPs_sd_proteomic_table_copol, 
   POPs_sd_proteomic_figure_copol, 
   POPs_sd_proteomic_figure_forest_copol)


# Mediation selective - counterfactual framework, matched case-control design ----
# Mediator model (M ~ A + C): controls only
# Outcome model: conditional logistic regression, strata = matched set
# CI: percentile bootstrap resampling matched sets



# POPs - ALS ----
#HCB
#Σchlordane

# Proteins - ALS ----
proteins_ALS <- results_proteomic_ALS_occurrence$main$main_results |> 
  filter(term == "Continuous" &
           model == "adjusted" &
           analysis == "main" &
           p_value_raw <0.051) |>
  select(explanatory) |>
  pull()
View()

# POPs - proteins ----
PCB_4_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "PCB-4" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

PCB_NDL_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "PCB-NDL" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

PCB_DL_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "PCB-DL" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

OCP_HCB_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "HCB" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

ΣDDT_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "ΣDDT" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

OCP_β_HCH_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "β-HCH" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

Σchlordane_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "Σchlordane" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

ΣPBDE_proteins <- results_POPs_proteomic$main$main_results |> 
  filter(analysis == "main" &
           model == "adjusted" &
           exposure == "ΣPBDE" &
           p.value_raw <0.051) |> 
  select(outcome) |>
  pull()

intersect(proteins_ALS, OCP_HCB_proteins)
intersect(proteins_ALS, Σchlordane_proteins)


bdd_danish |>
  select(als, all_of(POPs_group)) |>
  pivot_longer(cols = -als, names_to = "POPs", values_to = "values") |>
  mutate(POPs = factor(POPs, levels = POPs_group_labels), 
         POPs = fct_recode(POPs, !!!POPs_group_labels), 
         POPs = fct_rev(POPs),
         als = as.character(als), 
         als = fct_recode(als, "Cases" = "1", 
                          "Controls" = "0")) |>
  arrange(POPs, als) |>
  ggplot() +
  aes(x = POPs, y = values, fill = als) +
  geom_boxplot() +
  scale_fill_manual(
    breaks = c("Cases", "Controls"),
    values = c(Cases = "darkgrey", Controls = "white")) +
  scale_y_continuous(trans = "log", 
                     labels = number_format(accuracy = 1)) +
  labs(x = "POPs", y = "Pre-disease plasma concentrations (pg/ml)", fill = "ALS") +
  coord_flip() +
  theme_lucid()


library(survival)

## 1. Pairs to test ----
selected_pairs <- bind_rows(
  tibble(exposure = "OCP_HCB_sd",
         protein  = intersect(proteins_ALS, OCP_HCB_proteins)),
  tibble(exposure = "Σchlordane_sd",
         protein  = intersect(proteins_ALS, Σchlordane_proteins))) |>
  mutate(outcome = map_chr(protein, \(p) str_subset(proteomic, paste0("_", p, "$"))))

## 2. Functions ----
med_names <- c("a", "b", "NDE", "NIE", "TE", "prop_med")

# One data frame per pair, with standardized column names
prepare_pair <- function(exposure, outcome) {
  bdd_danish |>
    transmute(set = match, als,
              A = .data[[exposure]], M = .data[[outcome]],
              birth_year, sex, smoking_2cat_i, bmi)
}

# Point estimates (log-OR scale for NDE, NIE, TE; delta = +1 SD of log-POP)
mediation_estimates <- function(d) {
  m_fit <- lm(M ~ A + birth_year + sex + smoking_2cat_i + bmi,
              data = d[d$als == 0, ])                                           # controls only
  y_fit <- clogit(als ~ A + M + smoking_2cat_i + bmi + strata(set), data = d)   # matching absorbed by strata
  a   <- unname(coef(m_fit)["A"])
  th1 <- unname(coef(y_fit)["A"])
  th2 <- unname(coef(y_fit)["M"])
  c(a = a, b = th2, NDE = th1, NIE = a * th2,
    TE = th1 + a * th2, prop_med = (a * th2) / (th1 + a * th2))
}

# Bootstrap by matched set (both models refitted at each draw)
bootstrap_mediation <- function(d, B) {
  rows_by_set <- split(seq_len(nrow(d)), d$set)
  boot <- map(seq_len(B), \(b) {
    idx <- rows_by_set[sample(length(rows_by_set), replace = TRUE)]
    d_b <- d[unlist(idx, use.names = FALSE), ]
    d_b$set <- rep(seq_along(idx), lengths(idx))                                # new set ids (duplicates allowed)
    tryCatch(mediation_estimates(d_b),
             error = \(e) rep(NA_real_, length(med_names)))
  })
  boot <- do.call(rbind, boot)
  colnames(boot) <- med_names
  boot
}

summarise_pair <- function(exposure, outcome, B) {
  d    <- prepare_pair(exposure, outcome)
  est  <- mediation_estimates(d)
  boot <- bootstrap_mediation(d, B)
  ci   <- apply(boot, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  tibble(quantity  = med_names,
         estimate  = unname(est),
         conf.low  = ci[1, ],
         conf.high = ci[2, ],
         n_boot_ok = sum(complete.cases(boot)))
}

## 3. Sanity check on one pair (B small) ----
d_test <- prepare_pair("OCP_HCB_sd", "proteomic_metabolism_ARG1")
mediation_estimates(d_test)

# TE via the difference method should be close to TE = th1 + a*th2
clogit(als ~ A + smoking_2cat_i + bmi + strata(set), data = d_test) |> coef()

summarise_pair("OCP_HCB_sd", "proteomic_metabolism_ARG1", B = 200)
rm(d_test)

## 4. Full run ----
set.seed(1996)
mediation_results <- selected_pairs |>
  mutate(res = map2(exposure, outcome, \(e, o) summarise_pair(e, o, B = 2000))) |>
  unnest(res)
rm(selected_pairs)

## 5. Formatting ----
mediation_results <- mediation_results |>
  mutate(
    exposure = str_replace_all(exposure, c("OCP_HCB_sd" = "HCB", "Σchlordane_sd" = "Σchlordane")),
    across(c(estimate, conf.low, conf.high),
           \(x) if_else(quantity %in% c("NDE", "NIE", "TE"), exp(x), x),
           .names = "{.col}_display"),
    scale = case_when(quantity == "a" ~ "beta (NPX per +1 SD log-POP)",
                      quantity == "b" ~ "log-OR per +1 NPX",
                      quantity == "prop_med" ~ "proportion",
                      TRUE ~ "OR per +1 SD log-POP"))

mediation_summary <- mediation_results |>
  filter(quantity %in% c("a", "b", "NDE", "NIE", "TE", "prop_med")) |>
  transmute(exposure, protein,
            quantity,
            res = sprintf("%.2f (%.2f, %.2f)", estimate_display, conf.low_display, conf.high_display)) |>
  pivot_wider(names_from = quantity, values_from = res) |>
  select(exposure, protein, a, b, NDE, NIE, TE, prop_med)

mediation_summary |> View()




## test en copullutant  ----
library(mgcv)

other_pops <- setdiff(POPs_group_sd, "PCB_4_sd")   # même jeu que dans vos copolluants
cov_adj    <- "smoking_2cat_i + bmi"

# a) clogit copolluants, échelle log-SD (celle de la médiation)
f_clogit <- as.formula(paste("als ~", paste(other_pops, collapse = " + "),
                             "+ fS_Kol + marital_status_2cat_i + education_i +", cov_adj, "+ strata(match)"))
clogit(f_clogit, data = bdd_danish) |>
  broom::tidy(exponentiate = TRUE, conf.int = TRUE) |>
  filter(term %in% other_pops)

# b) GAM linéaire comme dans le papier, mais sur log-SD (à comparer avec l'échelle brute)
f_gam <- as.formula(paste("als ~", paste0("s(", other_pops, ")", collapse = " + "),
                          "+ birth_year + sex + fS_Kol + marital_status_2cat_i + education_i +", cov_adj))
summary(mgcv::gam(f_gam, data = bdd_danish, family = binomial, method = "REML"))$s.table

# c) même GAM terme linéaire par POP (EDF = 1 → équivalent à un glm)
f_glm <- as.formula(paste("als ~", paste(other_pops, collapse = " + "),
                          "+ birth_year + sex + fS_Kol + marital_status_2cat_i + education_i + ", cov_adj))
glm(f_glm, data = bdd_danish, family = binomial) |>
  broom::tidy(exponentiate = TRUE, conf.int = TRUE) |>
  filter(term %in% other_pops)


library(car)

# 1. Corrélations entre POPs (échelle log-SD)
bdd_danish |>
  select(all_of(other_pops)) |>
  cor() |>
  round(2)

# 2. VIF du modèle copolluants
car::vif(glm(f_glm, data = bdd_danish, family = binomial))[other_pops]

# 3. HCB seul vs copolluants, en log-SD (clogit)
clogit(als ~ OCP_HCB_sd + smoking_2cat_i + bmi + fS_Kol +
         marital_status_2cat_i + education_i + strata(match), data = bdd_danish) |>
  broom::tidy(exponentiate = TRUE, conf.int = TRUE) |>
  filter(term == "OCP_HCB_sd")

# 4. GAM corrigé
mgcv::gam(f_gam, data = bdd_danish, family = binomial, method = "REML") |>
  summary() |> pluck("s.table")


## Tester l'echelle brute ----
raw_pops <- str_remove(other_pops, "_sd$")     # noms des variables brutes

bdd_raw <- bdd_danish |>
  mutate(across(all_of(raw_pops), \(x) as.numeric(scale(x)), .names = "{.col}_rawsd"))

# a) HCB brut, univarié, clogit
clogit(als ~ OCP_HCB_rawsd + smoking_2cat_i + bmi + fS_Kol +
         marital_status_2cat_i + education_i + strata(match), data = bdd_raw) |>
  broom::tidy(exponentiate = TRUE, conf.int = TRUE) |> filter(term == "OCP_HCB_rawsd")

# b) copolluants brut, clogit
f_raw <- as.formula(paste("als ~", paste0(raw_pops, "_rawsd", collapse = " + "),
                          "+ smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i + strata(match)"))
clogit(f_raw, data = bdd_raw) |>
  broom::tidy(exponentiate = TRUE, conf.int = TRUE) |> filter(str_detect(term, "_rawsd"))

# c) robustesse : HCB brut en retirant les 10 valeurs les plus hautes (cas ou témoins)
bdd_raw |>
  filter(OCP_HCB < sort(OCP_HCB, decreasing = TRUE)[10]) |>
  clogit(als ~ OCP_HCB_rawsd + smoking_2cat_i + bmi + fS_Kol +
           marital_status_2cat_i + education_i + strata(match), data = _) |>
  broom::tidy(exponentiate = TRUE, conf.int = TRUE) |> filter(term == "OCP_HCB_rawsd")

# d) VIF
car::vif(glm(f_glm, data = bdd_danish, family = binomial))
