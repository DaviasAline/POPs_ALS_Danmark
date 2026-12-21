# Aline Davias
# Analysis of als risk depending on proteomic profile 

# Data and package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")
results_proteomic_ALS_occurrence_y_to_als <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.6.4_results_proteomic_ALS_occurrence_y_to_als.rds") 
results_proteomic_ALS_occurrence_tidymodels <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.6.3_results_proteomic_ALS_occurrence_tidymodels.rds")
rm(bdd_danish_icd, bdd_danish_icd_long, bdd_danish_POPs_loq, bdd_finnish, bdd, bdd_danish_proteomic)

library(ggraph)

# Data preparation ----
# Merge des vecteurs protéomiques et EVs 
proteomic <- c(proteomic, EVs_log10)                                            

# Paramètres outliers 
# outlier si |z| > outlier_k, z étant calculé sur les sets complets (pour un prédicteur donné)
outlier_k <- 4  
models <- list(base     = NULL,
               adjusted = c("smoking_2cat_i", "bmi"))

# Garde les sets appariés dont le CAS vérifie la condition (les contrôles suivent)
keep_cases <- function(data, cond) {
  data |>
    group_by(match) |>
    filter(any(als == 1 & {{ cond }})) |>
    ungroup()
}
q50 <- function(data) quantile(data$follow_up, 0.5, na.rm = TRUE)

d3 <- keep_cases(bdd_danish, follow_up > 60)                                    # sensi 3 : on retire les cas (et leurs contrôles) avec follow-up < 60 mois

datasets <- list(
  main           = bdd_danish,                                                  # variables non standardisées
  sensi_2        = keep_cases(bdd_danish, follow_up < 60),                      # sensi 2 : follow-up < 60 mois
  sensi_3        = d3,
  sensi_3_4      = keep_cases(d3, follow_up <= q50(d3)),                        # sensi 4 : 50% des follow-up les plus courts (après sensi 3)
  sensi_3_5      = keep_cases(d3, follow_up >  q50(d3)),                        # sensi 5 : 50% des follow-up les plus longs (après sensi 3)
  sensi_7_female = keep_cases(bdd_danish, sex == "Female"),                     # sensi 7
  sensi_7_male   = keep_cases(bdd_danish, sex == "Male"))

# Sensibilité EV : normalisation des marqueurs EV (valeurs brutes EVs_raw) 
# Marqueur X / somme des dénominateurs -> log10 (ici). La standardisation est faite dans fit_one,
# après retrait des sets avec valeur manquante / non finie pour ce marqueur.
# Un marqueur qui fait partie du dénominateur est exclu de sa propre normalisation.
ev_norms <- list(tetra3      = c("CD9", "CD63", "CD81"),                        # X / (CD9+CD63+CD81)
                 CD9         = "CD9",                                           # X / CD9
                 CD63        = "CD63",                                          # X / CD63
                 CD81        = "CD81",                                          # X / CD81
                 tetra3_CD29 = c("CD9", "CD63", "CD81", "CD29"))                # X / (CD9+CD63+CD81+CD29)

analysis_vars <- map(datasets, ~proteomic)                                      # variables testées dans chaque analyse

for (nm in names(ev_norms)) {
  den_cols <- paste0("ev_", ev_norms[[nm]], "_raw")
  markers  <- setdiff(EVs_raw, den_cols)
  new_vars <- paste0(str_remove(markers, "_raw$"), "_norm_", nm)
  den      <- rowSums(bdd_danish[den_cols])                                     # NA si un des dénominateurs est manquant
  
  if (any(bdd_danish[c(markers, den_cols)] <= 0, na.rm = TRUE))
    warning("Valeurs brutes <= 0 pour ", nm, " : ratio non fini, les sets concernés seront retirés pour ces marqueurs")
  
  a <- paste0("sensi_ev_", nm)
  datasets[[a]] <- bind_cols(bdd_danish,
                             map(markers, ~suppressWarnings(log10(bdd_danish[[.x]] / den))) |>
                               set_names(new_vars) |> as_tibble())
  analysis_vars[[a]] <- new_vars
}


n_analysis <- map_int(datasets, nrow)                                           # N par analyse (avant exclusions propres à chaque prédicteur)
cut_years  <- round(unname(q50(d3)) / 12, 1)                                    # coupure du follow-up (années) pour sensi_3_4 / sensi_3_5
rm(nm, den_cols, markers, new_vars, den, a, d3)                                                                          # [rm] datasets et cut_years sont construits


# Effects of the covariates on ALS risk ----
covar <- tbl_merge(
  tbls = list(
    tbl_1 = bdd_danish |>
      select(als, sex, baseline_age, smoking_2cat_i, bmi, fS_Kol, marital_status_2cat_i, education_i) |>
      tbl_uvregression(y = als, method = glm, method.args = list(family = binomial),
                       exponentiate = TRUE,
                       estimate_fun = label_number(accuracy = 0.1, decimal.mark = "."),
                       pvalue_fun = custom_pvalue_fun) |>
      bold_labels(),
    tbl_2 = clogit(als ~ sex + baseline_age + smoking_2cat_i + bmi + fS_Kol +
                     marital_status_2cat_i + education_i, data = bdd_danish) |>
      tbl_regression(exponentiate = TRUE,
                     estimate_fun = label_number(accuracy = .1, decimal.mark = "."),
                     pvalue_fun = custom_pvalue_fun) |>
      bold_labels()),
  tab_spanner = c("**Univariate**", "**Adjusted**"))


# Preparation des fonctions ----
# Fonction d'ajustement : 1 protéine, 1 dataset, 1 modèle 
# Pour CE prédicteur :
#  1) on retire TOUJOURS les sets appariés (cas + contrôles) contenant au moins une valeur
#     manquante ou non finie (cas OU contrôle) ;
#  2) scale() est calculé sur les sets restants (OR = par SD de l'échantillon analysé) ;
#  3) si outlier = TRUE : on retire en plus les sets contenant au moins un outlier (|z| > k),
#     sans re-standardiser (l'échelle reste celle de l'analyse sans outliers).
prep_data <- function(data, var, outlier = FALSE, k = outlier_k) {
  na_sets <- unique(data$match[!is.finite(data[[var]])])
  data <- filter(data, !match %in% na_sets)
  data$x_sd <- as.numeric(scale(data[[var]]))                                   # prédicteur standardisé
  
  out_sets <- if (outlier) unique(data$match[abs(data$x_sd) > k])
  list(data = filter(data, !match %in% out_sets), na_sets = na_sets, out_sets = out_sets)
}

fit_one <- function(var, analysis, model, outlier, k = outlier_k) {
  prep <- prep_data(datasets[[analysis]], var, outlier, k)
  
  f <- reformulate(c("x_sd", models[[model]], "strata(match)"), response = "als")
  
  tryCatch(
    clogit(f, data = prep$data) |>
      tidy(exponentiate = TRUE, conf.int = TRUE) |>
      filter(term == "x_sd") |>
      transmute(explanatory = var, term = "Continuous",
                OR = estimate, lower_CI = conf.low, upper_CI = conf.high, p_value = p.value,
                model = model, analysis = paste0(analysis, if (outlier) "_outlier"),
                n_sets_na = length(prep$na_sets), n_sets_outlier = length(prep$out_sets)),
    error = function(e) { message("Echec : ", var, " / ", analysis, " / ", model, " : ", conditionMessage(e)); NULL })
}


# Analyses ----
#Toutes les analyses (principale + sensibilités, avec et sans outliers) 
grid <- tibble(analysis = names(analysis_vars), var = analysis_vars) |>         # chaque analyse a ses propres variables
  unnest(var) |>
  cross_join(expand_grid(model = names(models), outlier = c(FALSE, TRUE)))
# -> pour limiter les outliers à l'analyse principale : filter(grid, !outlier | analysis == "main")

results <- pmap_dfr(grid, fit_one)

# Mise en forme des résultats 
main_results <- results |>
  rename(OR_raw = OR, p_value_raw = p_value) |>
  group_by(analysis, model, is_ev = str_detect(explanatory, "^ev_")) |>
  mutate(p_value_fdr = p.adjust(p_value_raw, method = "fdr")) |>               # FDR par analyse x modèle x (protéines vs EVs)
  ungroup() |>
  select(-is_ev) |>
  mutate(OR = number(OR_raw, accuracy = 0.01, decimal.mark = "."),
         "95% CI" = paste0(number(lower_CI, accuracy = 0.01, decimal.mark = "."), ", ",
                           number(upper_CI, accuracy = 0.01, decimal.mark = ".")),
         p_value = ifelse(p_value_raw < 0.01, "<0.01", number(p_value_raw, accuracy = 0.01, decimal.mark = ".")),
         protein_group = case_when(str_detect(explanatory, "proteomic_immun_res") ~ "Immune response",
                                   str_detect(explanatory, "proteomic_metabolism") ~ "Metabolism",
                                   str_detect(explanatory, "proteomic_neuro_explo") ~ "Neuro-exploratory",
                                   str_detect(explanatory, "ev_") ~ "Extracellular Vesicles"),
         explanatory = explanatory |>
           str_remove("_log10$") |>                                             # EV principaux : même nom que les EV normalisés
           str_remove("_norm_.*$") |>                                           # EV normalisés : le dénominateur est dans `analysis`
           str_remove("^(proteomic_immun_res_|proteomic_metabolism_|proteomic_neuro_explo_|ev_)")) |>
  arrange(explanatory) |>
  select(analysis, model, explanatory, protein_group, term,
         starts_with("OR"), starts_with("95%"), starts_with("p_value"),
         lower_CI, upper_CI, starts_with("n_sets"))

rm(grid, results, analysis_vars, datasets, fit_one)                             


# Tables and Figures ----


## Tableau covariates - als risk ----
covar


# Paramètres  
std_analyses <- c("main", "sensi_2", "sensi_3", "sensi_3_4", "sensi_3_5")
ev_analyses  <- paste0("sensi_ev_", names(ev_norms))                            # EV normalisés (script d'analyses)
all_analyses <- c(std_analyses, ev_analyses, "sensi_7_female", "sensi_7_male")
with_outlier <- function(x) c(x, paste0(x, "_outlier"))
suffixes     <- c(standard = "", outlier = "_outlier")
models_lab   <- c(base = "Base model", adjusted = "Adjusted model")

footer_std <- c("1All models are matched on birth year and sex. Adjusted models further account for smoking and body mass index.",
                "2Estimated risk of ALS associated with a one standard deviation increase in pre-disease plasma concentration of proteins.",
                "3CI: Confidence interval.")
footer_sex <- c("1All models are matched on birth year and adjusted for smoking and body mass index.", footer_std[-1])
footer_for <- function(a) {                                                     # footer adapté à l'analyse (outliers, normalisation EV)
  extra <- c(
    if (str_starts(a, "sensi_ev_"))
      sprintf("EV marker intensities were divided by %s before log10 transformation and standardization.",
              paste(ev_norms[[a |> str_remove("^sensi_ev_") |> str_remove("_outlier$")]], collapse = " + ")),
    if (str_ends(a, "_outlier"))
      sprintf("For each marker, matched sets (cases and their controls) with at least one participant beyond %s SD from the mean were excluded.", outlier_k))
  c(footer_std, paste0(length(footer_std) + seq_along(extra), extra))
}


# Fonction : tableau flextable 
# data   : main_results déjà filtré (term, model et/ou analysis)
# by     : colonne qui définit les blocs de colonnes ("model" ou "analysis")
# groups : vecteur nommé c(valeur_de_by = "Libellé du bloc")
make_ft <- function(data, by, groups, footer = footer_std) {
  stats <- c("OR", "95% CI", "p_value")
  keys  <- c("protein_group", "explanatory", as.vector(outer(stats, names(groups), paste, sep = "_")))
  
  wide <- data |>
    group_by(explanatory) |>
    filter(any(p_value_raw < 0.05, na.rm = TRUE)) |>                            # protéines significatives (dans au moins un bloc)
    ungroup()
  
  if (nrow(wide) == 0) return(NULL)                                             # aucune protéine significative : pas de tableau
  
  wide <- wide |>
    select(all_of(by), protein_group, explanatory, all_of(stats)) |>
    pivot_wider(names_from = all_of(by), values_from = all_of(stats)) |>
    arrange(protein_group, explanatory) |>
    select(all_of(keys))
  
  header <- data.frame(
    col_keys = keys,
    top      = c("Protein group", "Pre-disease plasma proteins", rep(unname(groups), each = 3)),
    bottom   = c("Protein group", "Pre-disease plasma proteins", rep(c("OR", "95% CI", "p-value"), length(groups))))
  
  flextable(wide) |>
    set_header_df(mapping = header, key = "col_keys") |>
    add_footer_lines(footer) |>
    theme_vanilla() |>
    merge_h(part = "header") |>
    merge_v(part = "header") |>
    merge_v(j = "protein_group") |>
    align(align = "center", part = "all") |>
    align(j = c("protein_group", "explanatory"), align = "left", part = "all") |>
    bold(j = c("protein_group", "explanatory"), part = "body") |>
    flextable::font(fontname = "Calibri", part = "all") |>
    fontsize(size = 10, part = "all") |>
    padding(padding.top = 0, padding.bottom = 0, part = "all")
}


# Fonction : volcano plot 
volcano <- function(data, title) {
  p <- data |>
    mutate(neg_log10_p = -log10(p_value_raw),
           significance = case_when(p_value_raw < 0.05 & OR_raw > 1 ~ "OR>1 & p-value<0.05",
                                    p_value_raw < 0.05 & OR_raw < 1 ~ "OR<1 & p-value<0.05",
                                    TRUE ~ "p-value>0.05")) |>
    ggplot(aes(x = OR_raw, y = neg_log10_p, color = significance)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_text_repel(data = ~filter(.x, p_value_raw < 0.05), aes(label = explanatory),
                    size = 3.5, max.overlaps = 20, box.padding = 0.4, point.padding = 0.2,
                    segment.color = "grey20", color = "black") +
    scale_color_manual(values = c("OR<1 & p-value<0.05" = "blue",
                                  "p-value>0.05" = "grey70",
                                  "OR>1 & p-value<0.05" = "red")) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_x_continuous(limits = c(0, or_max), breaks = seq(0, or_max, by = 0.5)) +   # bornes calculées sur toutes les analyses :
    scale_y_continuous(limits = c(0, p_max),  breaks = seq(0, p_max, by = 1)) +      # aucun point tronqué, graphiques comparables
    theme_minimal(base_size = 14) +
    labs(title = title, x = "OR", y = "-log10(p-value)", color = "")
  
  if (n_distinct(data$analysis) > 1) p <- p + facet_grid(cols = vars(analysis))  # ex : femmes / hommes
  p
}


# Données de base 
res <- main_results |> filter(term == "Continuous")

# Bornes des axes des volcano plots, communes à toutes les figures (OR max et -log10(p) max observés)
or_max <- ceiling(max(res$OR_raw, na.rm = TRUE) * 2) / 2
p_max  <- max(-log10(res$p_value_raw[res$p_value_raw > 0]), na.rm = TRUE) |> (\(x) ceiling(x * 10) / 10)()


## Tableaux : base vs ajusté, pour chaque analyse (avec et sans outliers) ----
# -> tables_std$main, tables_std$sensi_2, tables_std$sensi_2_outlier, ...
tables_std <- map(set_names(with_outlier(c(std_analyses, ev_analyses))), \(a)
                  make_ft(filter(res, analysis == a), by = "model", groups = models_lab, footer = footer_for(a)))


## Tableaux : comparaison AVEC vs SANS outliers ----
# -> tables_outlier$main$base, tables_outlier$main$adjusted, tables_outlier$sensi_3$adjusted, ...
tables_outlier <- map(set_names(all_analyses), \(a)
                      map(set_names(names(models_lab)), \(m)
                          make_ft(filter(res, model == m, analysis %in% c(a, paste0(a, "_outlier"))),
                                  by = "analysis",
                                  groups = set_names(c("All participants", "Outliers excluded"), c(a, paste0(a, "_outlier"))),
                                  footer = footer_for(paste0(a, "_outlier")))))


## Tableaux : comparaison femmes / hommes, modèle ajusté ----
# -> tables_sex$standard, tables_sex$outlier
sex_groups <- function(sfx) set_names(c("Females and males (main analyses)", "Females", "Males"),
                                      paste0(c("main", "sensi_7_female", "sensi_7_male"), sfx))
tables_sex <- map(suffixes, \(sfx)
                  make_ft(filter(res, model == "adjusted", analysis %in% names(sex_groups(sfx))),
                          by = "analysis", groups = sex_groups(sfx), footer = footer_sex))
rm(footer_std, footer_sex, footer_for, make_ft, sex_groups, all_analyses)       


## Figures : volcano plots ----
# -> figs$main$base, figs$main$adjusted, figs$sensi_2_outlier$base, ...
figs <- map(set_names(with_outlier(c(std_analyses, ev_analyses))), \(a)
            map(set_names(names(models_lab)), \(m)
                volcano(filter(res, analysis == a, model == m), paste(str_to_title(m), "logistic models"))))

# -> figs_sex$standard$base, figs_sex$outlier$adjusted, ... (facettes femmes / hommes)
figs_sex <- map(suffixes, \(sfx)
                map(set_names(names(models_lab)), \(m)
                    volcano(filter(res, model == m, analysis %in% paste0(c("sensi_7_female", "sensi_7_male"), sfx)),
                            paste(str_to_title(m), "logistic models"))))
rm(models_lab, with_outlier, std_analyses)              


## Figures : forest plot (femmes vs hommes, modèle ajusté) ----
forest_sex <- function(sfx = "") {
  res |>
    filter(model == "adjusted", analysis %in% paste0(c("sensi_7_female", "sensi_7_male"), sfx)) |>
    group_by(explanatory) |>
    filter(any(p_value_raw < 0.05)) |>
    ungroup() |>
    mutate(analysis = if_else(str_detect(analysis, "female"), "Females", "Males")) |>
    group_by(explanatory) |>
    mutate(or_male = first(OR_raw[analysis == "Males"])) |>
    ungroup() |>
    mutate(explanatory = fct_reorder(explanatory, or_male)) |>
    ggplot(aes(x = explanatory, y = OR_raw, ymin = lower_CI, ymax = upper_CI, color = analysis)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
    geom_pointrange(position = position_dodge(width = 0.5), size = 0.4) +
    scale_color_manual(values = c("Females" = "gray70", "Males" = "black")) +
    labs(x = "Proteins", y = "Odds Ratio", color = "") +
    theme_lucid() +
    coord_flip()
}
forest_sex_main    <- forest_sex()
forest_sex_outlier <- forest_sex("_outlier")

                                                           



## Figures : différence cas - moyenne des témoins appariés en fonction du temps avant diagnostic ----
# Variables en échelle log (log2 pour les protéines, log10 pour les EVs) : la différence = log fold change
# Nécessite (script d'analyses) : main_results, proteomic (incluant EVs_log10), bdd_danish, prep_data()

# Nom "propre" d'une variable : même nettoyage que dans main_results
clean_name <- function(x) {
  x |>
    str_remove("_log10$") |>
    str_remove("^(proteomic_immun_res_|proteomic_metabolism_|proteomic_neuro_explo_|ev_)")
}

# Prédicteurs avec p < 0.05 "à un moment donné" (modèle ajusté) 
# = dans au moins une analyse, avec ou sans outliers (hors EV normalisés) + fenêtres y_to_als
y_to_als_analyses <- c("main_y_5_10ans", "main_y_10_15ans", "main_y_15_20ans")

# (les deux objets n'ont pas les mêmes types de colonnes, ex. lower_CI numérique vs texte :
#  on extrait donc les noms séparément au lieu de les empiler avec bind_rows)
sig_from <- function(results) {
  results |>
    filter(model == "adjusted", term == "Continuous", as.numeric(p_value_raw) < 0.05) |>
    pull(explanatory)
}

sig_names <- unique(c(
  sig_from(filter(main_results, !str_starts(analysis, "sensi_ev_"))),
  sig_from(filter(results_proteomic_ALS_occurrence_y_to_als$logistic_fixed_horizon$proteome_wide$main_results,
                  analysis %in% y_to_als_analyses))))

prot_signi <- proteomic[clean_name(proteomic) %in% sig_names]


# Graphique pour une variable, avec ou sans retrait des sets contenant un outlier
# Mêmes sets que dans les analyses (prep_data) : sets avec valeur manquante retirés ;
# si outlier = TRUE, sets contenant un outlier (|z| > outlier_k) retirés pour ce prédicteur.
ratio_plot <- function(col, outlier = FALSE) {
  name <- clean_name(col)
  prep <- prep_data(bdd_danish, col, outlier)
  
  prep$data |>
    group_by(match) |>
    summarise(diff_val  = .data[[col]][als == 1] - mean(.data[[col]][als == 0]),   # différence sur la variable non standardisée
              follow_up = unique(follow_up[als == 1]),
              .groups = "drop") |>
    ggplot(aes(x = -follow_up / 12, y = diff_val)) +
    geom_point(alpha = 0.6, color = "darkblue") +
    geom_smooth(method = "loess", se = FALSE, color = "red", span = 0.75) +
    labs(x = "Time to ALS diagnosis (years)",
         y = paste0("Difference in ", name, " between case and matched controls"),
         title = name,
         subtitle = if (outlier) sprintf("Outliers excluded (%d matched sets removed)", length(prep$out_sets))
         else "All matched sets with complete data") +
    theme_lucid() +
    theme(text = element_text(size = 16, color = "black", face = "bold"),
          axis.text = element_text(size = 16, color = "black", face = "bold"),
          plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(size = 12, hjust = 0.5))
}

# -> plots_list$CD9$all_sets, plots_list$CD9$no_outliers, ...
plots_list <- set_names(prot_signi, clean_name(prot_signi)) |>
  map(\(col) list(all_sets    = ratio_plot(col, outlier = FALSE),
                  no_outliers = ratio_plot(col, outlier = TRUE)))
rm(y_to_als_analyses, sig_from, sig_names, prot_signi, ratio_plot, prep_data, clean_name) 


## Figures : ALS risk score simple ----
# Score = somme pondérée des z-scores des prédicteurs significatifs de l'analyse principale (poids = log OR par SD).
# Sorties : table OR (clogit), plot LOESS, courbes ROC par strate de temps avant diagnostic.
# Nécessite (script d'analyses) : main_results, proteomic, bdd_danish, models, keep_cases, q50, cut_years
# Nécessite aussi le package pROC.
# ATTENTION : prédicteurs et poids viennent des mêmes données que l'évaluation -> performance apparente (optimiste).

# Paramètres 
score_model <- "adjusted"   # modèle dont viennent les poids : "base" ou "adjusted"
p_thr       <- 0.05         # seuil de sélection (p_value_raw, analyse principale)
winsor      <- NULL         # plafond des |z| (ex. 3 = plafonné à +/-3) ; NULL = aucun plafond

clean_name <- function(x) {                                                     # même nettoyage que dans main_results
  x |>
    str_remove("_log10$") |>
    str_remove("^(proteomic_immun_res_|proteomic_metabolism_|proteomic_neuro_explo_|ev_)")
}
group_of <- \(x) case_when(str_detect(x, "proteomic_immun_res") ~ "Immune response",
                           str_detect(x, "proteomic_metabolism") ~ "Metabolism",
                           str_detect(x, "proteomic_neuro_explo") ~ "Neuro-exploratory",
                           str_detect(x, "ev_") ~ "Extracellular Vesicles")
std_z <- function(x, mu = mean(x, na.rm = TRUE), s = sd(x, na.rm = TRUE), w = winsor) {   # z-score winsorisé
  x[!is.finite(x)] <- NA
  z <- (x - mu) / s
  if (!is.null(w)) z <- pmax(pmin(z, w), -w)
  z
}
na_by_set <- function(x, match) ave(x, match, FUN = \(v) if (anyNA(v)) rep(NA_real_, length(v)) else v)


# 1. Construction du score 
var_map <- tibble(var = proteomic, explanatory = clean_name(proteomic), protein_group = group_of(proteomic))
stopifnot(!anyDuplicated(var_map[c("explanatory", "protein_group")]))

weights <- main_results |>
  filter(analysis == "main", model == score_model, term == "Continuous", p_value_raw < p_thr) |>
  transmute(explanatory, protein_group, beta = log(OR_raw)) |>
  left_join(var_map, by = c("explanatory", "protein_group"))
stopifnot(!anyNA(weights$var))

Z <- sapply(weights$var, \(v) std_z(bdd_danish[[v]]))                           # 1 colonne par prédicteur retenu
bdd_score <- bdd_danish |>
  mutate(score = as.numeric(Z %*% weights$beta),                                # somme pondérée
         score = as.numeric(scale(na_by_set(score, match))))                    # 1 SD ; NA pour tout le set si un membre a une valeur manquante
rm(var_map, group_of, std_z, na_by_set, clean_name)                             

# Strates de temps avant diagnostic (mêmes que la table S1 / la figure 1)
d3 <- keep_cases(bdd_score, follow_up > 60)
strata_labels <- c("All cases and controls", "Years to ALS diagnosis < 5 years",
                   sprintf("Years to ALS diagnosis between 5 and %s years", cut_years),
                   sprintf("Years to ALS diagnosis > %s years", cut_years))
strata <- list(bdd_score,
               keep_cases(bdd_score, follow_up < 60),
               keep_cases(d3, follow_up <= q50(d3)),
               keep_cases(d3, follow_up >  q50(d3))) |>
  set_names(strata_labels) |>
  map(\(x) filter(x, !is.na(score)))                                            # sets complets uniquement
rm(d3)                                                                         


### 1. Table : OR de la relation ALS ~ score (régression logistique conditionnelle) ----
fit_or <- function(data, covars) {
  clogit(reformulate(c("score", covars, "strata(match)"), response = "als"), data = data) |>
    tidy(exponentiate = TRUE, conf.int = TRUE) |>
    filter(term == "score")
}

score_or <- imap_dfr(strata, \(data, stratum) {
  map_dfr(c("base", "adjusted"), \(m) mutate(fit_or(data, models[[m]]), model = m)) |>
    mutate(stratum = stratum, n = nrow(data), n_sets = n_distinct(data$match))
})

score_tab <- score_or |>
  mutate(OR_ci = sprintf("%.2f (%.2f, %.2f)", estimate, conf.low, conf.high),
         p     = if_else(p.value < 0.01, "<0.01", sprintf("%.2f", p.value)),
         N     = sprintf("%d (%d)", n, n_sets)) |>
  select(stratum, N, model, OR_ci, p) |>
  pivot_wider(names_from = model, values_from = c(OR_ci, p))

keys <- c("stratum", "N", "OR_ci_base", "p_base", "OR_ci_adjusted", "p_adjusted")
header <- data.frame(
  col_keys = keys,
  top      = c("Time to ALS diagnosis", "N participants (sets)", "Base model", "Base model", "Adjusted model", "Adjusted model"),
  bottom   = c("Time to ALS diagnosis", "N participants (sets)", "OR (95% CI)", "p-value", "OR (95% CI)", "p-value"))

table_ALS_score_simple <- flextable(score_tab, col_keys = keys) |>
  set_header_df(mapping = header, key = "col_keys") |>
  add_footer_lines(c(
    "1Conditional logistic regressions matched on birth year and sex. Adjusted models further account for smoking and body mass index.",
    sprintf("2Odds ratio for a one standard deviation increase in the ALS risk score (weighted sum of the standardized levels of the %d proteins/markers with p<0.05 in the main analysis; weights = log OR).", nrow(weights)),
    "3Predictors and weights were derived from the same data: apparent performance, likely optimistic.")) |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  merge_v(part = "header") |>
  align(align = "center", part = "all") |>
  align(j = "stratum", align = "left", part = "all") |>
  bold(j = "stratum", part = "body") |>
  flextable::font(fontname = "Calibri", part = "all") |>
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")
rm(fit_or, score_or, score_tab, keys, header)                                   


### 2. Plot LOESS : différence de score cas - témoins appariés vs temps avant diagnostic ----
plot_theme <- theme(axis.title = element_text(size = 16, color = "black", face = "bold"),
                    axis.text  = element_text(size = 16, color = "black", face = "bold"))

plot_loess <- bdd_score |>
  filter(!is.na(score)) |>
  group_by(match) |>
  summarise(diff_val  = score[als == 1] - mean(score[als == 0]),                # score standardisé : on trace une différence, pas un ratio
            follow_up = unique(follow_up[als == 1]),
            .groups = "drop") |>
  ggplot(aes(x = -follow_up / 12, y = diff_val)) +
  geom_point(alpha = 0.6, color = "grey30") +
  geom_smooth(method = "loess", formula = y ~ x, span = 0.75, color = "black", fill = "grey70") +
  labs(x = "Time to ALS diagnosis (years)",
       y = "Difference in ALS risk score\nbetween case and matched controls") +
  theme_lucid() +
  plot_theme


### 3. Courbes ROC (une par strate), avec seuil optimal (Youden) ----
roc_list <- map2(strata, strata_labels, \(data, lab) {
  r    <- pROC::roc(data$als, data$score, levels = c(0, 1), direction = "<", quiet = TRUE)   # cas = score plus élevé
  best <- pROC::coords(r, "best", best.method = "youden",
                       ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)[1, ]
  list(curve = pROC::coords(r, "all", ret = c("specificity", "sensitivity"), transpose = FALSE),
       label = sprintf("%s (n=%d)\nAUC = %.2f\nOptimal score cut-off: %.2f\n(sensitivity: %.2f and specificity: %.2f)",
                       lab, nrow(data), as.numeric(pROC::auc(r)), best$threshold, best$sensitivity, best$specificity))
})

roc_df <- imap_dfr(roc_list, \(x, nm) mutate(x$curve, fpr = 1 - specificity, label = x$label)) |>
  mutate(label = factor(label, levels = map_chr(roc_list, "label")))

plot_roc <- ggplot(roc_df, aes(x = fpr, y = sensitivity, linetype = label)) +
  geom_path(color = "black") +
  geom_abline(linetype = "dashed", color = "grey50") +
  scale_linetype_manual(values = c("solid", "dotdash", "dashed", "dotted")) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.25)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
  labs(x = "1 \u2013 Specificity", y = "Sensitivity") +
  guides(linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_lucid() +
  plot_theme +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 12, hjust = 0), legend.key.width = unit(1.5, "cm"))
rm(roc_list, roc_df, strata, bdd_score)                                         

### 4. Heatmap de corrélation entre les prédicteurs du score ----
# Nécessite (script als_risk_score_simple.R) : Z (z-scores winsorisés des prédicteurs) et weights

cor_method <- "pearson"                                                         # "spearman" pour une version robuste aux outliers

cm <- cor(Z, use = "pairwise.complete.obs", method = cor_method)
dimnames(cm) <- list(weights$explanatory, weights$explanatory)                  # noms courts (IL32, NEFL, ...)

ord <- hclust(as.dist(1 - cm), method = "average")$order                        # regroupe les protéines les plus corrélées
cm  <- cm[ord, ord]

heat_df <- as.data.frame(as.table(cm)) |>
  setNames(c("x", "y", "r")) |>
  mutate(x = factor(x, levels = rownames(cm)),
         y = factor(y, levels = rev(rownames(cm))),                             # diagonale en haut à gauche
         txt_color = if_else(abs(r) > 0.6, "white", "black"))

plot_heatmap <- ggplot(heat_df, aes(x = x, y = y, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", r), color = txt_color), size = 2.3) +
  scale_color_identity() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       limits = c(-1, 1), name = "Correlation") +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold", color = "black"),
        axis.text.y = element_text(face = "bold", color = "black"),
        panel.grid = element_blank())

ALS_score_simple <- list(table_ALS_score_simple = table_ALS_score_simple, 
                         plot_loess = plot_loess, 
                         plot_roc = plot_roc, 
                         plot_heatmap = plot_heatmap)
rm(cm, ord, heat_df, cor_method, Z, weights, score_model, p_thr, winsor, 
   table_ALS_score_simple, plot_loess, plot_roc, plot_heatmap)                  


## Figures : ALS risk score complexe : machine learning (tidymodels, test 1) ----
# Score = prédiction HORS-ÉCHANTILLON (out-of-fold) du glmnet du test 1, en log-odds, standardisée (1 SD).
# On réutilise les prédictions sauvegardées par tune_glmnet_t1 (save_pred = TRUE) : le code tidymodels n'est pas modifié.
# Sorties identiques à celles du score simple : table OR (clogit), plot LOESS, courbes ROC par strate.


# Fonctions 
# Strates de temps avant diagnostic (mêmes que la table S1 / la figure 1), pour un score donné
make_strata <- function(df, score) {
  d3 <- keep_cases(df, follow_up > 60)
  list(df,
       keep_cases(df, follow_up < 60),
       keep_cases(d3, follow_up <= q50(d3)),
       keep_cases(d3, follow_up >  q50(d3))) |>
    set_names(strata_labels) |>
    map(\(x) filter(x, !is.na(.data[[score]])))
}

# Table OR + plot LOESS + courbes ROC par strate, pour une colonne de score (même format que le score simple)
score_outputs <- function(df, score, label, footer) {
  strata <- make_strata(df, score)
  
  # Table : OR par SD de score (régression logistique conditionnelle)
  fit_or <- function(data, covars) {
    clogit(reformulate(c(score, covars, "strata(match)"), response = "als"), data = data) |>
      tidy(exponentiate = TRUE, conf.int = TRUE) |>
      filter(term == score)
  }
  score_or <- imap_dfr(strata, \(data, stratum) {
    map_dfr(c("base", "adjusted"), \(m) mutate(fit_or(data, models[[m]]), model = m)) |>
      mutate(stratum = stratum, n = nrow(data), n_sets = n_distinct(data$match))
  })
  
  score_tab <- score_or |>
    filter(model == "adjusted") |>                                              # modèle ajusté seul (le modèle de base reste dans score_or)
    mutate(OR_ci = sprintf("%.2f (%.2f, %.2f)", estimate, conf.low, conf.high),
           p     = if_else(p.value < 0.01, "<0.01", sprintf("%.2f", p.value)),
           N     = sprintf("%d (%d)", n, n_sets)) |>
    select(stratum, N, OR_ci, p)
  
  keys   <- c("stratum", "N", "OR_ci", "p")
  header <- data.frame(
    col_keys = keys,
    top      = c("Time to ALS diagnosis", "N participants (sets)", "Adjusted model", "Adjusted model"),
    bottom   = c("Time to ALS diagnosis", "N participants (sets)", "OR (95% CI)", "p-value"))
  
  table <- flextable(score_tab, col_keys = keys) |>
    set_header_df(mapping = header, key = "col_keys") |>
    add_footer_lines(footer) |>
    theme_vanilla() |>
    merge_h(part = "header") |>
    merge_v(part = "header") |>
    align(align = "center", part = "all") |>
    align(j = "stratum", align = "left", part = "all") |>
    bold(j = "stratum", part = "body") |>
    flextable::font(fontname = "Calibri", part = "all") |>
    fontsize(size = 10, part = "all") |>
    padding(padding.top = 0, padding.bottom = 0, part = "all")
  
  # LOESS : différence de score cas - moyenne des témoins du set, selon le temps avant diagnostic
  plot_loess <- df |>
    filter(!is.na(.data[[score]])) |>
    group_by(match) |>
    summarise(diff_val  = .data[[score]][als == 1] - mean(.data[[score]][als == 0]),
              follow_up = unique(follow_up[als == 1]),
              .groups = "drop") |>
    ggplot(aes(x = -follow_up / 12, y = diff_val)) +
    geom_point(alpha = 0.6, color = "grey30") +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.75, color = "black", fill = "grey70") +
    labs(x = "Time to ALS diagnosis (years)",
         y = sprintf("Difference in %s\nbetween case and matched controls", label)) +
    theme_lucid() +
    plot_theme
  
  # ROC par strate, avec seuil optimal (Youden)
  roc_list <- map2(strata, strata_labels, \(data, lab) {
    r    <- pROC::roc(data$als, data[[score]], levels = c(0, 1), direction = "<", quiet = TRUE)
    best <- pROC::coords(r, "best", best.method = "youden",
                         ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)[1, ]
    list(curve = pROC::coords(r, "all", ret = c("specificity", "sensitivity"), transpose = FALSE),
         label = sprintf("%s (n=%d)\nAUC = %.2f\nOptimal score cut-off: %.2f\n(sensitivity: %.2f and specificity: %.2f)",
                         lab, nrow(data), as.numeric(pROC::auc(r)), best$threshold, best$sensitivity, best$specificity))
  })
  roc_df <- imap_dfr(roc_list, \(x, nm) mutate(x$curve, fpr = 1 - specificity, label = x$label)) |>
    mutate(label = factor(label, levels = map_chr(roc_list, "label")))
  
  plot_roc <- ggplot(roc_df, aes(x = fpr, y = sensitivity, linetype = label)) +
    geom_path(color = "black") +
    geom_abline(linetype = "dashed", color = "grey50") +
    scale_linetype_manual(values = c("solid", "dotdash", "dashed", "dotted")) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.25)) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
    labs(x = "1 \u2013 Specificity", y = "Sensitivity") +
    guides(linetype = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_lucid() +
    plot_theme +
    theme(legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 12, hjust = 0), legend.key.width = unit(1.5, "cm"))
  
  list(table = table, loess = plot_loess, roc = plot_roc, or = score_or)
}


# Score ML hors-échantillon
res_ml <- results_proteomic_ALS_occurrence_tidymodels$test_1
oof <- tune::collect_predictions(res_ml$tune_glmnet_t1, parameters = res_ml$best_glmnet_t1)   # meilleurs hyperparamètres

# Contrôles : 1 prédiction par participant, alignement avec bdd_danish (data_t1 = bdd_danish sans filtre -> .row = n° de ligne)
stopifnot(!anyDuplicated(oof$.row), nrow(oof) == nrow(bdd_danish))
stopifnot(all(as.character(oof$als) == if_else(bdd_danish$als[oof$.row] == 1, "case", "control")))

bdd_ml <- bdd_danish |>
  mutate(.row = row_number()) |>
  left_join(transmute(oof, .row, p_case = .pred_case), by = ".row") |>
  mutate(score_ml = as.numeric(scale(qlogis(pmin(pmax(p_case, 1e-6), 1 - 1e-6)))))   # log-odds d'être un cas, standardisés (1 SD)
stopifnot(!anyNA(bdd_ml$score_ml))


# Sorties : table OR, LOESS, ROC par strate
ALS_score_complex <- score_outputs(
  bdd_ml, "score_ml", "machine-learning risk score",
  footer = c("1Conditional logistic regressions matched on birth year and sex, and adjusted for smoking and body mass index.",
             "2Odds ratio for a one standard deviation increase in the machine-learning score (out-of-fold log-odds of ALS from the penalized logistic regression, standardized in all participants).",
             "3Out-of-fold predictions: each participant's score comes from a model trained without his/her matched set (10-fold cross-validation grouped by set); hyperparameters were tuned on the same folds."))


## ALS risk score ML : AUC conditionnelle (respecte le matching cas - témoins), pour le texte (pas de figure) ----
# Le ROC habituel (pROC) compare tout cas à tout témoin de l'étude : il ignore l'appariement.
# Ici, chaque cas est comparé à SES propres témoins :
#   FPF du cas = proportion de ses témoins dont le score dépasse le sien (ex-aequo comptés 1/2)
#   ROC apparié(t) = proportion de cas dont la FPF est <= t (sensibilité à t)
# Avec 2 témoins par cas, la FPF ne prend que 3 valeurs (0, 0.5, 1) : la courbe est un escalier à 3 niveaux.
# Son aire est exactement l'AUC conditionnelle (cas contre ses témoins) ; IC à 95 % par bootstrap sur les SETS.
# Pas de seuil optimal : un seuil dépend de la moyenne du set, inconnue pour un nouvel individu.
matched_placement <- function(df, score) {
  df |>
    filter(!is.na(.data[[score]])) |>
    group_by(match) |>
    summarise(fpf = mean((.data[[score]][als == 0] > .data[[score]][als == 1]) +
                           0.5 * (.data[[score]][als == 0] == .data[[score]][als == 1])),
              .groups = "drop")
}

matched_roc_outputs <- function(df, score) {
  set.seed(1996)
  res <- imap(make_strata(df, score), \(d, lab) {
    fpf <- matched_placement(d, score)$fpf
    a   <- 1 - fpf                                                              # AUC de chaque set
    ci  <- unname(quantile(replicate(2000, mean(sample(a, replace = TRUE))), c(0.025, 0.975)))
    ts  <- sort(unique(c(0, fpf, 1)))
    list(curve = tibble(x = c(0, ts), y = c(0, map_dbl(ts, \(u) mean(fpf <= u)))),
         label = sprintf("%s (%d matched sets)\nConditional AUC = %.2f (95%% CI %.2f to %.2f)",
                         lab, length(fpf), mean(a), ci[1], ci[2]),
         auc   = tibble(stratum = lab, n_sets = length(fpf), AUC = mean(a), lo = ci[1], hi = ci[2]))
  })
  
  roc_df <- imap_dfr(res, \(r, nm) mutate(r$curve, label = r$label)) |>
    mutate(label = factor(label, levels = map_chr(res, "label")))
  
  plot_roc <- ggplot(roc_df, aes(x = x, y = y, linetype = label)) +
    geom_step(direction = "hv", color = "black") +
    geom_abline(linetype = "dashed", color = "grey50") +
    scale_linetype_manual(values = c("solid", "dotdash", "dashed", "dotted")) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.25)) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
    labs(x = "1 \u2013 Specificity (each case vs. its matched controls)", y = "Sensitivity") +
    guides(linetype = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_lucid() +
    plot_theme +
    theme(legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 12, hjust = 0), legend.key.width = unit(1.5, "cm"))
  
  list(roc = plot_roc, auc = map_dfr(res, "auc"))                               # $auc : AUC conditionnelle et IC par strate
}

ALS_score_matched <- matched_roc_outputs(bdd_ml, "score_ml")

auc_tab <- ALS_score_matched$auc |>
  transmute(stratum, AUC_ci = sprintf("%.2f (%.2f, %.2f)", AUC, lo, hi))

ALS_score_complex$table <- ALS_score_complex$or |>
  filter(model == "adjusted") |>
  mutate(OR_ci = sprintf("%.2f (%.2f, %.2f)", estimate, conf.low, conf.high),
         p     = if_else(p.value < 0.01, "<0.01", sprintf("%.2f", p.value)),
         N     = sprintf("%d (%d)", n, n_sets)) |>
  select(stratum, N, OR_ci, p) |>
  left_join(auc_tab, by = "stratum")

keys   <- c("stratum", "N", "OR_ci", "p", "AUC_ci")
header <- data.frame(col_keys = keys,
                     top    = c("Time to ALS diagnosis", "N participants (sets)", "Adjusted model", "Adjusted model", "Conditional AUC"),
                     bottom = c("Time to ALS diagnosis", "N participants (sets)", "OR (95% CI)", "p-value", "AUC (95% CI)"))

ALS_score_complex$table <- flextable(ALS_score_complex$table, col_keys = keys) |>
  set_header_df(mapping = header, key = "col_keys") |>
  add_footer_lines(c(
    "1Conditional logistic regressions matched on birth year and sex, and adjusted for smoking and body mass index.",
    "2Odds ratio for a one standard deviation increase in the machine-learning score (out-of-fold log-odds of ALS, standardized in all participants).",
    "3Out-of-fold predictions: each participant's score comes from a model trained without his/her matched set (10-fold cross-validation grouped by set); hyperparameters were tuned on the same folds.",
    "4Conditional AUC: probability that a case has a higher score than his or her matched controls (ties counted 1/2), averaged over matched sets; 95% CI by bootstrap over matched sets. It differs from the mean cross-validated AUC in Figure 3 (0.61).")) |>
  theme_vanilla() |> merge_h(part = "header") |> merge_v(part = "header") |>
  align(align = "center", part = "all") |> align(j = "stratum", align = "left", part = "all") |>
  bold(j = "stratum", part = "body") |>
  flextable::font(fontname = "Calibri", part = "all") |> fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")


rm(make_strata, score_outputs, matched_placement, matched_roc_outputs, res_ml, oof, bdd_ml,
   keep_cases, q50, strata_labels, plot_theme, models, auc_tab)                       


## Figures: Biological network option 1 : interactions STRING + enrichissement fonctionnel GO ----

# Analyse principale : protéines significatives de l'analyse principale (modèle ajusté, p < 0.05), EVs exclus.
# Analyse de sensibilité : protéines retenues par l'elastic net (test 1 tidymodels).
# UNIVERS (fond) = TOUTES les protéines mesurées (3 panels), pas le génome entier : sinon les panels, déjà riches
# en protéines immunitaires, donneraient un enrichissement "immunité" artificiel.
# Exploratoire : peu de protéines en entrée -> peu de puissance, à présenter comme génération d'hypothèses.
#
# Paquets : clusterProfiler, org.Hs.eg.db (Bioconductor) ; igraph, ggraph, httr, readr. Accès internet requis (API STRING).
# Nécessite : main_results, proteomic, EVs_log10, results_proteomic_ALS_occurrence_tidymodels.


# Paramètres 
string_score <- 400      # confiance minimale STRING (400 = moyenne, 700 = élevée)
n_perm       <- 10000    # permutations du test de connectivité
n_terms      <- 12       # nombre maximal de termes GO affichés


### 1. Univers : protéines mesurées, symboles -> Entrez ----
fix_sym      <- \(x) dplyr::if_else(x == "NT_proBNP", "NPPB", x)                             # nom Olink non standard -> symbole HGNC
sym_of       <- \(x) fix_sym(str_remove(x, "^(proteomic_immun_res_|proteomic_metabolism_|proteomic_neuro_explo_)"))
universe_sym <- unique(sym_of(setdiff(proteomic, EVs_log10)))                   # protéines seules, sans doublon entre panels

map_symbols <- function(sym) {                                                  # SYMBOL puis, à défaut, ALIAS (anciens noms)
  db   <- org.Hs.eg.db::org.Hs.eg.db
  a    <- suppressMessages(clusterProfiler::bitr(sym, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = db))
  rest <- setdiff(sym, a$SYMBOL)
  b    <- if (length(rest) > 0) suppressMessages(tryCatch(
    clusterProfiler::bitr(rest, fromType = "ALIAS", toType = "ENTREZID", OrgDb = db), error = \(e) NULL))
  bind_rows(a, if (!is.null(b)) rename(b, SYMBOL = ALIAS)) |>
    distinct(SYMBOL, .keep_all = TRUE)
}
ids_entrez <- map_symbols(universe_sym)
message("Protéines non mappées vers Entrez : ", paste(setdiff(universe_sym, ids_entrez$SYMBOL), collapse = ", "))


### 2. Interactions STRING entre toutes les protéines mesurées (API) ----
string_post <- function(endpoint, ...) {
  r <- httr::POST(paste0("https://string-db.org/api/tsv/", endpoint),
                  body = list(..., species = 9606, caller_identity = "als_proteomics"), encode = "form")
  httr::stop_for_status(r)
  readr::read_tsv(I(httr::content(r, "text", encoding = "UTF-8")), show_col_types = FALSE)
}

ids_string <- string_post("get_string_ids", identifiers = paste(universe_sym, collapse = "\r"), limit = 1)
message("Colonnes renvoyées par STRING (get_string_ids) : ", paste(names(ids_string), collapse = ", "))

# Symbole soumis pour chaque identifiant STRING : le nom de la colonne varie selon la version de l'API
query_sym <- if ("queryItem" %in% names(ids_string)) {
  ids_string$queryItem
} else if ("queryIndex" %in% names(ids_string)) {
  local({
    cand <- list(universe_sym[as.integer(ids_string$queryIndex)],
                 universe_sym[as.integer(ids_string$queryIndex) + 1])
    cand[[which.max(map_dbl(cand, \(q) mean(q == ids_string$preferredName, na.rm = TRUE)))]]
  })                           # base 1 chez vous, base 0 dans d'autres versions : le décalage est détecté
} else {
  ids_string$preferredName
}
# Garde-fou : le symbole retrouvé doit presque toujours coïncider avec le nom officiel renvoyé par STRING
stopifnot(mean(query_sym == ids_string$preferredName, na.rm = TRUE) > 0.8)
net_string <- string_post("network", identifiers = paste(ids_string$stringId, collapse = "\r"),
                          required_score = string_score)

edges_all <- net_string |>
  transmute(a = query_sym[match(stringId_A, ids_string$stringId)],              # retour aux symboles d'origine
            b = query_sym[match(stringId_B, ids_string$stringId)],
            score) |>
  filter(!is.na(a), !is.na(b), a != b) |>
  mutate(a2 = pmin(a, b), b2 = pmax(a, b)) |>                                   # une seule fois chaque paire
  distinct(a2, b2, .keep_all = TRUE) |>
  transmute(a = a2, b = b2, score)


### 3. Fonction : réseau + enrichissement GO pour un ensemble de protéines ----
# nodes    : tibble(symbol, direction, panel) ; dir_cols : couleurs nommées par valeur de `direction`
# Éléments d'un terme GO redondants (chevauchement de gènes > 50 %) : on garde le plus significatif.
dedupe_terms <- function(df, max_jaccard = 0.5) {
  genes <- strsplit(df$geneID, "/")
  keep  <- logical(nrow(df))
  for (i in seq_len(nrow(df))) {
    kept <- which(keep)
    keep[i] <- all(map_lgl(kept, \(j) length(intersect(genes[[i]], genes[[j]])) /
                             length(union(genes[[i]], genes[[j]])) < max_jaccard))
  }
  df[keep, ]
}

net_ora <- function(nodes, dir_cols) {
  sym <- nodes$symbol
  
  # Connectivité : arêtes STRING entre les protéines retenues, comparées à des sets de même taille tirés dans le panel
  edges <- edges_all |> filter(a %in% sym, b %in% sym)
  perm  <- replicate(n_perm, {
    s <- sample(universe_sym, length(sym))
    sum(edges_all$a %in% s & edges_all$b %in% s)
  })
  stats <- tibble(n_proteins = length(sym), n_edges = nrow(edges), expected_edges = mean(perm),
                  p_connectivity = (1 + sum(perm >= nrow(edges))) / (1 + n_perm))
  
  # Réseau
  g <- igraph::graph_from_data_frame(dplyr::select(edges, from = a, to = b, score), directed = FALSE, vertices = nodes)
  set.seed(1996)
  p_net <- ggraph(g, layout = "fr") +
    geom_edge_link(aes(width = score), colour = "grey60", alpha = 0.6, show.legend = FALSE) +
    scale_edge_width(range = c(0.3, 1.6)) +
    geom_node_point(aes(fill = direction, shape = panel), size = 6, colour = "black") +
    geom_node_text(aes(label = name), repel = TRUE, size = 3.5, fontface = "bold",
                   nudge_y = -0.2, box.padding = 0.5, max.overlaps = Inf) +      # [fix S3] étiquettes décalées sous les nœuds
    scale_fill_manual(values = dir_cols, name = NULL) +
    scale_shape_manual(values = c("Immune response" = 21, "Metabolism" = 22, "Neuro-exploratory" = 24), name = "Panel") +
    guides(fill  = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 21, size = 5)),    # [fix S3] deux légendes,
           shape = guide_legend(order = 2, nrow = 1)) +                                              #         une par ligne
    labs(title = "Protein-protein interaction network (STRING)",
         subtitle = str_wrap(sprintf("%d interactions among %d proteins (%.1f expected in the panel; permutation p = %s)",
                                     stats$n_edges, stats$n_proteins, stats$expected_edges,
                                     if_else(stats$p_connectivity < 0.001, "<0.001", sprintf("%.3f", stats$p_connectivity))),
                             width = 70)) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(color = "gray40", size = 9),
          legend.position = "bottom", legend.box = "vertical",                   # [fix S3]
          legend.margin = ggplot2::margin(0, 0, 0, 0))
  
  # Enrichissement GO (processus biologiques), univers = protéines mesurées
  genes  <- unique(na.omit(ids_entrez$ENTREZID[match(sym, ids_entrez$SYMBOL)]))
  ora    <- clusterProfiler::enrichGO(gene = genes, universe = ids_entrez$ENTREZID,
                                      OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                                      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                                      minGSSize = 3, maxGSSize = 300, readable = TRUE)
  tested <- if (is.null(ora)) tibble() else as_tibble(ora@result)
  
  sig_terms <- if (nrow(tested) > 0) {
    tested |>
      filter(pvalue < 0.05, Count >= 2) |>                                      # p brute < 0.05 et au moins 2 protéines
      arrange(pvalue) |>
      mutate(GeneRatioNum = map_dbl(strsplit(GeneRatio, "/"), \(x) as.numeric(x[1]) / as.numeric(x[2])))
  } else tibble()
  terms <- if (nrow(sig_terms) > 0) slice_head(dedupe_terms(sig_terms), n = n_terms) else tibble()
  
  p_dot <- if (nrow(terms) > 0) {
    terms |>
      mutate(Description = fct_reorder(str_wrap(Description, 45), GeneRatioNum)) |>
      ggplot(aes(x = GeneRatioNum, y = Description, size = Count, colour = p.adjust)) +
      geom_point() +
      scale_colour_gradient(low = "firebrick", high = "steelblue", limits = c(0, 1), name = "BH-adjusted\np-value") +
      scale_size_continuous(range = c(3, 8), name = "Proteins") +
      labs(x = "Gene ratio", y = NULL,
           title = "GO biological process enrichment",
           subtitle = str_wrap(sprintf("%d of %d tested terms with p<0.05 (>=2 proteins); %d with BH-adjusted p<0.05",   # [fix S3] sous-titre sur 2 lignes
                                       nrow(sig_terms), nrow(tested), sum(tested$p.adjust < 0.05)), width = 60)) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", size = 12),
            plot.subtitle = element_text(color = "gray40", size = 9),
            axis.text.y = element_text(face = "bold", color = "black"))
  } else {
    ggplot() +
      annotate("text", x = 0, y = 0, label = "No GO term with p < 0.05\n(>= 2 proteins)", size = 5) +
      labs(title = "GO biological process enrichment") +
      theme_void() +
      theme(plot.title = element_text(face = "bold", size = 12))
  }
  
  list(network = p_net, dotplot = p_dot, terms = sig_terms, stats = stats, edges = edges)
}


### 4. Entrées : analyse principale + sensibilité elastic net ----
nodes_main <- main_results |>
  filter(analysis == "main", model == "adjusted", term == "Continuous",
         protein_group != "Extracellular Vesicles", p_value_raw < 0.05) |>
  transmute(symbol = fix_sym(explanatory), direction = if_else(OR_raw > 1, "OR > 1", "OR < 1"), panel = protein_group) |>
  distinct(symbol, .keep_all = TRUE)

nodes_enet <- results_proteomic_ALS_occurrence_tidymodels$test_1$glmnet_t1_result$coefs_protein |>
  filter(str_starts(Feature, "proteomic_")) |>                                  # protéines seules (sans covariables)
  transmute(symbol    = sym_of(Feature),
            direction = if_else(coefficient > 0, "Positive coefficient", "Negative coefficient"),
            panel     = case_when(str_detect(Feature, "immun_res")  ~ "Immune response",
                                  str_detect(Feature, "metabolism") ~ "Metabolism",
                                  str_detect(Feature, "neuro_explo") ~ "Neuro-exploratory")) |>
  distinct(symbol, .keep_all = TRUE)

set.seed(1996)
network_string_GE_main <- net_ora(nodes_main, c("OR > 1" = "firebrick", "OR < 1" = "steelblue"))
network_string_GE_sens <- net_ora(nodes_enet, c("Positive coefficient" = "firebrick", "Negative coefficient" = "steelblue"))

ALS_network_string_GE <- list(main = network_string_GE_main, 
                              sensitivity = network_string_GE_sens,
                              universe_unmapped = setdiff(universe_sym, ids_entrez$SYMBOL))   # $stats, $terms, $edges, $network, $dotplot


## Figures : Biological network option 2 : GSEA (gseGO) : toutes les protéines classées selon leur association avec le risque de SLA ----

# Principe : pas de seuil de p. Toutes les protéines mesurées (EVs exclus) sont classées par une statistique de
# l'analyse principale (modèle ajusté) ; GSEA teste si les protéines d'un processus GO sont plutôt en haut
# (associées à un risque plus élevé, NES > 0) ou en bas (risque plus faible, NES < 0) du classement.
# Le fond est automatiquement le classement lui-même, donc les protéines mesurées : pas de biais lié aux panels.
# Plus puissant que l'ORA quand chaque signal est faible, mais exploratoire (mêmes données que l'analyse principale).
#
# Paquets : clusterProfiler, org.Hs.eg.db, enrichplot (installé avec clusterProfiler). Pas d'accès internet requis.
# Nécessite : main_results (colonnes OR_raw, lower_CI, upper_CI).

# Paramètres 
rank_metric  <- "z"      # "z" = log(OR) / erreur-standard (recommandé) ; "logOR" = log(OR) seul
n_perm_gsea  <- 10000    # permutations (algorithme fgsea)
n_terms_gsea <- 12       # nombre maximal de termes affichés


### 1. Symboles -> Entrez (même logique que la figure S3) ----
fix_sym <- \(x) dplyr::if_else(x == "NT_proBNP", "NPPB", x)                     # nom Olink non standard -> symbole HGNC

map_symbols <- function(sym) {                                                  # SYMBOL puis, à défaut, ALIAS (anciens noms)
  db   <- org.Hs.eg.db::org.Hs.eg.db
  a    <- suppressMessages(clusterProfiler::bitr(sym, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = db))
  rest <- setdiff(sym, a$SYMBOL)
  b    <- if (length(rest) > 0) suppressMessages(tryCatch(
    clusterProfiler::bitr(rest, fromType = "ALIAS", toType = "ENTREZID", OrgDb = db), error = \(e) NULL))
  bind_rows(a, if (!is.null(b)) dplyr::rename(b, SYMBOL = ALIAS)) |>
    distinct(SYMBOL, .keep_all = TRUE)
}

prot_sym <- main_results |>
  filter(protein_group != "Extracellular Vesicles") |>
  pull(explanatory) |> fix_sym() |> unique()
ids_entrez <- suppressWarnings(map_symbols(prot_sym))
message("Protéines non mappées vers Entrez : ", paste(setdiff(prot_sym, ids_entrez$SYMBOL), collapse = ", "))


### 2. Fonction : GSEA pour une analyse de main_results ----
# Termes GO redondants : on garde le plus significatif quand les "leading edge" se chevauchent à plus de 50 %.
dedupe_leading_edge <- function(df, max_jaccard = 0.5) {
  genes <- strsplit(df$core_enrichment, "/")
  keep  <- logical(nrow(df))
  for (i in seq_len(nrow(df))) {
    kept <- which(keep)
    keep[i] <- all(map_lgl(kept, \(j) length(intersect(genes[[i]], genes[[j]])) /
                             length(union(genes[[i]], genes[[j]])) < max_jaccard))
  }
  df[keep, ]
}

run_gsea <- function(analysis_name, label) {
  # Classement : une statistique par protéine (une seule ligne par gène)
  rk <- main_results |>
    filter(analysis == analysis_name, model == "adjusted", term == "Continuous",
           protein_group != "Extracellular Vesicles") |>
    transmute(symbol = fix_sym(explanatory),
              stat = if (rank_metric == "z") log(OR_raw) / ((log(upper_CI) - log(lower_CI)) / (2 * qnorm(0.975)))
              else log(OR_raw)) |>
    filter(is.finite(stat)) |>
    group_by(symbol) |> slice_max(abs(stat), n = 1, with_ties = FALSE) |> ungroup() |>    # doublon entre panels : on garde le plus fort
    inner_join(ids_entrez, by = c(symbol = "SYMBOL")) |>
    distinct(ENTREZID, .keep_all = TRUE)
  geneList <- sort(setNames(rk$stat, rk$ENTREZID), decreasing = TRUE)
  
  set.seed(1996)
  gse <- clusterProfiler::gseGO(geneList = geneList, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID",
                                ont = "BP", minGSSize = 5, maxGSSize = 200,
                                pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0,
                                nPermSimple = n_perm_gsea,                     # (enlever cet argument si votre version de clusterProfiler ne le connaît pas)
                                seed = TRUE, verbose = FALSE)
  gse_r  <- tryCatch(clusterProfiler::setReadable(gse, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID"),
                     error = \(e) gse)                                          # leading edge en symboles
  tested <- as_tibble(gse_r@result)
  
  sig <- if (nrow(tested) > 0) arrange(filter(tested, pvalue < 0.05), pvalue) else tibble()
  terms <- if (nrow(sig) > 0) slice_head(dedupe_leading_edge(sig), n = n_terms_gsea) else tibble()
  
  p_dot <- if (nrow(terms) > 0) {
    terms |>
      mutate(Description = fct_reorder(str_wrap(Description, 45), NES)) |>
      ggplot(aes(x = NES, y = Description, size = setSize, colour = p.adjust)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_point() +
      scale_colour_gradient(low = "firebrick", high = "steelblue", limits = c(0, 1), name = "BH-adjusted\np-value") +
      scale_size_continuous(range = c(3, 8), name = "Proteins\nin set") +
      labs(x = "Normalized enrichment score\n(negative: lower OR | positive: higher OR)", y = NULL,
           title = sprintf("GSEA - GO biological process (%s)", label),
           subtitle = str_wrap(sprintf("%d of %d tested terms with p<0.05 (%.1f%%; 5%% expected by chance); %d with BH-adjusted p<0.05",   # [fix S3] sous-titre sur plusieurs lignes
                                       nrow(sig), nrow(tested), 100 * nrow(sig) / nrow(tested), sum(tested$p.adjust < 0.05)),
                               width = 60)) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", size = 12),
            plot.subtitle = element_text(color = "gray40", size = 9),
            axis.text.y = element_text(face = "bold", color = "black"))
  } else {
    ggplot() +
      annotate("text", x = 0, y = 0, label = "No GO term with p < 0.05", size = 5) +
      labs(title = sprintf("GSEA - GO biological process (%s)", label)) +
      theme_void() +
      theme(plot.title = element_text(face = "bold", size = 12))
  }
  
  list(dotplot = p_dot, terms = sig, n_ranked = length(geneList), n_tested = nrow(tested), gse = gse_r)
}


### 3. Analyse principale + sensibilité (sets avec outliers retirés, par prédicteur) ----
GSEA_main <- run_gsea("main",         "main analysis")
GSEA_sens <- run_gsea("main_outlier", "outliers excluded")

ALS_network_GSEA <- list(main = GSEA_main, sensitivity_outliers = GSEA_sens,
                         unmapped = setdiff(prot_sym, ids_entrez$SYMBOL))           # $terms (table), $gse (objet complet : enrichplot::gseaplot2)

rm(rank_metric, n_perm_gsea, n_terms_gsea, fix_sym, map_symbols, prot_sym, ids_entrez,
   dedupe_leading_edge, run_gsea, GSEA_main, GSEA_sens)   

## Interaction protéine x spline(temps avant diagnostic) ----
#
# Pour chaque prédicteur (sets avec valeur manquante retirés, protéine standardisée sur les sets restants, comme
# dans l'analyse principale) :
#     modèle nul    : clogit(als ~ x            [+ covariables] + strata(match))
#     modèle spline : clogit(als ~ x + x:t1 + x:t2 [+ covariables] + strata(match))
# où t1, t2 = base de spline naturelle (df = 2) du temps avant diagnostic (follow_up_no_na_y).
# Le temps étant identique pour un cas et ses témoins, son effet principal disparaît de la vraisemblance
# conditionnelle : seules les interactions x:t1 et x:t2 sont estimables (= coefficient dépendant du temps).
#
# Test : rapport de vraisemblance à 2 ddl (modèle spline vs nul) ; test de Wald à 2 ddl en complément ;
# FDR (BH) par modèle x analyse x (protéines vs EVs). OR(t) = exp(b0 + b1*t1(t) + b2*t2(t)).
# Sorties : tableau des meilleurs résultats, histogramme des p-values, courbes OR(t), fenêtres glissantes de 10 ans.
#
# EXPLORATOIRE : 166 sets -> peu de puissance pour un test d'interaction ; un résultat non significatif
# ne prouve pas l'absence de variation dans le temps.


# Paramètres 
outlier_k    <- 4                                   # identique au script principal
models       <- list(base = NULL, adjusted = c("smoking_2cat_i", "bmi"))
time_var     <- "follow_up_no_na_y"                 # temps avant diagnostic, en années
spline_df    <- 2                                   # degrés de liberté de la spline naturelle
eval_times   <- c(5, 10, 15, 20)                    # temps (années avant diagnostic) où l'OR est rapporté dans le tableau
p_show       <- 0.05                                # on trace TOUS les prédicteurs avec P (LRT) < p_show (+ NEFL)
win_width    <- 10                                  # fenêtres glissantes : largeur (années)
win_step     <- 1                                   #                       pas (années)
win_min_sets <- 30                                  #                       nombre minimal de sets par fenêtre

proteomic <- unique(c(proteomic, EVs_log10))        # protéines + EVs (sans doubler si déjà fusionnés)

clean_name <- function(x) {
  x |>
    str_remove("_log10$") |>
    str_remove("^(proteomic_immun_res_|proteomic_metabolism_|proteomic_neuro_explo_|ev_)")
}
group_of <- \(x) case_when(str_detect(x, "proteomic_immun_res") ~ "Immune response",
                           str_detect(x, "proteomic_metabolism") ~ "Metabolism",
                           str_detect(x, "proteomic_neuro_explo") ~ "Neuro-exploratory",
                           str_detect(x, "ev_") ~ "Extracellular Vesicles")
fmt_p <- \(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))


# 1. Données et base de spline 
# Contrôles : le temps est défini pour tous et identique au sein de chaque set
stopifnot(!anyNA(bdd_danish[[time_var]]),
          all(tapply(bdd_danish[[time_var]], bdd_danish$match, \(x) length(unique(x))) == 1))

t_set <- bdd_danish |>                                                           # un temps par set
  group_by(match) |>
  summarise(time = as.numeric(first(.data[[time_var]])), .groups = "drop")

ns_basis <- splines::ns(t_set$time, df = spline_df)                              # noeuds fixés sur la distribution des sets
t_grid   <- seq(min(t_set$time), max(t_set$time), length.out = 100)              # pas d'extrapolation hors des données

# Même préparation que dans l'analyse principale : sets avec valeur manquante/non finie retirés, puis standardisation ;
# si outlier = TRUE, retrait en plus des sets contenant un outlier (|z| > outlier_k)
prep_data <- function(data, var, outlier = FALSE, k = outlier_k) {
  na_sets <- unique(data$match[!is.finite(data[[var]])])
  data <- filter(data, !match %in% na_sets)
  data$x_sd <- as.numeric(scale(data[[var]]))
  out_sets <- if (outlier) unique(data$match[abs(data$x_sd) > k])
  list(data = filter(data, !match %in% out_sets), na_sets = na_sets, out_sets = out_sets)
}


# 2. Ajustement : un prédicteur, un modèle, avec ou sans outliers 
fit_tv <- function(var, model, outlier = FALSE) {
  d  <- prep_data(bdd_danish, var, outlier)$data
  tb <- predict(ns_basis, newx = as.numeric(d[[time_var]]))                      # base de spline évaluée sur chaque participant
  d$xt1 <- d$x_sd * tb[, 1]
  d$xt2 <- d$x_sd * tb[, 2]
  
  covs <- models[[model]]
  f0 <- reformulate(c("x_sd", covs, "strata(match)"), response = "als")
  f1 <- reformulate(c("x_sd", "xt1", "xt2", covs, "strata(match)"), response = "als")
  
  tryCatch({
    m0 <- clogit(f0, data = d)
    m1 <- clogit(f1, data = d)
    nm <- c("x_sd", "xt1", "xt2")
    b  <- coef(m1)[nm]
    V  <- vcov(m1)[nm, nm]
    if (anyNA(b) || anyNA(V)) stop("coefficients non estimables")
    
    tibble(var = var, model = model, analysis = if (outlier) "outliers_excluded" else "all_sets",
           n_sets  = n_distinct(d$match),
           OR_main = exp(coef(m0)[["x_sd"]]),                                    # OR moyen (= analyse principale)
           p_lrt   = pchisq(2 * (m1$loglik[2] - m0$loglik[2]), df = spline_df, lower.tail = FALSE),
           p_wald  = pchisq(drop(t(b[-1]) %*% solve(V[-1, -1]) %*% b[-1]), df = spline_df, lower.tail = FALSE),
           b = list(b), V = list(V))
  }, error = function(e) { message("Echec : ", var, " / ", model, " / ", outlier, " : ", conditionMessage(e)); NULL })
}

grid   <- expand_grid(var = proteomic, model = names(models), outlier = c(FALSE, TRUE))
tv_raw <- pmap_dfr(grid, fit_tv)

tv_results <- tv_raw |>
  mutate(protein_group = group_of(var)) |>
  group_by(model, analysis, is_ev = str_detect(var, "^ev_")) |>
  mutate(p_lrt_fdr = p.adjust(p_lrt, method = "fdr")) |>                         # FDR par modèle x analyse x (protéines vs EVs)
  ungroup() |>
  select(-is_ev) |>
  mutate(explanatory = clean_name(var)) |>
  relocate(explanatory, protein_group, .after = var)
rm(grid)

# Résumé : y a-t-il plus de p < 0.05 que les 5 % attendus par hasard ?
tv_summary <- tv_results |>
  group_by(model, analysis) |>
  summarise(n_tested = n(), n_p05 = sum(p_lrt < 0.05), pct_p05 = round(100 * mean(p_lrt < 0.05), 1),
            n_fdr05 = sum(p_lrt_fdr < 0.05), .groups = "drop")

tv_primary <- filter(tv_results, model == "adjusted", analysis == "all_sets")    # analyse de référence


# 3. OR(t) : fonction et tableau des meilleurs résultats 
or_curve <- function(b, V, times) {
  tb <- predict(ns_basis, newx = times)
  X  <- cbind(1, tb[, 1], tb[, 2])
  lp <- as.numeric(X %*% b)
  se <- sqrt(rowSums((X %*% V) * X))
  tibble(time = times, OR = exp(lp), lo = exp(lp - qnorm(0.975) * se), hi = exp(lp + qnorm(0.975) * se))
}

top <- tv_primary |> arrange(p_lrt) |> slice_head(n = 15)
or_mat <- do.call(rbind, map2(top$b, top$V, \(bb, VV)
                              or_curve(bb, VV, eval_times) |> mutate(s = sprintf("%.2f (%.2f, %.2f)", OR, lo, hi)) |> pull(s)))
colnames(or_mat) <- paste0("OR_", eval_times)

top_tab <- bind_cols(select(top, -b, -V), as_tibble(or_mat)) |>
  mutate(p_lrt_txt = fmt_p(p_lrt), p_wald_txt = fmt_p(p_wald), p_fdr_txt = fmt_p(p_lrt_fdr))

keys <- c("protein_group", "explanatory", "p_lrt_txt", "p_wald_txt", "p_fdr_txt", colnames(or_mat))
header <- data.frame(
  col_keys = keys,
  top      = c("Protein group", "Pre-disease plasma proteins", "Time-varying effect", "Time-varying effect", "Time-varying effect",
               rep("OR (95% CI) per SD, by time before diagnosis", length(eval_times))),
  bottom   = c("Protein group", "Pre-disease plasma proteins", "P (LRT)", "P (Wald)", "FDR",
               paste(eval_times, "years")))

table_tv <- flextable(top_tab, col_keys = keys) |>
  set_header_df(mapping = header, key = "col_keys") |>
  add_footer_lines(c(
    "1Conditional logistic regressions matched on birth year and sex, adjusted for smoking and body mass index. Protein level x natural spline (2 df) of the time to ALS diagnosis.",
    "2P (LRT) and P (Wald): 2-degree-of-freedom tests of a time-varying effect; FDR: Benjamini-Hochberg across proteins (EVs analysed separately).",
    "3Exploratory analysis: 15 most significant proteins by nominal P-value; the OR is the risk associated with a one standard deviation increase in the protein level.")) |>
  theme_vanilla() |>
  merge_h(part = "header") |>
  merge_v(part = "header") |>
  align(align = "center", part = "all") |>
  align(j = c("protein_group", "explanatory"), align = "left", part = "all") |>
  bold(j = c("protein_group", "explanatory"), part = "body") |>
  flextable::font(fontname = "Calibri", part = "all") |>
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")
rm(or_mat, tv_raw, top_tab, top)


# 4. Graphiques 
# a) Distribution des p-values du test de variation dans le temps : plate si aucun effet n'est présent
plot_tv_pvalues <- ggplot(tv_primary, aes(x = p_lrt)) +
  geom_histogram(breaks = seq(0, 1, by = 0.05), fill = "grey60", colour = "white") +
  geom_hline(yintercept = nrow(tv_primary) * 0.05, linetype = "dashed") +
  labs(x = "P-value of the time-varying effect (LRT, 2 df)", y = "Number of predictors",
       title = "Distribution of P-values",
       subtitle = "Dashed line: expected count per bin if no predictor had a time-varying effect") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(color = "gray40", size = 9))

# b) Courbes OR(t) : les protéines les plus significatives + NEFL
show <- bind_rows(filter(tv_primary, p_lrt < p_show),                            # tous les prédicteurs nominalement significatifs
                  filter(tv_primary, explanatory == "NEFL")) |>                   # + NEFL (biomarqueur de référence) s'il n'y est pas déjà
  distinct(var, .keep_all = TRUE) |>
  mutate(label = fct_reorder(sprintf("%s (p-value = %s)", explanatory, fmt_p(p_lrt)), p_lrt))

n_sig <- sum(tv_primary$p_lrt < p_show)
fig_subtitle <- sprintf("%d of %d predictors have a nominal P < %s (about %.0f expected by chance)%s",
                        n_sig, nrow(tv_primary), p_show, nrow(tv_primary) * p_show,
                        if (any(show$explanatory == "NEFL" & show$p_lrt >= p_show)) "; NEFL shown in addition" else "")

curves <- show |>
  mutate(curve = map2(b, V, \(bb, VV) or_curve(bb, VV, t_grid))) |>
  select(label, curve) |>
  unnest(curve)

plot_tv_curves <- ggplot(curves, aes(x = -time, y = OR)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = 0.6) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_y_log10() +
  facet_wrap(vars(label), ncol = 3, scales = "free_y") +
  labs(x = "Time to ALS diagnosis (years)", y = "OR per SD (95% CI)") +                 # pas de titre ni de sous-titre : ils sont dans la légende
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(color = "gray40", size = 9),
        strip.text = element_text(face = "bold"))

# c) Fenêtres glissantes (largeur win_width, pas win_step) : clogit ajusté sur les sets dont le temps tombe dans la fenêtre
# Protéine standardisée une fois pour toutes (sets complets) : les OR sont comparables d'une fenêtre à l'autre.
window_or <- function(var) {
  d      <- prep_data(bdd_danish, var)$data
  starts <- seq(floor(min(t_set$time)), ceiling(max(t_set$time)) - win_width, by = win_step)
  map_dfr(starts, \(s) {
    dw <- filter(d, .data[[time_var]] >= s, .data[[time_var]] < s + win_width)
    n_sets <- n_distinct(dw$match)
    if (n_sets < win_min_sets) return(NULL)
    fit <- tryCatch(clogit(reformulate(c("x_sd", models$adjusted, "strata(match)"), response = "als"), data = dw),
                    error = \(e) NULL)
    if (is.null(fit)) return(NULL)
    broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) |>
      filter(term == "x_sd") |>
      transmute(center = s + win_width / 2, n_sets = n_sets, OR = estimate, lo = conf.low, hi = conf.high)
  })
}

windows <- show |>
  select(var, label) |>
  mutate(w = map(var, window_or)) |>
  select(label, w) |>
  unnest(w)

plot_tv_windows <- ggplot(windows, aes(x = -center, y = OR)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = 0.6) +
  geom_line(linewidth = 1) +
  geom_point(aes(size = n_sets)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_y_log10() +
  scale_size_continuous(range = c(1, 3), name = "Matched sets\nin window") +
  facet_wrap(vars(label), ncol = 3, scales = "free_y") +
  labs(x = sprintf("Centre of the %d-year window of time to ALS diagnosis (years)", win_width),
       y = "OR per SD (95% CI)",
       title = sprintf("%d-year sliding windows (%d-year steps)", win_width, win_step),
       subtitle = "Overlapping windows: points are not independent") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(color = "gray40", size = 9),
        strip.text = element_text(face = "bold"))


# 5. Regroupement 
tv_outputs <- list(results = select(tv_results, -b, -V),                         # un prédicteur x modèle x analyse par ligne
                   results_with_coefs = tv_results,                              # avec b et V (pour tracer OR(t) d'autres protéines avec or_curve())
                   summary = tv_summary,
                   table = table_tv,
                   plots = list(pvalues = plot_tv_pvalues, 
                                curves = plot_tv_curves, 
                                windows = plot_tv_windows),
                   windows = windows)

rm(curves, table_tv, tv_results, tv_summary, tv_primary, windows, show, t_set, ns_basis)

# Publication ----
## Table 1 ----
table_1 <- bdd_danish |>
  mutate(
    als = as.character(als),
    als = fct_recode(als, "Controls" = "0", "Cases" = "1"),
    als = fct_relevel(als, "Cases", "Controls"),
    follow_up = follow_up/12) |>
  select(
    als, birth_year, baseline_age, diagnosis_age, follow_up,  
    sex, marital_status_2cat, education_merged, alcohol, smoking_2cat, bmi) |>
  tbl_summary(by = als, 
              missing = 'no', 
              digits = list(birth_year ~ 0, 
                            baseline_age ~ 0, 
                            diagnosis_age ~ 0, 
                            follow_up ~ 0, 
                            bmi ~ 1)) |>
  bold_labels() |>
  add_p(include = -c('diagnosis_age', 'follow_up')) |>
  add_overall() |>
  add_n(statistic = "{N_miss} ({p_miss}%)", 
        col_label = "**N missing**") |>
  as_flex_table() |>
  flextable::font(fontname = "Calibri", part = "all") |> 
  fontsize(size = 10, part = "all") |>
  padding(padding.top = 0, padding.bottom = 0, part = "all")


get_res <- function(analyses, sfx = "") {
  main_results |>
    filter(term == "Continuous", model == "adjusted", analysis %in% paste0(analyses, sfx)) |>
    mutate(analysis = str_remove(analysis, "_outlier$"))
}

fig1_analyses <- c("main", "sensi_2", "sensi_3_4", "sensi_3_5")


## Figure 1 - Main analysis (volcano plot global et stratifié sur le temps avant diagnostic) ----
strip_lab <- function(title, n) {
  sprintf("<b>%s</b><br><span style='font-size:9pt; color:grey40;'>Conditional logistic regressions (N=%d)<br>Matched on birth year and sex and adjusted on BMI and smoking status</span>",
          title, n)
}
fig1_labels <- c(
  main      = strip_lab("All cases and controls", n_analysis[["main"]]),
  sensi_2   = strip_lab("Years to ALS diagnostic < 5 years", n_analysis[["sensi_2"]]),
  sensi_3_4 = strip_lab(sprintf("Years to ALS diagnostic between 5 and %s years", cut_years), n_analysis[["sensi_3_4"]]),
  sensi_3_5 = strip_lab(sprintf("Years to ALS diagnostic > %s years", cut_years), n_analysis[["sensi_3_5"]]))

volcano_facets <- function(data, labels) {                                      # volcano plot à facettes (labels = vecteur nommé analyse -> titre HTML)
  data |>
    mutate(Significance = case_when(p_value_raw < 0.05 & OR_raw > 1 ~ "OR>1 & p-value<0.05",
                                    p_value_raw < 0.05 & OR_raw < 1 ~ "OR<1 & p-value<0.05",
                                    TRUE ~ "p-value>0.05"),
           analysis = factor(analysis, levels = names(labels), labels = labels)) |>
    ggplot(aes(x = OR_raw, y = -log10(p_value_raw), color = Significance)) +
    geom_point(alpha = 0.8, size = 2, show.legend = FALSE) +
    geom_text_repel(data = ~filter(.x, p_value_raw < 0.05), aes(label = explanatory),
                    size = 3.5, max.overlaps = 20, box.padding = 0.4, point.padding = 0.2,
                    segment.color = "grey20", color = "black") +
    scale_color_manual(values = c("OR<1 & p-value<0.05" = "blue",
                                  "p-value>0.05" = "grey70",
                                  "OR>1 & p-value<0.05" = "red")) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    theme_minimal(base_size = 14) +
    labs(x = "OR", y = "-log10(p-value)", color = "") +
    facet_wrap(vars(analysis), ncol = 2L, nrow = 3L) +
    theme(strip.text = element_markdown(hjust = 0, size = 12, lineheight = 1.1),
          strip.background = element_blank(),
          panel.spacing.y = unit(1.5, "lines"))
}
make_figure_1 <- \(sfx = "") volcano_facets(get_res(fig1_analyses, sfx), fig1_labels)
figure_1 <- map(suffixes, make_figure_1)  

## Figure 2 - Machine learning tidymodels ----
### Figure 2 a ----
figure_2a <- 
  autoplot(results_proteomic_ALS_occurrence_tidymodels$test_1$results_t1, metric = "roc_auc") +
  geom_text(aes(label = round(mean, 3)), hjust = -0.1, size = 3) +
  labs(title = "a) Algorithm predictive performance comparison", 
       subtitle = "10-fold cross-validation - mean AUC", 
       y = "Mean AUC", 
       x = NULL, 
       color = "Algorithms") +
  scale_color_discrete(
    labels = c(
      "boost_tree" = "Gradient Boosted Trees",
      "logistic_reg" = "Penalized Logistic Regression",
      "mars" = "Multivariate Adaptive Regression Splines",
      "rand_forest" = "Random Forest",
      "svm_linear" = "Linear Support Vector Machine")) +
  guides(
    shape = "none",  
    color = guide_legend(override.aes = list(shape = 16))) +
  scale_x_continuous(limits = c(1, 6), breaks = seq(0, 6, by = 1)) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(color = "gray40", size = 10), 
    axis.text.x = element_blank(), 
    panel.grid.minor.x = element_blank(), 
    legend.position = "bottom",          
    legend.direction = "vertical", 
    legend.key.spacing.x = unit(0, "cm"))

### Figure 2 b ----
figure_2b <- results_proteomic_ALS_occurrence_tidymodels$test_1$roc_curve_data_t1 +  
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) + # plot
  labs(
    title = "b) ROC AUC - Penalized logistic regression",
    subtitle = paste0("10-fold cross-validation - mean AUC: ", 
                      round(results_proteomic_ALS_occurrence_tidymodels$test_1$best_auc_value, 3))) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(color = "gray40", size = 10), 
    legend.position = "none")

### Figure 2 c ----
coefs_prot_t1 <- results_proteomic_ALS_occurrence_tidymodels$test_1$glmnet_t1_result$coefs_protein |>
  filter(str_starts(Feature, "proteomic_")) 

figure_2c <- coefs_prot_t1 |> 
  slice_head(n = 50) |>
  mutate(Feature = str_remove(Feature, "proteomic_neuro_explo_|proteomic_metabolism_|proteomic_immun_res_"), 
         Feature = fct_reorder(Feature, abs_coef)) |>
  ggplot(aes(x = coefficient, y = Feature, fill = direction)) +
  geom_col() +
  scale_fill_manual(values = c("↑ ALS risk" = "firebrick", "↓ ALS risk" = "steelblue")) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "c) Top 50 of selected proteins by penalized logistic regression", 
       subtitle = sprintf("Total number of selected proteins: %d", nrow(coefs_prot_t1)),
       x = "Coefficients", y = NULL) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(color = "gray40", size = 10), 
    legend.position = "bottom")

figure_2 <- (figure_2a / figure_2b) | figure_2c 
figure_2 <- figure_2 + plot_layout(widths = c(4,6)) 


## Figure 3 option 1 - ALS risk score simple à partir des resultats des regression logistique ----
figure_3_opt1 = ALS_score_simple$plot_loess / ALS_score_simple$plot_roc

## Figure 3 option 2 - ALS risk score complexe à partir des resultats machine learning tidymodels ----
#figure_3_opt2 = ALS_score_complex$loess / ALS_score_complex$roc
figure_3_opt2 <- ALS_score_complex$loess

## Table S1 - Main results (global + stratifié sur le temps avant diagnostic) ----
footer_paragraph <- function(footer) {                                          # notes numérotées (numéro en exposant), une par ligne
  do.call(as_paragraph,
          do.call(c, imap(footer, \(x, i) list(as_sup(as.character(i)),
                                               paste0(x, if (i < length(footer)) "\n" else "")))))
}
when_rows <- function(ft, i, f) if (length(i) > 0) f(ft, i) else ft            # n'applique f que si des lignes sont concernées

make_table_S <- function(data, groups, top_notes, or_note, ci_note, footer) {
  stats <- c("OR", "95% CI", "p_value")
  keys  <- c("protein_group", "explanatory", as.vector(outer(stats, names(groups), paste, sep = "_")))
  
  wide <- data |>
    group_by(explanatory) |>
    filter(any(p_value_raw < 0.05, na.rm = TRUE)) |>                            # prédicteurs significatifs dans au moins une analyse
    ungroup()
  
  if (nrow(wide) == 0) return(NULL)                                             # aucun prédicteur significatif : pas de tableau
  
  wide <- wide |>
    select(analysis, protein_group, explanatory, all_of(stats), p_value_raw, OR_raw) |>
    pivot_wider(names_from = analysis, values_from = c(all_of(stats), p_value_raw, OR_raw)) |>
    arrange(protein_group, explanatory)
  
  header <- data.frame(
    col_keys = keys,
    top      = c("Protein group", "Pre-disease plasma proteins", rep(unname(groups), each = 3)),
    bottom   = c("Protein group", "Pre-disease plasma proteins", rep(c("OR", "95% CI", "p-value"), length(groups))))
  
  ft <- flextable(wide, col_keys = keys) |>
    set_header_df(mapping = header, key = "col_keys")
  
  # Mise en forme conditionnelle : p < 0.05 en gras ; OR>1 orange, OR<1 vert
  for (g in names(groups)) {
    cols <- paste(stats, g, sep = "_")
    p <- wide[[paste0("p_value_raw_", g)]]
    o <- wide[[paste0("OR_raw_", g)]]
    ft <- ft |>
      when_rows(which(p < 0.05),           \(x, i) bold(x, i = i, j = paste0("p_value_", g))) |>
      when_rows(which(p < 0.05 & o > 1),   \(x, i) bg(x, i = i, j = cols, bg = "#FFE5D9")) |>
      when_rows(which(p < 0.05 & o < 1),   \(x, i) bg(x, i = i, j = cols, bg = "#D8F3DC"))
  }
  
  # Notes en exposant dans l'en-tête
  for (note in unique(top_notes)) {
    gs <- names(top_notes)[top_notes == note]
    ft <- append_chunks(ft, i = 1, j = as.vector(outer(stats, gs, paste, sep = "_")),
                        part = "header", as_sup(note))
  }
  ft <- ft |>
    append_chunks(i = 2, j = paste0("OR_",     names(groups)), part = "header", as_sup(or_note)) |>
    append_chunks(i = 2, j = paste0("95% CI_", names(groups)), part = "header", as_sup(ci_note))
  
  ft |>
    add_footer_row(top = FALSE, values = footer_paragraph(footer), colwidths = length(keys)) |>
    theme_vanilla() |>
    merge_h(part = "header") |>
    merge_v(part = "header") |>
    merge_v(j = "protein_group") |>
    align(align = "center", part = "all") |>
    align(j = c("protein_group", "explanatory"), align = "left", part = "all") |>
    bold(j = c("protein_group", "explanatory"), part = "body") |>
    flextable::font(fontname = "Calibri", part = "all") |>
    fontsize(size = 10, part = "all") |>
    padding(padding.top = 0, padding.bottom = 0, part = "all")
}

S1_groups <- c(
  main      = sprintf("Main analyses\nAll cases and controls (N=%d)", n_analysis[["main"]]),
  sensi_2   = sprintf("Filtered to years to ALS diagnosis < 5 years (N=%d)", n_analysis[["sensi_2"]]),
  sensi_3_4 = sprintf("Filtered to years to ALS diagnosis between 5 and %s years (N=%d)", cut_years, n_analysis[["sensi_3_4"]]),
  sensi_3_5 = sprintf("Filtered to years to ALS diagnosis > %s years (N=%d)", cut_years, n_analysis[["sensi_3_5"]]))

table_S1 <- map(suffixes, \(sfx)
                make_table_S(get_res(fig1_analyses, sfx),
                             groups    = S1_groups,
                             top_notes = c(main = "1", sensi_2 = "1", sensi_3_4 = "1", sensi_3_5 = "1"),
                             or_note   = "2", ci_note = "3",
                             footer    = c("All models are matched on birth year and sex, and adjusted for smoking and body mass index.",
                                           "Estimated risk of ALS associated with a one standard deviation increase in pre-disease plasma concentration of proteins.",
                                           "CI: Confidence interval.")))


## Table S2 - Sensibilité stratifiée sur le sexe ----
S2_groups <- c(
  main           = sprintf("Main analyses\nAll cases and controls (N=%d)", n_analysis[["main"]]),
  sensi_7_male   = sprintf("Sensitivity analyses\nFiltered to males (N=%d)", n_analysis[["sensi_7_male"]]),
  sensi_7_female = sprintf("Sensitivity analyses\nFiltered to females (N=%d)", n_analysis[["sensi_7_female"]]))

table_S2 <- map(suffixes, \(sfx)
                make_table_S(get_res(names(S2_groups), sfx),
                             groups    = S2_groups,
                             top_notes = c(main = "1", sensi_7_male = "2", sensi_7_female = "2"),
                             or_note   = "3", ci_note = "4",
                             footer    = c("Models are matched on birth year and sex, and adjusted for smoking and body mass index.",
                                           "Models are adjusted on birth year, smoking and body mass index (sex-stratified models).",
                                           "Estimated risk of ALS associated with a one standard deviation increase in pre-disease plasma concentration of proteins.",
                                           "CI: Confidence interval.")))



## Table S3 - Analyses de la table S1 avant / après retrait des outliers ----
# pairs : tibble(ref, alt, label) ; ref / alt = codes d'analyses de main_results, label = groupe de lignes
# Un (prédicteur, paire) est retenu si :
#  - le sens de l'OR change (OR de part et d'autre de 1), seulement si p < 0.05 dans au moins l'une des 2 analyses
#    (sinon : simple bruit autour de 1) ;
#  - et/ou la significativité change (p < 0.05 -> p >= 0.05, ou l'inverse).
# Tous les prédicteurs sont examinés (pas seulement ceux de la table S1).
res_adj <- main_results |> filter(term == "Continuous", model == "adjusted")

make_table_diff <- function(pairs, group_title, ref_title, alt_title, footer, dir_requires_sig = TRUE) {
  stats <- c("OR", "95% CI", "p_value")
  keys  <- c("group", "protein_group", "explanatory", paste0(stats, "_ref"), paste0(stats, "_alt"), "n_extra", "change")
  
  diff <- pmap_dfr(pairs, \(ref, alt, label) {
    res_adj |>
      filter(analysis %in% c(ref, alt)) |>
      mutate(side = if_else(analysis == ref, "ref", "alt")) |>
      select(side, protein_group, explanatory, all_of(stats), p_value_raw, OR_raw, n_sets_na, n_sets_outlier) |>
      pivot_wider(names_from = side,
                  values_from = c(all_of(stats), p_value_raw, OR_raw, n_sets_na, n_sets_outlier)) |>
      mutate(group = label)
  }) |>
    filter(!is.na(OR_raw_ref), !is.na(OR_raw_alt)) |>                           # prédicteurs présents dans les 2 analyses
    mutate(dir  = (sign(log(OR_raw_ref)) != sign(log(OR_raw_alt)) &
                     (!dir_requires_sig | p_value_raw_ref < 0.05 | p_value_raw_alt < 0.05)) %in% TRUE,
           loss = (p_value_raw_ref <  0.05 & p_value_raw_alt >= 0.05) %in% TRUE,
           gain = (p_value_raw_ref >= 0.05 & p_value_raw_alt <  0.05) %in% TRUE,
           change = paste0(if_else(dir, "OR direction reversed", ""),
                           if_else(dir & (loss | gain), "; ", ""),
                           case_when(loss ~ "significant \u2192 not significant",
                                     gain ~ "not significant \u2192 significant",
                                     TRUE ~ "")),
           n_extra = (n_sets_na_alt + n_sets_outlier_alt) - (n_sets_na_ref + n_sets_outlier_ref),  # sets exclus en plus dans `alt`
           group = factor(group, levels = pairs$label)) |>
    filter(dir | loss | gain) |>
    arrange(group, protein_group, explanatory) |>
    mutate(group = as.character(group))
  
  if (nrow(diff) == 0) return(NULL)                                             # aucune différence majeure
  
  header <- data.frame(
    col_keys = keys,
    top      = c(group_title, "Protein group", "Pre-disease plasma proteins",
                 rep(ref_title, 3), rep(alt_title, 3), "Additional sets excluded", "Change"),
    bottom   = c(group_title, "Protein group", "Pre-disease plasma proteins",
                 rep(c("OR", "95% CI", "p-value"), 2), "Additional sets excluded", "Change"))
  
  ft <- flextable(diff, col_keys = keys) |>
    set_header_df(mapping = header, key = "col_keys")
  
  for (side in c("ref", "alt")) {                                               # p < 0.05 en gras ; OR>1 orange, OR<1 vert
    cols <- paste(stats, side, sep = "_")
    p <- diff[[paste0("p_value_raw_", side)]]
    o <- diff[[paste0("OR_raw_", side)]]
    ft <- ft |>
      when_rows(which(p < 0.05),         \(x, i) bold(x, i = i, j = paste0("p_value_", side))) |>
      when_rows(which(p < 0.05 & o > 1), \(x, i) bg(x, i = i, j = cols, bg = "#FFE5D9")) |>
      when_rows(which(p < 0.05 & o < 1), \(x, i) bg(x, i = i, j = cols, bg = "#D8F3DC"))
  }
  
  ft |>
    append_chunks(i = 1, j = c(paste0(stats, "_ref"), paste0(stats, "_alt")), part = "header", as_sup("1")) |>
    append_chunks(i = 2, j = c("OR_ref", "OR_alt"),         part = "header", as_sup("2")) |>
    append_chunks(i = 2, j = c("95% CI_ref", "95% CI_alt"), part = "header", as_sup("3")) |>
    append_chunks(i = 1, j = "change",                      part = "header", as_sup("4")) |>
    add_footer_row(top = FALSE, values = footer_paragraph(footer), colwidths = length(keys)) |>
    theme_vanilla() |>
    merge_h(part = "header") |>
    merge_v(part = "header") |>
    merge_v(j = "group") |>
    align(align = "center", part = "all") |>
    align(j = c("group", "protein_group", "explanatory", "change"), align = "left", part = "all") |>
    bold(j = c("group", "explanatory"), part = "body") |>
    flextable::font(fontname = "Calibri", part = "all") |>
    fontsize(size = 10, part = "all") |>
    padding(padding.top = 0, padding.bottom = 0, part = "all")
}

footer_common <- c("Estimated risk of ALS associated with a one standard deviation increase in pre-disease plasma concentration of proteins.",
                   "CI: Confidence interval.")
footer_change <- "Only major changes are shown: OR direction reversed (OR on the other side of 1, with p<0.05 in at least one of the two analyses) and/or change in statistical significance (p<0.05). Additional sets excluded: matched sets (cases and their controls) removed for the marker in the right-hand analysis compared with the left-hand one."


S3_labels <- c(main      = "All cases and controls",
               sensi_2   = "Years to diagnosis < 5",
               sensi_3_4 = sprintf("Years to diagnosis between 5 and %s", cut_years),
               sensi_3_5 = sprintf("Years to diagnosis > %s", cut_years))
S3_pairs <- tibble(ref = names(S3_labels), alt = paste0(names(S3_labels), "_outlier"), label = unname(S3_labels))

table_S3 <- make_table_diff(
  S3_pairs, group_title = "Analysis", ref_title = "All data", alt_title = "Outliers excluded",
  footer = c(sprintf("All models are matched on birth year and sex, and adjusted for smoking and body mass index. Outliers excluded: for each marker, matched sets (cases and their controls) with at least one participant beyond %s SD from the mean were removed.", outlier_k),
             footer_common, footer_change))
rm(header)


## Table S4 - Sensibilité : fenêtres fixes de temps avant diagnostic ----
# Les fenêtres 5-10 / 10-15 / 15-20 ans viennent de l'objet results_proteomic_ALS_occurrence_y_to_als (autre pipeline).
# Ses colonnes n'ont pas les mêmes types que main_results (ex. lower_CI en texte) : on n'en garde que les
# colonnes utiles à la table, converties au bon type, avant d'empiler les deux sources.
S4_groups <- c(
  main            = sprintf("Main analyses\nAll cases and controls (N=%d)", n_analysis[["main"]]),
  main_y_5_10ans  = "Sensitivity analyses\nCases diagnosed within 5 to 10 years (27 cases - 471 other participants)",    # N repris de l'ancien code
  main_y_10_15ans = "Sensitivity analyses\nCases diagnosed within 10 to 15 years (54 cases - 444 other participants)",
  main_y_15_20ans = "Sensitivity analyses\nCases diagnosed within 15 to 20 years (57 cases - 441 other participants)")

S4_cols <- c("analysis", "protein_group", "explanatory", "OR", "95% CI", "p_value", "p_value_raw", "OR_raw")

S4_data <- bind_rows(
  get_res("main") |>
    select(all_of(S4_cols)),
  results_proteomic_ALS_occurrence_y_to_als$logistic_fixed_horizon$proteome_wide$main_results |>
    filter(term == "Continuous", model == "adjusted", analysis %in% names(S4_groups)) |>
    mutate(OR_raw      = as.numeric(OR_raw),                                    # (corrigé : OR_raw non arrondi, utilisé pour positionner les points de la figure S1)
           p_value_raw = as.numeric(p_value_raw),
           across(c(OR, `95% CI`, p_value), as.character),
           explanatory = str_remove(explanatory, "_log10$")) |>                 # même nom que les EV de main_results
    select(all_of(S4_cols)))

table_S4 <- make_table_S(
  S4_data, groups = S4_groups,
  top_notes = c(main = "1", main_y_5_10ans = "2", main_y_10_15ans = "2", main_y_15_20ans = "2"),
  or_note = "3", ci_note = "4",
  footer = c("Models are matched on birth year and sex, and adjusted for smoking and body mass index.",
             "Models are adjusted on birth year, sex, smoking and body mass index.",
             "Estimated risk of ALS associated with a one standard deviation increase in pre-disease plasma concentration of proteins.",
             "CI: Confidence interval."))


## Table S5 - ALS risk score ----
table_S5 <- ALS_score_complex$table


## Table EV normalisés (non numérotée) - EV principaux vs EV normalisés par les tétraspanines ----
# Renvoie NULL quand aucune normalisation ne change un résultat de façon majeure ("data not shown" dans le texte)
ev_label <- map_chr(ev_norms, \(d) if (length(d) == 1) d else paste0("(", paste(d, collapse = " + "), ")"))
S5_pairs <- function(sfx) tibble(ref = paste0("main", sfx), alt = paste0(ev_analyses, sfx),
                                 label = paste("Marker X /", unname(ev_label)))
S5_footer <- function(sfx) c(
  paste("All models are matched on birth year and sex, and adjusted for smoking and body mass index.",
        "Main analyses use log10-transformed EV intensities; in the normalized analyses, raw EV intensities were divided by the indicated marker(s) before log10 transformation.",
        if (sfx != "") sprintf("In both analyses, for each marker, matched sets with at least one participant beyond %s SD from the mean were removed.", outlier_k)),
  footer_common, footer_change)

table_ev_norm <- map(suffixes, \(sfx)
                     make_table_diff(S5_pairs(sfx), group_title = "Normalization", ref_title = "Main analysis",
                                     alt_title = "Normalized", footer = S5_footer(sfx)))

all_sets_plots <- map(plots_list, "all_sets") 


## Figure S1 - Forest plot stratifié sur le sexe ----
volcano_sex <- function(sex, sfx, title, legend = FALSE) {
  d_sex <- filter(res, model == "adjusted", analysis %in% paste0(c("sensi_7_male", "sensi_7_female"), sfx))
  xlim  <- range(d_sex$OR_raw, na.rm = TRUE) * c(0.9, 1.1)                          # axes resserrés sur les données des deux sexes
  ymax  <- ceiling(max(-log10(d_sex$p_value_raw), na.rm = TRUE) * 2) / 2 + 0.25
  volcano(filter(d_sex, analysis == paste0("sensi_7_", sex, sfx)), title) +
    scale_x_continuous(limits = xlim,                                               # OR en échelle linéaire
                       breaks = seq(0.5, 3, by = 0.5)) +
    scale_y_continuous(limits = c(0, ymax), breaks = seq(0, ceiling(ymax), by = 0.5)) +
    labs(title = title, subtitle = NULL) +
    theme(legend.position = if (legend) "bottom" else "none",                      # légende couleur seulement sous le panneau b
          plot.title = element_text(face = "bold", size = 14),
          plot.title.position = "plot")
}

figure_S1 <- map(suffixes, \(sfx) {
  p_males   <- volcano_sex("male",   sfx, "a) Males")                              # en haut à gauche
  p_females <- volcano_sex("female", sfx, "b) Females", legend = TRUE)             # en bas à gauche, avec la légende rouge/bleu/gris
  p_forest  <- (if (sfx == "") forest_sex_main else forest_sex_outlier) +          # pleine hauteur à droite
    labs(title = "c)") +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 14),
          plot.title.position = "plot")
  
  patchwork::wrap_plots(A = p_males, B = p_females, C = p_forest,
                        design = "AC\nBC", widths = c(1, 0.9))
})

rm(volcano, volcano_sex, or_max, p_max, forest_sex, res)       


## Figure S2 Analyse principale + fenêtres fixes de temps avant diagnostic (mêmes données que la table S4) ----
strip_lab_win <- function(title, n_cases, n_controls) {                         # N des fenêtres : repris de l'ancien code
  sprintf("<b>%s</b><br><span style='font-size:9pt; color:grey40;'>Logistic regressions (%d cases - %d other participants)<br>Adjusted on birth year, sex, BMI and smoking status</span>",
          title, n_cases, n_controls)
}
figS2_labels <- c(
  main            = strip_lab("All cases and controls", n_analysis[["main"]]),
  main_y_5_10ans  = strip_lab_win("Cases diagnosed within 5 to 10 years", 27, 471),
  main_y_10_15ans = strip_lab_win("Cases diagnosed within 10 to 15 years", 54, 444),
  main_y_15_20ans = strip_lab_win("Cases diagnosed within 15 to 20 years", 57, 441))

figure_S2 <- volcano_facets(S4_data, figS2_labels)


## Figure S3 Time-varying effects ----
figure_S3 <- tv_outputs$plots$curves


## Figure S4 option 1 - biological network: interactions STRING + enrichissement fonctionnel GO ----
get_sub      <- function(p) tryCatch(ggplot2::get_labs(p)$subtitle, error = \(e) p$labels$subtitle) 
one_line_sub <- function(p) {
  s <- get_sub(p)
  if (is.null(s)) p else p + labs(subtitle = str_replace_all(s, "\n", " "))
}

figure_S4_opt1 <- (ALS_network_string_GE$main$network + labs(title = "a) Protein-protein interaction network (STRING)") | 
                     one_line_sub(ALS_network_string_GE$main$dotplot) + labs(title = "b) GO biological process enrichment")) +
  plot_layout(widths = c(5, 6)) &
  theme(plot.title.position = "plot",
        plot.margin = ggplot2::margin(15, 15, 10, 10))


## Figure S4 option 2 - biological network: interactions STRING + GSEA (gseGO) : toutes les protéines classées selon leur association avec le risque de SLA ----
figure_S4_opt2 <- (ALS_network_string_GE$main$network + labs(title = "a) Protein-protein interaction network (STRING)", subtitle = "") | 
                     ALS_network_GSEA$main$dotplot      + labs(title = "b) GSEA - GO biological process", 
                                                               subtitle = "", 
                                                               x = "Normalized enrichment score")) +
  plot_layout(widths = c(5, 6)) &
  theme(plot.title.position = "plot",
        plot.margin = ggplot2::margin(15, 15, 10, 10))

## Figure S5 - Machine learning tidymodels ----
### Figure S5 a ----
figure_S5a <- results_proteomic_ALS_occurrence_tidymodels$test_3$roc_curve_data_t3 +  
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) + # plot
  labs(
    title = "a) ROC AUC - Penalized logistic regression",
    subtitle = paste0("10-fold cross-validation - mean AUC: ", 
                      round(results_proteomic_ALS_occurrence_tidymodels$test_3$best_auc_value, 3))) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(color = "gray40", size = 10), 
    legend.position = "none")

### Figure S5 b ----
coefs_prot_t3 <- results_proteomic_ALS_occurrence_tidymodels$test_3$glmnet_t3_result$coefs_protein |>
  filter(str_starts(Feature, "proteomic_"))

figure_S5b <- coefs_prot_t3 |> 
  slice_head(n = 50) |>
  mutate(Feature = str_remove(Feature, "proteomic_neuro_explo_|proteomic_immun_res_|proteomic_metabolism_"), 
         Feature = str_replace(Feature, "_x_follow_up_no_na_y", " x follow-up"),
         Feature = fct_reorder(Feature, abs_coef)) |>          # [fix S2b] tri par |coefficient| (le plus grand en haut)
  ggplot(aes(x = coefficient, y = Feature, fill = direction)) +
  geom_col() +
  scale_fill_manual(values = c("↑ ALS risk" = "firebrick", "↓ ALS risk" = "steelblue")) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = str_wrap("b) Top 50 of selected proteins by penalized logistic regression", width = 50), 
       subtitle = sprintf("Total number of selected terms: %d (%d distinct proteins)", nrow(coefs_prot_t3),
                          n_distinct(str_remove(coefs_prot_t3$Feature, "_x_follow_up_no_na_y$"))),
       x = "Coefficients", 
       y = NULL) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(color = "gray40", size = 10), 
    legend.position = "bottom")

figure_S5 <- figure_S5a + figure_S5b

# Regroupement de tous les résultats ----
results_proteomic_ALS_occurrence <- list(
  covar = covar,                                                                # effets des covariables
  main = list(
    main_results = main_results,                                                # tous les modèles : analyses x modèles x (avec/sans outliers)
    tables = list(
      by_analysis         = tables_std,                                         # $main, $sensi_2, $sensi_2_outlier, $sensi_ev_CD9, ...
      outlier_comparison  = tables_outlier,                                     # $<analyse>$base / $adjusted : avec vs sans outliers
      sex                 = tables_sex),                                        # $standard / $outlier                
    figures               = list(
      volcano      = figs,                                                      # $<analyse>$base / $adjusted
      volcano_sex  = figs_sex,                                                  # $standard / $outlier -> $base / $adjusted
      forest_sex   = figure_2,                                                  # $standard / $outlier
      ratio        = plots_list),                                               # $<prédicteur>$all_sets / $no_outliers
    ALS_score_simple      = ALS_score_simple, 
    ALS_score_complex     = ALS_score_complex, 
    ALS_score_matched     = ALS_score_matched,                                  # $auc : AUC conditionnelle et IC par strate (pour le texte) ; $roc : ROC apparié (non utilisé)
    ALS_network_string_GE = ALS_network_string_GE, 
    ALS_network_GSEA      = ALS_network_GSEA, 
    time_varying_effects  = tv_outputs),                                                 
  publication = list(
    table_1        = table_1, 
    figure_1       = figure_1,                                                 
    figure_2       = figure_2,
    figure_3_opt1  = figure_3_opt1, 
    figure_3_opt2  = figure_3_opt2, 
    table_S1       = table_S1,
    table_S2       = table_S2, 
    table_S3       = table_S3,
    table_S4       = table_S4,                                                  # S1 avant / après retrait des outliers
    table_S5       = table_S5,                                                  # OR du score ML (modèle ajusté) par strate de temps
    table_ev_norm  = table_ev_norm,                                             # EV principaux vs EV normalisés ($standard / $outlier) ; NULL si aucun changement
    figure_S1      = figure_S1, 
    figure_S2      = figure_S2, 
    figure_S3      = figure_S3, 
    figure_S4_opt1 = figure_S4_opt1, 
    figure_S4_opt2 = figure_S4_opt2, 
    figure_S5      = figure_S5))     

#saveRDS(results_proteomic_ALS_occurrence, file = "~/Documents/POP_ALS_2025_02_03/2_output/als_proteomic_analyses.rds")
#results_proteomic_ALS_occurrence <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/als_proteomic_analyses.rds")


# Export ----
table_1 <- read_docx() |> body_add_flextable(results_proteomic_ALS_occurrence$publication$table_1) 
print(table_1, target = "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/table_1.docx")

table_S1 <- read_docx() |> body_add_flextable(results_proteomic_ALS_occurrence$publication$table_S1$standard)
print(table_S1, target = "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/table_S1.docx")

table_S2 <- read_docx() |> body_add_flextable(results_proteomic_ALS_occurrence$publication$table_S2)
print(table_S2, target = "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/table_S2.docx")

table_S3 <- read_docx() |> body_add_flextable(results_proteomic_ALS_occurrence$publication$table_S3$standard)
print(table_S3, target = "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/table_S3.docx")

table_S4 <- read_docx() |> body_add_flextable(results_proteomic_ALS_occurrence$publication$table_S4)
print(table_S4, target = "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/table_S4.docx")

table_S5 <- read_docx() |> body_add_flextable(ALS_score_complex$table)
print(table_S5, target = "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/table_S5.docx")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_1.tiff",
  results_proteomic_ALS_occurrence$publication$figure_1$standard,
  height = 10,
  width = 13, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_2.tiff",
  results_proteomic_ALS_occurrence$publication$figure_2$standard,
  height = 7,
  width = 8,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_3.tiff",
  results_proteomic_ALS_occurrence$publication$figure_3,
  height = 8,
  width = 10, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_4_opt1.tiff",
  results_proteomic_ALS_occurrence$publication$figure_4_opt1,
  height = 12,
  width = 10, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_4_opt2.tiff",
  results_proteomic_ALS_occurrence$publication$figure_4_opt2,
  height = 12,
  width = 10, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_S1.tiff",
  results_proteomic_ALS_occurrence$publication$figure_S1,
  height = 8,
  width = 12, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_S2.tiff",
  results_proteomic_ALS_occurrence$publication$figure_S2, 
  height = 10,
  width = 13, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_S3_opt1.tiff",
  results_proteomic_ALS_occurrence$publication$figure_S3_opt1,
  height = 8,
  width = 14, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_S3_opt2.tiff",
  results_proteomic_ALS_occurrence$publication$figure_S3_opt2,
  height = 7,
  width = 14, 
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/4.Article_proteomics_ALS_occurence/figure_S4.tiff",
  results_proteomic_ALS_occurrence$publication$figure_S4,
  height = 8,
  width = 10, 
  units = "in")


rm(make_figure_1, fig1_labels, 
   forest_sex_main, forest_sex_outlier, 
   figure_3a, figure_3b, figure_3c, coefs_prot_t1, 
   S1_groups, fig1_analyses, 
   S2_groups, S2_cols, 
   S3_groups, make_table_S, get_res, 
   S4_labels, S4_pairs, 
   res_adj, make_table_diff, footer_paragraph, when_rows, footer_common, footer_change,
   ev_label, S5_pairs, S5_footer, ev_norms, ev_analyses, suffixes, outlier_k, 
   S2_data, figS1_labels, strip_lab, strip_lab_win, volcano_facets, n_analysis, cut_years, 
   figure_S4a, figure_S4b, coefs_prot_t3, 
   covar, main_results, tables_std, tables_outlier, tables_sex, figs, figs_sex, plots_list, all_sets_plots,
   ALS_score_simple, ALS_score_complex, ALS_score_matched, tv_outputs, 
   table_1, figure_1, figure_2, figure_3, figure_4_opt1, figure_4_opt2,
   table_S1, table_S2, table_S3, table_S4, table_S5, table_ev_norm, figure_S1, figure_S2, 
   ALS_network_string_GE, ALS_network_GSEA, figure_S3_opt1, figure_S3_opt2, figure_S4,      
   string_score, n_perm, n_terms, sym_of, query_sym, universe_sym, string_post, ids_string,
   net_string, edges_all, dedupe_terms, net_ora, nodes_main, nodes_enet, network_string_GE_main, network_string_GE_sens)
