# BMI, cholesterol and ALS 
# A.Davias 
# December 16, 2026



# 0. data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")



# PARTIE 1 : occurence au sein des cas et des controls ----

## 1. Jeux de données (principal + analyses de sensibilité) ----
 keep_cases <- function(data, cond) {
   data |>
     group_by(match) |>
     filter(any(als == 1 & {{ cond }})) |>
     ungroup()}
 
 q50 <- function(data) quantile(data$follow_up, 0.5, na.rm = TRUE)
 d3 <- keep_cases(bdd_danish, follow_up > 60)
 
 datasets <- list(
   main              = bdd_danish,
   sensi_follow_short = keep_cases(bdd_danish, follow_up < 60),
   sensi_follow_med   = keep_cases(d3, follow_up <= q50(d3)),
   sensi_follow_long  = keep_cases(d3, follow_up >  q50(d3)),
   sensi_female       = keep_cases(bdd_danish, sex == "Female"),
   sensi_male         = keep_cases(bdd_danish, sex == "Male"))
 

## 2. Spécification des modèles ----
 covariates <- c("marital_status_2cat_i", "education_i", "smoking_2cat_i")
 
 predictor_sets <- list(
   bmi        = "bmi",
   fS_Kol     = "fS_Kol",
   mutual_adj = c("bmi", "fS_Kol"))
 
 adjustments <- list(
   base     = character(0),
   adjusted = covariates)
 
 specs <- expand_grid(
   dataset    = names(datasets),
   adjustment = names(adjustments),
   pred_set   = names(predictor_sets))
 

## 3. Fonction d'ajustement d'un modèle ----
 fit_one <- function(dataset, adjustment, pred_set) {
   dat   <- datasets[[dataset]]
   preds <- predictor_sets[[pred_set]]
   covs  <- adjustments[[adjustment]]
   
   dat <- dat |>
     filter(if_all(all_of(c("als", "match", "bmi", "fS_Kol", covariates)), ~ !is.na(.x)))
   
   f <- reformulate(c(preds, covs, "strata(match)"), response = "als")
   
   fit <- tryCatch(clogit(f, data = dat), error = function(e) NULL)
   if (is.null(fit)) return(NULL)
   
   tidy(fit, exponentiate = TRUE, conf.int = TRUE) |>
     filter(term %in% preds) |>                 
     transmute(
       model       = paste(dataset, adjustment, if (length(preds) > 1) "joint" else "single", sep = " | "),
       dataset     = dataset,
       adjustment  = adjustment,
       joint       = length(preds) > 1,
       predictor   = term,
       OR          = estimate,
       lower_CI    = conf.low,
       upper_CI    = conf.high,
       p_value     = p.value,
       n_obs       = fit$n,
       n_cases     = fit$nevent)}
 

## 4. Lancement analyses ----
 results <- pmap_dfr(
   specs,
   \(dataset, adjustment, pred_set) fit_one(dataset, adjustment, pred_set))
 


 
# PARTIE 2 : survie après diagnostic de SLA, au sein des cas (Cox) ----

# Mêmes jeux de données que ci-dessus, restreints aux cas (plus de matching)
 datasets_cases <- map(datasets, \(d) filter(d, als == 1))
 
 # Ajustement : base = sex + diagnosis_age ; adjusted = base + covariables socio/tabac
 adjustments_surv <- list(
   base     = c("sex", "diagnosis_age"),
   adjusted = c("sex", "diagnosis_age", covariates))
 
 specs_surv <- expand_grid(
   dataset    = names(datasets_cases),
   adjustment = names(adjustments_surv),
   pred_set   = names(predictor_sets))
 
 fit_one_surv <- function(dataset, adjustment, pred_set) {
   dat   <- datasets_cases[[dataset]]
   preds <- predictor_sets[[pred_set]]
   covs  <- adjustments_surv[[adjustment]]
   
   # Cas complets (mêmes sujets pour base et adjusted)
   dat <- dat |>
     filter(if_all(all_of(c("follow_up_death", "status_death", "sex", "diagnosis_age",
                            "bmi", "fS_Kol", covariates)), ~ !is.na(.x)))
   
   # Dans les analyses stratifiées sur le sexe, "sex" est constant -> on le retire
   if (n_distinct(dat$sex) < 2) covs <- setdiff(covs, "sex")
   
   f <- reformulate(c(preds, covs),
                    response = "Surv(follow_up_death, status_death)")
   
   fit <- tryCatch(coxph(f, data = dat), error = function(e) NULL)
   if (is.null(fit)) return(NULL)
   
   tidy(fit, exponentiate = TRUE, conf.int = TRUE) |>
     filter(term %in% preds) |>
     transmute(
       model       = paste(dataset, adjustment, if (length(preds) > 1) "joint" else "single", sep = " | "),
       dataset     = dataset,
       adjustment  = adjustment,
       joint       = length(preds) > 1,
       predictor   = term,
       HR          = estimate,
       lower_CI    = conf.low,
       upper_CI    = conf.high,
       p_value     = p.value,
       n_obs       = fit$n,
       n_events    = fit$nevent
     )
 }
 
 results_surv <- pmap_dfr(
   specs_surv,
   \(dataset, adjustment, pred_set) fit_one_surv(dataset, adjustment, pred_set))
 


 
# PARTIE 3 : tableaux flextable + forest plots ----
 set_flextable_defaults(na_str = "–", font.size = 9)
 
 dataset_labels <- c(
   main               = "Main analysis",
   sensi_follow_short = "Follow-up < 60 months",
   sensi_follow_med   = "Follow-up > 60 months, shortest 50%",
   sensi_follow_long  = "Follow-up > 60 months, longest 50%",
   sensi_female       = "Women only",
   sensi_male         = "Men only")
 predictor_labels <- c(bmi = "BMI", fS_Kol = "Cholesterol")
 
 # Mise en forme commune (OR ou HR -> "est")
 prep_results <- function(res, effect) {
   res |>
     rename(est = all_of(effect)) |>
     rename_with(~ "n_event", any_of(c("n_cases", "n_events"))) |>
     mutate(
       dataset_lab = factor(unname(dataset_labels[dataset]), levels = unname(dataset_labels)),
       type        = if_else(joint, "mutual", "single"),
       adjustment  = factor(adjustment, levels = c("base", "adjusted"))
     )
 }
 
 # Tableaux ----
 make_table <- function(res, effect, pred, n_label, footer_base, footer_adj, caption) {
   d <- prep_results(res, effect) |> filter(predictor == pred)
   
   cells <- d |>
     mutate(
       est_ci = sprintf("%.2f (%.2f–%.2f)", est, lower_CI, upper_CI),
       p      = if_else(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
       key    = paste(type, adjustment, sep = "_")
     ) |>
     select(dataset_lab, key, est_ci, p) |>
     pivot_wider(names_from = key, values_from = c(est_ci, p),
                 names_glue = "{key}__{.value}")
   
   n_tab <- d |>
     filter(type == "single", adjustment == "base") |>
     transmute(dataset_lab, N = sprintf("%d (%d)", n_obs, n_event))
   
   keys <- c("single_base", "single_adjusted", "mutual_base", "mutual_adjusted")
   cols <- as.vector(rbind(paste0(keys, "__est_ci"), paste0(keys, "__p")))
   
   tab <- tibble(dataset_lab = factor(unname(dataset_labels), levels = unname(dataset_labels))) |>
     left_join(n_tab,  by = "dataset_lab") |>
     left_join(cells,  by = "dataset_lab") |>
     mutate(dataset_lab = as.character(dataset_lab)) |>
     select(dataset_lab, N, any_of(cols))
   
   labels <- c(dataset_lab = "Analysis", N = n_label,
               setNames(rep(c(paste0(effect, " (95% CI)"), "p"), 4), cols))
   
   flextable(tab) |>
     set_header_labels(values = as.list(labels)) |>
     add_header_row(top = TRUE, values = c("", "", "Base", "Adjusted", "Base", "Adjusted"),
                    colwidths = c(1, 1, 2, 2, 2, 2)) |>
     add_header_row(top = TRUE,
                    values = c("", "", "Separate models",
                               "Mutually adjusted (BMI + cholesterol)"),
                    colwidths = c(1, 1, 4, 4)) |>
     set_caption(caption) |>
     add_footer_lines(c(footer_base, footer_adj,
                        paste(effect, "per 1-unit increase in the predictor."))) |>
     theme_booktabs() |>
     align(j = -1, align = "center", part = "all") |>
     align(j = 1,  align = "left",   part = "all") |>
     autofit()
 }
 
 foot_adj_common <- "Adjusted: base + marital status, education and smoking."
 
 ft_logit <- map(set_names(names(predictor_labels)), \(p)
                 make_table(results, "OR", p,
                            n_label     = "N (cases)",
                            footer_base = "Base: conditional logistic regression, matched on sex and age at baseline (no further adjustment).",
                            footer_adj  = foot_adj_common,
                            caption     = paste0("Association between ", predictor_labels[[p]], " and ALS risk (conditional logistic regression)")))
 
 ft_surv <- map(set_names(names(predictor_labels)), \(p)
                make_table(results_surv, "HR", p,
                           n_label     = "N (deaths)",
                           footer_base = "Base: Cox model adjusted for sex and age at diagnosis (sex omitted in sex-stratified analyses).",
                           footer_adj  = foot_adj_common,
                           caption     = paste0("Association between ", predictor_labels[[p]], " and survival after ALS diagnosis (Cox regression)")))
 

 # Forest plots ----
 forest_plot <- function(res, effect, pred, title) {
   d <- prep_results(res, effect) |>
     filter(predictor == pred) |>
     mutate(type = factor(type, c("single", "mutual"),
                          labels = c("Separate models", "Mutually adjusted (BMI + cholesterol)")))
   
   ggplot(d, aes(x = est, y = fct_rev(dataset_lab), colour = adjustment)) +
     geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
     geom_pointrange(aes(xmin = lower_CI, xmax = upper_CI),
                     position = position_dodge(width = 0.6), size = 0.4) +
     scale_x_log10() +
     scale_colour_manual(values = c(base = "#0072B2", adjusted = "#D55E00"),
                         labels = c(base = "Base", adjusted = "Adjusted")) +
     facet_wrap(~ type) +
     labs(title = title, x = paste0(effect, " (95% CI), log scale, per 1-unit increase"),
          y = NULL, colour = "Model") +
     theme_minimal(base_size = 11) +
     theme(legend.position = "bottom", panel.grid.minor = element_blank(),
           strip.text = element_text(face = "bold"))
 }
 
 fp_logit <- map(set_names(names(predictor_labels)), \(p)
                 forest_plot(results, "OR", p, paste0(predictor_labels[[p]], " and ALS risk")))
 fp_surv  <- map(set_names(names(predictor_labels)), \(p)
                 forest_plot(results_surv, "HR", p, paste0(predictor_labels[[p]], " and survival after ALS diagnosis")))
 
 
 # Assemblage ----
 results_bmi_chol_ALS <- list(
   occurence = list(results = results, 
                    bmi     = list(table       = ft_logit$bmi, 
                                   forest_plot = fp_logit$bmi),
                    chol    = list(table       = ft_logit$fS_Kol, 
                                   forest_plot = fp_logit$fS_Kol)), 
   surv      = list(results = results_surv, 
                    bmi     = list(table       = ft_surv$bmi, 
                                   forest_plot = fp_surv$bmi), 
                    chol    = list(table       = ft_surv$fS_Kol, 
                                   forest_plot = fp_surv$fS_Kol)))
   
 
 # Export ----
 saveRDS(results_bmi_chol_ALS, file = "~/Documents/POP_ALS_2025_02_03/2_output/2.9.1_results_bmi_chol_ALS.rds")
 
 # Nettoyage ----
 objs <- ls(envir = .GlobalEnv)
 info <- data.frame(
   name  = objs,
   class = vapply(objs, \(x) class(get(x, envir = .GlobalEnv))[1], character(1)),
   is_fun    = vapply(objs, \(x) is.function(get(x, envir = .GlobalEnv)), logical(1)),
   is_atomic = vapply(objs, \(x) is.atomic(get(x, envir = .GlobalEnv)), logical(1)))
 keep <- startsWith(info$name, "bdd") | info$name == "results_bmi_chol_ALS"
 to_remove <- info$name[!info$is_fun & !info$is_atomic & !keep]
 info[info$name %in% to_remove, ] 
 rm(list = c(to_remove, "info"), envir = .GlobalEnv)
 