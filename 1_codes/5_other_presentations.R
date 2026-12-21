# Harvard EH department retreat 2025 ----
# Figures for poster presentation Harvard EH department retreat 2025
# Aline Davias
# September, 29, 2025

## data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/2.3_analyses_POPs_ALS_survival.R")

## figure 1 (als risk, mixture GAMs) ----
POPs_group_bis <- setdiff(POPs_group, "PCB_4")
pollutant_labels_bis <- set_names(
  c("Dioxin-like PCBs", "Non-dioxin-like PCBs", 
    "Hexachlorobenzene", "ΣDDT", "β-HCH", "Σchlordane", "ΣPBDE"), 
  POPs_group_bis)

model <- gam(als ~ s(PCB_DL) + s(PCB_NDL) + s(OCP_HCB) + s(ΣDDT) + 
               s(OCP_β_HCH) + s(Σchlordane) + s(ΣPBDE) + 
               sex + baseline_age + 
               smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i, 
             family = binomial, 
             method = "REML", 
             data = bdd_danish)

plot_copollutant_gam <- map(POPs_group_bis, function(var) {
  
  bdd_pred <- bdd_danish|>
    mutate(across(all_of(covariates),                                           # fixe toutes les covariables à leurs moyennes
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.)))))|>
    mutate(across(setdiff(POPs_group_bis, var), 
                  ~ mean(., na.rm = TRUE)))|>                                   # Fixe tous les autres POPs à leur moyenne
    select(all_of(var), all_of(covariates), all_of(setdiff(POPs_group_bis, var)))  
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred|>
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "p-value"]
  # p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", formatC(p_value, format = "f", digits = 2))
  x_min <- min(bdd_danish[[var]], na.rm = TRUE)
  x_label <- pollutant_labels_bis[var]
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = "", y = "Predicted probability of ALS", title = x_label) +
    annotate("text", x = x_min, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 0, vjust = 1.2, size = 5, color = "black") +
    theme_lucid() +
    scale_y_continuous(limits = c(0, 1), labels = number_format(accuracy = 0.1)) +  
    theme(axis.text.x = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 16),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = 16),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), 
          axis.text.y = element_text(size = 14))
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab("") + 
    xlab("") + 
    theme_lucid() +
    theme(axis.text.x = element_text(size = 14), 
          plot.background  = element_rect(fill = "transparent", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect')
  p
})|> set_names(POPs_group_bis)


plot_copollutant_gam_bis <- map(POPs_group_bis, function(var) {
  
  bdd_pred <- bdd_danish|>
    mutate(across(all_of(covariates),                                           # fixe toutes les covariables à leurs moyennes
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.)))))|>
    mutate(across(setdiff(POPs_group_bis, var), 
                  ~ mean(., na.rm = TRUE)))|>                                   # Fixe tous les autres POPs à leur moyenne
    select(all_of(var), all_of(covariates), all_of(setdiff(POPs_group_bis, var)))  
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred|>
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "p-value"]
  # p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", formatC(p_value, format = "f", digits = 2))
  x_min <- min(bdd_danish[[var]], na.rm = TRUE)
  x_label <- pollutant_labels_bis[var]
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = "", y = "", title = x_label) +
    annotate("text", x = x_min, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 0, vjust = 1.2, size = 5, color = "black") +
    theme_lucid() +
    scale_y_continuous(limits = c(0, 1), labels = number_format(accuracy = 0.1)) +  
    theme(axis.text.x = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 16),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = 16),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), 
          axis.text.y = element_text(size = 14))
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab("") + 
    xlab("") + 
    theme_lucid() +
    theme(axis.text.x = element_text(size = 14), 
          plot.background  = element_rect(fill = "transparent", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect')
  p
})|> set_names(POPs_group_bis)

Figure_1 <- wrap_plots(
  plot_copollutant_gam_bis$OCP_HCB, 
  plot_copollutant_gam$PCB_NDL, 
  plot_copollutant_gam_bis$Σchlordane,
  ncol = 1) & 
  theme(
    plot.background  = element_rect(fill = "transparent", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    legend.background = element_rect(fill = "transparent", colour = NA),
    legend.box.background = element_rect(fill = "transparent", colour = NA))

rm(plot_copollutant_gam, POPs_group_bis, pollutant_labels_bis, model)

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/Harvard_EH_retreat_2025/Figure_1.tiff",
  Figure_1,
  height = 7.5,
  width = 6,
  units = "in")

## figure 2 (als survival, single pollutant cox models) ----
Figure_2 <- results_POPs_ALS_survival$main_analysis$main_results_POPs_ALS_survival |>
  filter(study == "Danish") |>
  filter(term == "Continuous") |>
  filter(model == "adjusted") |>
  mutate(model = fct_recode(model, 
                            "Adjusted model" = "adjusted"),
         explanatory = factor(explanatory, levels = POPs_group_labels),
         explanatory = fct_rev(explanatory),
         explanatory = fct_recode(explanatory, !!!POPs_group_labels)) |>
  arrange(explanatory) |> 
  ggplot(aes(x = explanatory, y = HR, ymin = lower_CI, ymax = upper_CI, color = `p-value_shape`)) +
  geom_pointrange(size = 0.5) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  
  scale_color_manual(values = c("p-value<0.05" = "red", "p-value≥0.05" = "black")) +
  labs(x = "POPs", y = "Hazard Ratio (HR)", color = "p-value") +
  theme_lucid() +
  theme(strip.text = element_text(face = "bold"), 
        legend.position = 'right',  
        legend.direction = "vertical",
        strip.text.y = element_text(hjust = 0.5), 
        axis.text.y = element_text(size = 14), 
        axis.title = element_text(size = 16), 
        axis.text.x = element_text(size = 14), 
        legend.title = element_text(size = 16), 
        legend.text = element_text(size = 14), 
        plot.background  = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA)) +
  coord_flip()

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/Harvard_EH_retreat_2025/Figure_2.tiff",
  Figure_2,
  dpi = 300, 
  height = 5,
  width = 7,
  units = "in")

## figure 3 (als survival, mixture cox model) ----
Figure_3 <- 
  results_POPs_ALS_survival$sensi5$POPs_sd_ALS_figure_sensi5_danish +
  theme(strip.text = element_text(face = "bold"), 
        legend.position = 'right',  
        legend.direction = "vertical",
        strip.text.y = element_text(hjust = 0.5), 
        axis.text.y = element_text(size = 14), 
        axis.title = element_text(size = 16), 
        axis.text.x = element_text(size = 14), 
        legend.title = element_text(size = 16), 
        legend.text = element_text(size = 14), 
        plot.background  = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA)) 
    
ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/Harvard_EH_retreat_2025/Figure_3.tiff",
  Figure_3,
  dpi = 300, 
  height = 2,
  width = 6.5,
  units = "in")


# ISEE 2025 ----
# Figures for ISEE oral presentation 2025 Atlanta
# Aline Davias
# August, 14, 2025

## data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/2.3_analyses_POPs_ALS_survival.R")

## result slide 1 (als risk) ----
POPs_group_bis <- setdiff(POPs_group, "PCB_4")
pollutant_labels_bis <- set_names(
  c("Dioxin-like PCBs", "Non-dioxin-like PCBs", 
    "Hexachlorobenzene", "ΣDDT", "β-HCH", "Σchlordane", "ΣPBDE"), 
  POPs_group_bis)

model <- gam(als ~ s(PCB_DL) + s(PCB_NDL) + s(OCP_HCB) + s(ΣDDT) + 
               s(OCP_β_HCH) + s(Σchlordane) + s(ΣPBDE) + 
               sex + baseline_age + 
               smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i, 
             family = binomial, 
             method = "REML", 
             data = bdd_danish)


plot_copollutant_gam <- map(POPs_group_bis, function(var) {
  
  bdd_pred <- bdd_danish|>
    mutate(across(all_of(covariates),                                           # fixe toutes les covariables à leurs moyennes
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.)))))|>
    mutate(across(setdiff(POPs_group_bis, var), 
                  ~ mean(., na.rm = TRUE)))|>                                   # Fixe tous les autres POPs à leur moyenne
    select(all_of(var), all_of(covariates), all_of(setdiff(POPs_group_bis, var)))  
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred|>
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "p-value"]
  # p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", formatC(p_value, format = "f", digits = 2))
  x_min <- min(bdd_danish[[var]], na.rm = TRUE)
  x_label <- pollutant_labels_bis[var]
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = "", y = "Predicted probability\nof ALS", title = x_label) +
    annotate("text", x = x_min, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 0, vjust = 1.2, size = 5, color = "black") +
    theme_minimal() +
    scale_y_continuous(limits = c(0, 1), labels = number_format(accuracy = 0.1)) +  
    theme(axis.text.x = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 16),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = 16),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), 
          axis.text.y = element_text(size = 12))
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab("") + 
    xlab("") + 
    theme_minimal() +
    theme(axis.text.x = element_text(size = 12))
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect')
  p
})|> set_names(POPs_group_bis)

results_slide_1 <- wrap_plots(
  plot_copollutant_gam$OCP_HCB, 
  plot_copollutant_gam$PCB_NDL, 
  plot_copollutant_gam$Σchlordane,
  ncol = 1)

rm(plot_copollutant_gam, POPs_group_bis, pollutant_labels_bis, model)

## results slide 2 (als survival) ----
### a -----
results_slide_2_a <- results_POPs_ALS_survival$main_analysis$main_results_POPs_ALS_survival |>
  filter(study == "Danish") |>
  filter(term == "Continuous") |>
  filter(model == "adjusted") |>
  mutate(model = fct_recode(model, 
                            "Adjusted model" = "adjusted"),
         explanatory = factor(explanatory, levels = POPs_group_labels),
         explanatory = fct_rev(explanatory),
         explanatory = fct_recode(explanatory, !!!POPs_group_labels)) |>
  arrange(explanatory) |> 
  ggplot(aes(x = explanatory, y = HR, ymin = lower_CI, ymax = upper_CI, color = `p-value_shape`)) +
  geom_pointrange(size = 0.5) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  
  scale_color_manual(values = c("p-value<0.05" = "red", "p-value≥0.05" = "black")) +
  labs(x = "POPs", y = "Hazard Ratio (HR)", color = "p-value") +
  theme_lucid() +
  theme(strip.text = element_text(face = "bold"), 
        legend.position = 'right',  
        legend.direction = "vertical",
        strip.text.y = element_text(hjust = 0.5), 
        axis.text.y = element_text(size = 14), 
        axis.title = element_text(size = 16), 
        axis.text.x = element_text(size = 14), 
        legend.title = element_text(size = 16), 
        legend.text = element_text(size = 14)) +
  coord_flip()

### b -----
bdd_cases_danish <- bdd_danish |>
  filter (als == 1) |>
  filter(study == "Danish") |>
  select(study, als, follow_up_death, status_death, sex, baseline_age, diagnosis_age, death_age,
         bmi, marital_status_2cat_i, smoking_i, smoking_2cat_i, education_i, cholesterol_i, 
         all_of(POPs_group)) |>
  mutate(across(all_of(POPs_group), ~ factor(ntile(.x, 4),                      # creation of POPs quartiles (cohort and cases specific)                        
                                             labels = c("Q1", "Q2", "Q3", "Q4")),
                .names = "{.col}_quart")) |>
  mutate(across(all_of(POPs_group),                                             # create cohort and cases specific scaled POPs variables 
                ~as.numeric(scale(.x)),
                .names = "{.col}_sd"))  |>
  replace_with_median(PCB_4, PCB_4_quart) |>
  replace_with_median(PCB_DL, PCB_DL_quart) |>
  replace_with_median(PCB_NDL, PCB_NDL_quart) |>
  replace_with_median(OCP_HCB, OCP_HCB_quart) |>
  replace_with_median(ΣDDT, ΣDDT_quart) |>
  replace_with_median(OCP_β_HCH, OCP_β_HCH_quart) |>
  replace_with_median(Σchlordane, Σchlordane_quart) |>
  replace_with_median(ΣPBDE, ΣPBDE_quart) |>
  mutate(sex = fct_relevel(sex, "Male", "Female"), 
         smoking_2cat_i = fct_relevel(smoking_2cat_i, "Ever", "Never"), 
         marital_status_2cat_i = fct_relevel(marital_status_2cat_i, "Married/cohabit", "Other"))
POPs_group_bis <- setdiff(POPs_group, "PCB_4")
pollutant_labels_bis <- set_names(
  POPs_group_bis,
  c("Dioxin-like PCBs", "Non-dioxin-like PCBs", 
    "HCB", "ΣDDT", "β-HCH", "Σchlordane", "ΣPBDE"))

results_slide_2_b <- 
  bdd_cases_danish |> 
  select(all_of(POPs_group_bis)) |>
  rename(!!!pollutant_labels_bis) 
results_slide_2_b <- 
  cor(results_slide_2_b, 
      use = "pairwise.complete.obs", 
      method = "pearson")

rm(bdd_cases_danish, POPs_group_bis, pollutant_labels_bis)

## export ----
ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/ISEE_2025/results_slide_1.tiff",
  results_slide_1,
  dpi = 300, 
  height = 8,
  width = 5,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/ISEE_2025/results_slide_2_a.tiff",
  results_slide_2_a,
  dpi = 300, 
  height = 5,
  width = 7,
  units = "in")

tiff(filename = "~/Documents/POP_ALS_2025_02_03/2_output/ISEE_2025/results_slide_2_b.tiff", units = "mm", width = 130, height = 120, res = 300)
corrplot(results_slide_2_b, 
         method = 'color', 
         type = "lower", 
         tl.col = 'black', 
         tl.srt = 45, 
         addCoef.col = "black",
         number.cex = 0.8,
         number.digits = 1,
         tl.cex = 1,
         col = rev(COL2(diverging = "RdYlBu")))
dev.off()
 
ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/ISEE_2025/results_slide_2_c.tiff",
  results_slide_2_c,
  dpi = 300, 
  height = 3,
  width = 5,
  units = "in")



# TARGET ALS  ----
# Figures for the Target ALS grant application
# Aline Davias
# August, 6, 2025


## data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/2.3_analyses_POPs_ALS_survival.R")

## figure POPs and ALS occurence ----
POPs_group_bis <- setdiff(POPs_group, "PCB_4")
pollutant_labels_bis <- set_names(
  c("Dioxin-like PCBs", "Non-dioxin-like PCBs", 
    "Hexachlorobenzene", "ΣDDT", "β-HCH", "Σchlordane", "ΣPBDE"), 
  POPs_group_bis)

model <- gam(als ~ s(PCB_DL) + s(PCB_NDL) + s(OCP_HCB) + s(ΣDDT) + 
               s(OCP_β_HCH) + s(Σchlordane) + s(ΣPBDE) + 
               sex + baseline_age + 
               smoking_2cat_i + bmi + fS_Kol + marital_status_2cat_i + education_i, 
             family = binomial, 
             method = "REML", 
             data = bdd_danish)

plot_copollutant_gam <- map(POPs_group_bis, function(var) {
  
  bdd_pred <- bdd_danish|>
    mutate(across(all_of(covariates),                                           # fixe toutes les covariables à leurs moyennes
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.)))))|>
    mutate(across(setdiff(POPs_group_bis, var), 
                  ~ mean(., na.rm = TRUE)))|>                                   # Fixe tous les autres POPs à leur moyenne
    select(all_of(var), all_of(covariates), all_of(setdiff(POPs_group_bis, var)))  
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred|>
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "p-value"]
  # p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(round(p_value, 2), nsmall = 2))
  
  x_min <- min(bdd_danish[[var]], na.rm = TRUE)
  x_label <- paste(pollutant_labels_bis[var], "(pg/ml)")
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = var, y = "Predicted probability\nof ALS") +
    annotate("text", x = x_min, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 0, vjust = 1.2, size = 3, color = "black", family = "Arial") +
    theme_minimal(base_family = "Arial") +
    scale_y_continuous(limits = c(0, 1)) +  
    theme(axis.text.x = element_blank(),
          axis.title.y = element_text(size = 10),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank())
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal(base_family = "Arial") +
    theme(axis.title.x = element_text(size = 10))
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect')
  p
})|> set_names(POPs_group_bis)

rm(POPs_group_bis, pollutant_labels_bis, model)


figure_1 <- wrap_plots(
  plot_copollutant_gam$PCB_NDL, 
  plot_copollutant_gam$OCP_HCB, 
  nrow = 2) + 
  plot_annotation(caption = 
                    "Figure 1. Estimated risk of ALS occurrence\nattributed to pre-disease POP plasma\nconcentrations in the Danish Diet, Cancer\nand Health study cohort (generalized\nadditive models, sample size: 166 ALS case\nand 332 controls).", 
                  theme = theme(plot.caption = element_text(hjust = 0, size = 10)))


ggsave(
  "~/Documents/Appels à projets/Target ALS/figure_1.tiff",
  figure_1,
  dpi = 300, 
  height = 5,
  width = 3,
  units = "in")



# Team meeting presentation ----
# Aline Davias 
# 04.25.2025


## data loading - package loading ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/2.2_analyses_POPs_ALS_occurrence.R")

## descriptif ----
covar_comp <- bdd |>
  select("study", "sex", "marital_status_2cat", "smoking_2cat", "education", 
         "bmi", "cholesterol") |>
  mutate(education = fct_recode(education,
                                "Low" = "<7 years of primary school",
                                "Medium" = "7-10 years of primary school",
                                "High" = ">10 years of primary school",
                                "Low" = "<7 years",
                                "Medium" = "7-12 years",
                                "High" = ">12 years"), 
         study = fct_recode(study, "EPIC" = "Danish"), 
         study = fct_relevel(study,  "FMC", "FMCF", "MFH", "EPIC")) |>
  tbl_summary(by = "study", 
              missing = "no") |>
  bold_labels()

covar_comp_cases <- bdd |>
  filter(als == 1) |>
  select(study, "baseline_age", "diagnosis_age", death_age, 
         follow_up, follow_up_death) |>
  mutate(         study = fct_recode(study, "EPIC" = "Danish"), 
                  study = fct_relevel(study,  "FMC", "FMCF", "MFH", "EPIC")) |>
  tbl_summary(by = "study", missing = "no") |>
  bold_labels()

POPs_boxplot_comp <- bdd |>
  select(study, all_of(POPs_group)) |>
  select(-"ΣPBDE") |>
  pivot_longer(cols = -study, names_to = "POPs", values_to = "values") |>
  mutate(POPs = factor(POPs, levels = POPs_labels), 
         POPs = fct_recode(POPs, !!!POPs_labels), 
         POPs = fct_rev(POPs)) |>
  arrange(POPs) |>
  ggplot() +
  aes(x = POPs, y = values, fill = study) +
  geom_boxplot() +
  scale_fill_hue(direction = 1, 
                 guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(trans = "log", 
                     labels = number_format(accuracy = 1)) +
  labs(x = "POPs", y = "Values (pg/ml)", fill = "Study") +
  coord_flip() +
  theme_lucid()

## model 1 ----
### gamm 
pollutant_labels <- set_names(
  c("Dioxin-like PCBs","Non-dioxin-like PCBs", "Most prevalent PCBs","HCB","ΣDDT","β-HCH","Σchlordane","ΣPBDE"), 
  POPs_group)

plot_base_gamm <- map(POPs_group, function(var) {
  
  formula <- as.formula(glue::glue("als ~ s({var}) + sex + baseline_age"))
  
  model <- gam(formula, family = binomial, method = "REML", data = bdd_danish)
  
  bdd_pred <- bdd_danish %>%                                                    # création bdd avec expo + covariables ramenées à leur moyenne
    mutate(across(all_of(c("sex", "baseline_age")), 
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.))), 
                  .names = "adj_{.col}")) %>%
    select(all_of(var), starts_with("adj_")) %>%
    rename_with(~ gsub("adj_", "", .x)) 
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred %>%
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[1, "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[1, "p-value"]
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  x_max <- max(bdd_danish[[var]], na.rm = TRUE)
  x_label <- pollutant_labels[var] 
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = var, y = "Predicted probability of ALS") +
    annotate("text", x = x_max, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 1, vjust = 1.2, size = 4, color = "black") +
    scale_y_continuous(limits = c(0, 1)) +  
    theme_minimal() +
    theme(axis.text.x = element_text(color = 'white'),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank()) +
    ggtitle("Base model")
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal()
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect') + 
    theme_minimal()
  p
}) %>% 
  set_names(POPs_group)
rm(pollutant_labels)

### gamm outliers 
pollutant_labels <- set_names(
  c("Dioxin-like PCBs","Non-dioxin-like PCBs", "Most prevalent PCBs","HCB","ΣDDT","β-HCH","Σchlordane","ΣPBDE"), 
  POPs_group_outlier)

plot_base_gamm_outlier <- map(POPs_group_outlier, function(var) {
  
  formula <- as.formula(glue::glue("als ~ s({var}) + sex + baseline_age"))
  
  model <- gam(formula, family = binomial, method = "REML", data = bdd_danish)
  
  bdd_pred <- bdd_danish %>%                                                    # création bdd avec expo + covariables ramenées à leur moyenne
    mutate(across(all_of(c("sex", "baseline_age")), 
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.))), 
                  .names = "adj_{.col}")) %>%
    select(all_of(var), starts_with("adj_")) %>%
    rename_with(~ gsub("adj_", "", .x)) 
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred %>%
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[1, "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[1, "p-value"]
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  x_max <- max(bdd_danish[[var]], na.rm = TRUE)
  x_label <- paste(pollutant_labels[var], "without outliers")
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = paste(var, "without outliers"), y = "Predicted probability of ALS") +
    annotate("text", x = x_max, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 1, vjust = 1.2, size = 4, color = "black") +
    scale_y_continuous(limits = c(0, 1)) +  
    theme_minimal() +
    theme(axis.text.x = element_text(color = 'white'),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank())
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal()
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect') + 
    theme_minimal()
  p
}) %>% 
  set_names(POPs_group)
rm(pollutant_labels)


## model 2 ----
### gamm 
pollutant_labels <- set_names(
  c("Dioxin-like PCBs","Non-dioxin-like PCBs", "Most prevalent PCBs","HCB","ΣDDT","β-HCH","Σchlordane","ΣPBDE"), 
  POPs_group)

plot_adjusted_gamm <- map(POPs_group, function(var) {
  
  formula <- as.formula(glue::glue("als ~ s({var}) + {paste(covariates, collapse = ' + ')}"))
  
  model <- gam(formula, family = binomial, method = "REML", data = bdd_danish)
  
  bdd_pred <- bdd_danish %>%                                                    # création bdd avec expo + covariables ramenées à leur moyenne
    mutate(across(all_of(covariates), 
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.))), 
                  .names = "adj_{.col}")) %>%
    select(all_of(var), starts_with("adj_")) %>%
    rename_with(~ gsub("adj_", "", .x)) 
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred %>%
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[1, "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[1, "p-value"]
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  x_max <- max(bdd_danish[[var]], na.rm = TRUE)
  x_label <- pollutant_labels[var] 
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = var, y = "") +
    annotate("text", x = x_max, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 1, vjust = 1.2, size = 4, color = "black") +
    theme_minimal() +
    scale_y_continuous(limits = c(0, 1)) +  
    theme(axis.text.x = element_text(color = 'white'),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank()) +
    ggtitle("Adjusted model")
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal()
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect') + 
    theme_minimal()
  p
}) %>% 
  set_names(POPs_group)
rm(pollutant_labels)

### gamm outliers 
pollutant_labels <- set_names(
  c("Dioxin-like PCBs","Non-dioxin-like PCBs", "Most prevalent PCBs","HCB","ΣDDT","β-HCH","Σchlordane","ΣPBDE"), 
  POPs_group_outlier)

plot_adjusted_gamm_outlier <- map(POPs_group_outlier, function(var) {
  
  formula <- as.formula(glue::glue("als ~ s({var}) + {paste(covariates, collapse = ' + ')}"))
  
  model <- gam(formula, family = binomial, method = "REML", data = bdd_danish)
  
  bdd_pred <- bdd_danish %>%                                                    # création bdd avec expo + covariables ramenées à leur moyenne
    mutate(across(all_of(covariates), 
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.))), 
                  .names = "adj_{.col}")) %>%
    select(all_of(var), starts_with("adj_")) %>%
    rename_with(~ gsub("adj_", "", .x)) 
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  
  
  bdd_pred <- bdd_pred %>%
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[1, "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[1, "p-value"]
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  x_max <- max(bdd_danish[[var]], na.rm = TRUE)
  x_label <- paste(pollutant_labels[var], "without outliers")
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = paste(var, "without outliers"), y = "") +
    annotate("text", x = x_max, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 1, vjust = 1.2, size = 4, color = "black") +
    theme_minimal() +
    scale_y_continuous(limits = c(0, 1)) +  
    theme(axis.text.x = element_text(color = 'white'),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank()) 
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal()
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect') + 
    theme_minimal()
  p
}) %>% 
  set_names(POPs_group)
rm(pollutant_labels)


## model 3 ----
### gamm 
POPs_group_bis <- setdiff(POPs_group, "PCB_4")
pollutant_labels_bis <- set_names(
  c("Dioxin-like PCBs", "Non-dioxin-like PCBs", "HCB", "ΣDDT", "β-HCH", "Σchlordane", "ΣPBDE"), 
  POPs_group_bis)

model <- gam(als ~ s(PCB_DL) + s(PCB_NDL) + s(OCP_HCB) + s(ΣDDT) + 
               s(OCP_β_HCH) + s(Σchlordane) + s(ΣPBDE) + 
               sex + baseline_age + 
               smoking_2cat_i + bmi + cholesterol_i + marital_status_2cat_i + education_i, 
             family = binomial, 
             method = "REML", 
             data = bdd_danish)


plot_copollutant_gamm <- map(POPs_group_bis, function(var) {
  
  bdd_pred <- bdd_danish|>
    mutate(across(all_of(covariates),                                           # fixe toutes les covariables à leurs moyennes
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.)))))|>
    mutate(across(setdiff(POPs_group_bis, var), 
                  ~ mean(., na.rm = TRUE)))|>                                   # Fixe tous les autres POPs à leur moyenne
    select(all_of(var), all_of(covariates), all_of(setdiff(POPs_group_bis, var)))  
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred|>
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "p-value"]
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  x_max <- max(bdd_danish[[var]], na.rm = TRUE)
  x_label <- pollutant_labels_bis[var]
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = var, y = "") +
    annotate("text", x = x_max, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 1, vjust = 1.2, size = 4, color = "black") +
    theme_minimal() +
    scale_y_continuous(limits = c(0, 1)) +  
    theme(axis.text.x = element_blank(),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank()) +
    ggtitle("Co-pollutant model")
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal()
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect')
  p
})|> set_names(POPs_group_bis)
rm(POPs_group_bis, pollutant_labels_bis, model)


### gamm outliers 
POPs_group_outlier_bis <- setdiff(POPs_group_outlier, "PCB_4_outlier")
pollutant_labels_bis <- set_names(
  c("Dioxin-like PCBs", "Non-dioxin-like PCBs", "HCB", "ΣDDT", "β-HCH", "Σchlordane", "ΣPBDE"), 
  POPs_group_outlier_bis)

model <- gam(als ~ s(PCB_DL_outlier) + s(PCB_NDL_outlier) + s(OCP_HCB_outlier) + s(ΣDDT_outlier) + 
               s(OCP_β_HCH_outlier) + s(Σchlordane_outlier) + s(ΣPBDE_outlier) + 
               sex + baseline_age + 
               smoking_2cat_i + bmi + cholesterol_i + marital_status_2cat_i + education_i, 
             family = binomial, 
             method = "REML", 
             data = bdd_danish)

plot_copollutant_gamm_outlier <- map(POPs_group_outlier_bis, function(var) {
  
  bdd_pred <- bdd_danish|>
    mutate(across(all_of(covariates), 
                  ~ if (is.numeric(.)) mean(., na.rm = TRUE) else names(which.max(table(.)))))|>
    mutate(across(setdiff(POPs_group_outlier_bis, var), 
                  ~ mean(., na.rm = TRUE)))|>                                 # Fixe les autres POPs à leur moyenne
    select(all_of(var), all_of(covariates), all_of(setdiff(POPs_group_outlier_bis, var)))  
  
  pred <- predict(model, newdata = bdd_pred, type = "link", se.fit = TRUE)
  
  bdd_pred <- bdd_pred|>
    mutate(prob = plogis(pred$fit),                                             # plogit does exp(pred$fit) / (1 + exp(pred$fit))
           prob_lower = plogis(pred$fit - 1.96 * pred$se.fit),
           prob_upper = plogis(pred$fit + 1.96 * pred$se.fit))
  
  model_summary <- summary(model)
  edf <- format(model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "edf"], nsmall = 1, digits = 1) 
  p_value <- model_summary$s.table[rownames(model_summary$s.table) == paste0("s(", var, ")"), "p-value"]
  p_value_text <- ifelse(p_value < 0.01, "< 0.01", format(p_value, nsmall =2, digits = 2))
  x_max <- max(bdd_danish[[var]], na.rm = TRUE)
  x_label <- paste(pollutant_labels_bis[var], "without outliers")
  
  
  # edf <- format(model_summary$s.table[1, "edf"], nsmall = 1, digits = 1) 
  # p_value <- model_summary$s.table[1, "p-value"]
  
  p1 <- ggplot(bdd_pred, aes(x = .data[[var]], y = prob)) +
    geom_line(color = "blue", size = 1) +
    geom_ribbon(aes(ymin = prob_lower, ymax = prob_upper), fill = "blue", alpha = 0.2) +
    labs(x = paste(var, "without outliers"), y = "") +
    annotate("text", x = x_max, y = Inf, label = paste("EDF: ", edf, "\np-value: ", p_value_text, sep = ""),
             hjust = 1, vjust = 1.2, size = 4, color = "black") +
    theme_minimal() +
    scale_y_continuous(limits = c(0, 1)) +  
    theme(axis.text.x = element_blank(),
          axis.title.x = element_blank(),
          axis.line.x = element_blank(),
          axis.ticks.x = element_blank())
  
  p2 <- ggplot(bdd_pred) +
    aes(x = "", y = .data[[var]]) +
    geom_boxplot(fill = "blue") +
    coord_flip() +
    ylab(x_label) + 
    xlab("") + 
    theme_minimal()
  
  p <- p1/p2 + plot_layout(ncol = 1, nrow = 2, heights = c(10, 1),
                           guides = 'collect')
  p
})|> set_names(POPs_group_outlier_bis)
rm(POPs_group_outlier_bis, pollutant_labels_bis, model)



## visu plots ----
gaam_results_PCB_DL <- wrap_plots(plot_base_gamm$PCB_DL, 
                                  plot_adjusted_gamm$PCB_DL, 
                                  plot_copollutant_gamm$PCB_DL, 
                                  plot_base_gamm_outlier$PCB_DL,
                                  plot_adjusted_gamm_outlier$PCB_DL, 
                                  plot_copollutant_gamm_outlier$PCB_DL,
                                  nrow = 2)

gaam_results_PCB_NDL <- wrap_plots(plot_base_gamm$PCB_NDL, 
                                   plot_adjusted_gamm$PCB_NDL, 
                                   plot_copollutant_gamm$PCB_NDL, 
                                   plot_base_gamm_outlier$PCB_NDL,
                                   plot_adjusted_gamm_outlier$PCB_NDL, 
                                   plot_copollutant_gamm_outlier$PCB_NDL,
                                   nrow = 2)

gaam_results_PCB_4 <- wrap_plots(plot_base_gamm$PCB_4, 
                                 plot_adjusted_gamm$PCB_4, 
                                 plot_base_gamm_outlier$PCB_4,
                                 plot_adjusted_gamm_outlier$PCB_4,
                                 nrow = 2)

gaam_results_OCP_HCB <- wrap_plots(plot_base_gamm$OCP_HCB, 
                                   plot_adjusted_gamm$OCP_HCB, 
                                   plot_copollutant_gamm$OCP_HCB, 
                                   plot_base_gamm_outlier$OCP_HCB,
                                   plot_adjusted_gamm_outlier$OCP_HCB, 
                                   plot_copollutant_gamm_outlier$OCP_HCB,
                                   nrow = 2)

gaam_results_ΣDDT <- wrap_plots(plot_base_gamm$ΣDDT, 
                                plot_adjusted_gamm$ΣDDT, 
                                plot_copollutant_gamm$ΣDDT, 
                                plot_base_gamm_outlier$ΣDDT,
                                plot_adjusted_gamm_outlier$ΣDDT, 
                                plot_copollutant_gamm_outlier$ΣDDT,
                                nrow = 2)

gaam_results_OCP_β_HCH <- wrap_plots(plot_base_gamm$OCP_β_HCH, 
                                     plot_adjusted_gamm$OCP_β_HCH, 
                                     plot_copollutant_gamm$OCP_β_HCH, 
                                     plot_base_gamm_outlier$OCP_β_HCH,
                                     plot_adjusted_gamm_outlier$OCP_β_HCH, 
                                     plot_copollutant_gamm_outlier$OCP_β_HCH,
                                     nrow = 2)

gaam_results_Σchlordane <- wrap_plots(plot_base_gamm$Σchlordane, 
                                      plot_adjusted_gamm$Σchlordane, 
                                      plot_copollutant_gamm$Σchlordane, 
                                      plot_base_gamm_outlier$Σchlordane,
                                      plot_adjusted_gamm_outlier$Σchlordane, 
                                      plot_copollutant_gamm_outlier$Σchlordane,
                                      nrow = 2)

gaam_results_ΣPBDE <- wrap_plots(plot_base_gamm$ΣPBDE, 
                                 plot_adjusted_gamm$ΣPBDE, 
                                 plot_copollutant_gamm$ΣPBDE, 
                                 plot_base_gamm_outlier$ΣPBDE,
                                 plot_adjusted_gamm_outlier$ΣPBDE, 
                                 plot_copollutant_gamm_outlier$ΣPBDE,
                                 nrow = 2)


## plot metanalysis + danish ----
results_danish <- 
  results_POPs_ALS_occurrence$main$main_results |> 
  filter(model %in% c("base_quart", "adjusted_quart")) |> 
  select(explanatory = variable, model, term = df, OR, "95%CI", "p-value" = p.value, 
         "p-value_raw" = "p.value_raw", "lower_CI", "upper_CI") |>
  mutate(model = str_replace(model, "_quart", ""), 
         term = fct_recode(term, 
                           "Quartile 2" = "2",
                           "Quartile 3" = "3",
                           "Quartile 4" = "4"), 
         analysis = "Danish")
metaanalysis_quart <- metaanalysis_quart |>
  mutate(analysis = "Metanalysis")

total <- bind_rows(results_danish, metaanalysis_quart)


plot_quart_totale <- total %>% 
  filter(!explanatory == "ΣPBDE") |>
  mutate(`p-value_shape` = ifelse(`p-value_raw`<0.05, "p-value<0.05", "p-value≥0.05"), 
         model = fct_recode(model, 
                            "Adjusted model" = "adjusted",
                            "Base model" = "base"),
         model = fct_relevel(model, 'Base model', 'Adjusted model'), 
         term = fct_relevel(term, "Quartile 4", "Quartile 3", "Quartile 2" ), 
         explanatory = fct_recode(explanatory, 
                                  "Most\nprevalent\nPCBs" = "PCB_4",
                                  "Dioxin-like\nPCBs" = "PCB_DL",
                                  "Non-dioxin-\nlike PCBs" = "PCB_NDL",
                                  "β-HCH" = "OCP_β_HCH", 
                                  "HCB" = "OCP_HCB"), 
         explanatory = fct_relevel(explanatory, 
                                   "Dioxin-like\nPCBs", "Non-dioxin-\nlike PCBs", "Most\nprevalent\nPCBs", "HCB", "ΣDDT", "β-HCH", "Σchlordane")) |>
  ggplot(aes(x = term, y = OR, ymin = lower_CI, ymax = upper_CI, color = `p-value_shape`, shape = analysis)) +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.5) +  
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  
  facet_grid(rows = dplyr::vars(explanatory), cols = dplyr::vars(model), switch = "y") +  
  scale_color_manual(values = c("p-value<0.05" = "red", "p-value≥0.05" = "black")) +
  labs(x = "POPs", y = "Odds Ratio (OR)", color = "p-value", shape = "Analysis") +
  theme_lucid() +
  theme(strip.text = element_text(face = "bold"), 
        legend.position = "bottom", 
        strip.text.y = element_text(hjust = 0.5)) +
  coord_flip()



## export ----
ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_PCB_DL.tiff",
  gaam_results_PCB_DL,
  height = 8,
  width = 10,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_PCB_NDL.tiff",
  gaam_results_PCB_NDL,
  height = 8,
  width = 10,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_PCB_4.tiff",
  gaam_results_PCB_4,
  height = 5,
  width = 7,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_OCP_HCB.tiff",
  gaam_results_OCP_HCB,
  height = 8,
  width = 10,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_ΣDDT.tiff",
  gaam_results_ΣDDT,
  height = 8,
  width = 10,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_OCP_β_HCH.tiff",
  gaam_results_OCP_β_HCH,
  height = 8,
  width = 10,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_Σchlordane.tiff",
  gaam_results_Σchlordane,
  height = 8,
  width = 10,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/gaam_results_ΣPBDE.tiff",
  gaam_results_ΣPBDE,
  height = 8,
  width = 10,
  units = "in")


ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/plot_metaanalysis_quart.tiff",
  plot_metaanalysis_quart,
  height = 8,
  width = 6,
  units = "in")


ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/plot_quart_totale.tiff",
  plot_quart_totale,
  height = 8,
  width = 8,
  units = "in")



ggsave(
  "~/Documents/POP_ALS_2025_02_03/team meeting presentation 04.28.2025/POPs_boxplot_comp.tiff",
  POPs_boxplot_comp,
  height = 5,
  width = 8,
  units = "in")




# AAN presentations - 2 mars 2026 ----
## Figure 1 - Descriptive figure of NEFL distribution (density and boxplots) ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/2.6_analyses_proteomic_ALS_occurrence.R", echo=TRUE)

figure_1 <-   bdd_danish |>                                                     # densityplot all prot
  filter(match != 159) |>
  select(proteomic_neuro_explo_NEFL, als) |>
  mutate(als = factor(as.character(als)), 
         als = fct_recode(als, "Controls\n(n=330)" = "0", "Cases\n(n=165)" = "1")) |>
  ggplot() +
  aes(x = proteomic_neuro_explo_NEFL, fill = als) +
  geom_density(alpha = 0.4) +
  scale_fill_hue(direction = -1) + 
  scale_x_continuous(limits = c(1, 5)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(y = "Density", fill = "ALS") +
  theme_minimal() +
  theme(axis.title.x = element_blank(), 
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank(), 
        axis.title.y = element_text(size = 16), 
        axis.text.y = element_text(size = 16),
        legend.text = element_text(size = 14), 
        title = element_text(size = 16)) +
  
  
  bdd_danish |>                                                                 # boxplot all prot
  filter(match != 159) |>
  select(proteomic_neuro_explo_NEFL, als) |>
  mutate(als = factor(as.character(als)), 
         als = fct_recode(als, "Controls" = "0", "Cases" = "1")) |>
  ggplot() +
  aes(x = proteomic_neuro_explo_NEFL, fill = als) +
  geom_boxplot(alpha = 0.4) +
  scale_fill_hue(direction = -1) +
  scale_x_continuous(limits = c(1, 5)) +
  labs(x = "Neurofilament light polypeptide (NPX)", fill = "ALS") +
  theme_lucid() +
  theme(legend.position = "none", 
        axis.text.y = element_blank(), 
        axis.title.x = element_text(size = 16), 
        axis.text.x = element_text(size = 16)) +
  
  plot_layout(heights = c(5, 1), ncol = 1)


## Figure 2 - Base and adjusted logistic regressions (ALS risk) ----
figure_2 <- 
  results_proteomic_ALS_occurrence$main$main_results |>
  filter(analysis %in% c("sensi_1", 
                         "sensi_2", 
                         #"sensi_1_3", 
                         "sensi_1_3_4", "sensi_1_3_5", 
                         "sensi_1_7_female", "sensi_1_7_male"), 
         term == "Continuous", 
         explanatory == "NEFL", 
         model == "adjusted") |> 
  mutate(signif = ifelse(p_value_raw<0.05, "p-value<0.05", "p-value≥0.05"), 
         analysis = fct_recode(analysis, 
                               "All cases and\ncontrols (n=495)" = "sensi_1",
                               "Years to ALS < 5 years\n (n=51)" = "sensi_2",
                               #"Filtered to\nfollow-up > 5 years\n (n=444)" = "sensi_1_3",
                               "Years to ALS\nbetween 5 and 14.6 years\n(n=225)" = "sensi_1_3_4",
                               "Years to ALS > 14.6 years\n (n=219)" = "sensi_1_3_5", 
                               "Females (n=192)" = "sensi_1_7_female", 
                               "Males (n=303)" = "sensi_1_7_male"), 
         analysis = fct_relevel(analysis, 
                                "All cases and\ncontrols (n=495)", 
                                "Years to ALS < 5 years\n (n=51)", 
                                #"Filtered to\nfollow-up > 5 years\n (n=444)", 
                                "Years to ALS\nbetween 5 and 14.6 years\n(n=225)",
                                "Years to ALS > 14.6 years\n (n=219)", 
                                "Females (n=192)",
                                "Males (n=303)")) |> 
  ggplot(aes(x = explanatory, y = OR_raw, ymin = lower_CI, ymax = upper_CI)) +
  geom_pointrange(size = 0.5) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  
  facet_grid(rows = dplyr::vars(analysis),  switch = "y") +   
  labs(y = "Odd Ratios") + 
  scale_x_discrete(labels = NULL) +
  theme_lucid() +
  theme(axis.text.x = element_text(size = 18, face = "bold", color = "black"), 
        axis.title.x = element_text(size = 18, face = "bold", color = "black"), 
        legend.position = "bottom", 
        strip.text.y.left = element_text(hjust = 0.5, vjust = 0.5, angle = 0, face = "bold", size = 18, color = "black"), 
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank()) +
  coord_flip()


## Figure 3 ----
ratios_sensi_1 <- 
  bdd_danish |>
  mutate(
    proteomic_neuro_explo_NEFL = ifelse(match == 159, NA, proteomic_neuro_explo_NEFL)) |>
  group_by(match) |>
  summarise(
    ratio_proteomic_neuro_explo_NEFL = proteomic_neuro_explo_NEFL[als == 1] / mean(proteomic_neuro_explo_NEFL[als == 0]),
    follow_up = unique(follow_up[als == 1])) |>
  ungroup() |> 
  mutate(follow_up_neg = -follow_up, 
         follow_up_neg = follow_up_neg/12)

# Visualisation avec courbe LOESS
figure_3 <- 
  ggplot(ratios_sensi_1, aes(x = follow_up_neg, y = ratio_proteomic_neuro_explo_NEFL)) +
  geom_point(alpha = 0.6, color = "darkblue") +
  geom_smooth(method = "loess", se = TRUE, color = "red", span = 0.75) +
  geom_hline(yintercept = 1, color = "black") +  
  labs(
    x = "Time to ALS diagnosis (years)",
    y = "Ratio of NfL in cases and\nmatched controls") +
  theme_lucid() + 
  theme(axis.text = element_text(size = 18, colour = "black", face = "bold"), 
        axis.title = element_text(size = 18, colour = "black", face = "bold")) 
rm(ratios_sensi_1)


## Figure 4 ----
figure_4 <- 
  additional_analysis_4_figure_unadjusted_color + 
  labs(title = "") + 
  theme_lucid() +
  theme(axis.title = element_text(size = 18, colour = "black", face = "bold"),
        axis.text = element_text(size = 18, colour = "black", face = "bold"), 
        legend.text = element_text(size = 18, colour = "black", face = "bold"), 
        legend.position = "bottom") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 


ggsave(                                                                         # NfL descriptive figure 
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/4. AAN_annual_meeting_2026/figure_1.jnp",
  figure_1,
  height = 5,
  width = 10,
  units = "in", 
  dpi = 300,
  device = "jpeg",
  quality = 100)

ggsave(                                                                         # Forest plots of logistic regressions results (ALS risk)
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/4. AAN_annual_meeting_2026/figure_2.tiff",
  figure_2,
  height = 6,
  width = 8,
  units = "in", 
  dpi = 300,
  device = "tiff")

ggsave(                                                                         # LOESS curve of NfL ratios depending on time to diagnosis
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/4. AAN_annual_meeting_2026/figure_3.tiff",
  figure_3,
  height = 5,
  width = 8,
  units = "in", 
  dpi = 300,
  device = "tiff")

ggsave(                                                                         # AUC curve
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/4. AAN_annual_meeting_2026/figure_4.tiff",
  figure_4,
  height = 9,
  width = 12,
  units = "in", 
  dpi = 300,
  device = "tiff")


# ISEE 2026 ----
source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")
results_descriptive <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.1_results_descriptive.rds")
results_POPs_ALS_survival <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.3_results_POPs_ALS_survival.rds")

## heatmap ----
dev.off()
# Augmentation de la largeur (width) de 130 à 160 mm pour donner de l'air à droite
tiff(filename = "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/5. ISEE_2026/heatmap.tiff", 
     units = "mm", width = 140, height = 130, res = 300)
corrplot(results_descriptive$danish$POPs_heatmap_danish_cases_group, 
         method = 'color', 
         type = "lower", 
         tl.col = 'black', 
         tl.srt = 45, 
         tl.cex = 1.1,       # Grossit les noms de variables (passé de 0.85 à 1.1)
         cl.pos = 'b',
         cl.lim = c(-1, 1),
         cl.length = 3,
         cl.ratio = 0.15,
         cl.offset = 0.5,
         cl.cex = 1.1,       # Grossit le texte de la légende (-1, 0, 1)
         mar = c(3, 1, 1, 1),# Légèrement augmenté la marge du bas pour le texte plus grand
         col = rev(COL2(diverging = "RdYlBu")))

dev.off()

## forest plots ----
figure_2 <- 
  results_POPs_ALS_survival$main_analysis$main_results_POPs_ALS_survival |>
  filter(term == "Continuous") |>
  filter(analysis %in% c("main", "sensi_1")) |>
  filter(model %in% c("adjusted", "ERS")) |>
  mutate(explanatory = factor(explanatory, levels = c(POPs_group_labels, "Environmental risk score" = "ERS_score_from_elastic_net_sensi_1")),
         explanatory = fct_rev(explanatory),
         explanatory = fct_recode(explanatory, !!!c(POPs_group_labels, "Environmental risk score" = "ERS_score_from_elastic_net_sensi_1"))) |>
  arrange(explanatory) |> 
  ggplot(aes(x = explanatory, y = HR_raw, ymin = lower_CI, ymax = upper_CI)) +
  geom_pointrange(size = 0.5) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  
  labs(x = "POPs", y = "Hazard Ratio (HR)") +
  theme_lucid() +
  theme(strip.text = element_text(face = "bold"), 
        legend.position = "bottom", 
        strip.text.y = element_text(hjust = 0.5)) +
  coord_flip()


## survival curves ----
figure_3 <- results_POPs_ALS_survival$sensi1$figure_survival_poly

figure_3 <- 
  newdata |>
  ggplot(aes(x = t,
             y = survival,
             color = factor(ERS_score_from_elastic_net_sensi_1_sd))) +
  geom_line(size = 1.2) +
  geom_segment(data = median_surv,
               aes(x = 0, xend = t,
                   y = 0.5, yend = 0.5,
                   color = factor(ERS_score_from_elastic_net_sensi_1_sd)),
               linetype = "dashed",
               show.legend = FALSE) +
  geom_segment(data = median_surv,
               aes(x = t, xend = t,
                   y = 0, yend = 0.5,
                   color = factor(ERS_score_from_elastic_net_sensi_1_sd)),
               linetype = "dashed",
               show.legend = FALSE) +
  # scale_x_continuous(breaks = x_breaks,
  #                    labels = x_labels) +
  labs(x = "Months since diagnosis",
       y = "Survival probability",
       color = "Environmental risk score (ERS)") +
  scale_color_manual(values = c("blue", "red"),
                     labels = c("Mean ERS", "+1 SD ERS")) +
  theme_minimal() +
  theme(legend.position = "bottom")

## export ----
ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/5. ISEE_2026/forestplot.tiff",
  figure_2,
  height = 4,
  width = 6,
  units = "in")

ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/5. ISEE_2026/survival curve.tiff",
  figure_3,
  height = 3,
  width = 5, 
  units = "in")


# ALS/MND annual international meeting ---- 
source("~/Documents/POP_ALS_2025_02_03/1_codes/1_data_loading.R")
results_descriptive <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.1_results_descriptive.rds")
results_proteomic_ALS_occurrence <- readRDS("~/Documents/POP_ALS_2025_02_03/2_output/2.6.1_results_proteomic_ALS_occurrence.rds")


## Figure 1 - Base and adjusted logistic regressions (ALS risk) ----
figure_1 <- 
  results_proteomic_ALS_occurrence$main$main_results |>
  filter(analysis %in% c("sensi_1", 
                         "sensi_2", 
                         #"sensi_1_3", 
                         "sensi_1_3_4", "sensi_1_3_5", 
                         "sensi_1_7_female", "sensi_1_7_male"), 
         term == "Continuous", 
         explanatory == "NEFL", 
         model == "adjusted") |> 
  mutate(across(c(OR_raw, lower_CI, upper_CI), as.numeric), 
         signif = ifelse(p_value_raw<0.05, "p-value<0.05", "p-value≥0.05"), 
         analysis = fct_recode(analysis, 
                               "All cases and\ncontrols (165 cases/330 controls)" = "sensi_1",
                               "Years to ALS < 5 years\n (17 cases/34 controls)" = "sensi_2",
                               #"Filtered to\nfollow-up > 5 years\n (n=444)" = "sensi_1_3",
                               "Years to ALS\nbetween 5 and 14.6 years\n(75 cases/150 controls)" = "sensi_1_3_4",
                               "Years to ALS > 14.6 years\n (73 cases/146 controls)" = "sensi_1_3_5", 
                               "Females\n(64 cases/128 controls)" = "sensi_1_7_female", 
                               "Males\n(101 cases/202 controls)" = "sensi_1_7_male"), 
         analysis = fct_relevel(analysis, 
                                "All cases and\ncontrols (165 cases/330 controls)", 
                                "Years to ALS < 5 years\n (17 cases/34 controls)", 
                                #"Filtered to\nfollow-up > 5 years\n (n=444)", 
                                "Years to ALS\nbetween 5 and 14.6 years\n(75 cases/150 controls)",
                                "Years to ALS > 14.6 years\n (73 cases/146 controls)", 
                                "Females\n(64 cases/128 controls)",
                                "Males\n(101 cases/202 controls)")) |> 
  ggplot(aes(x = explanatory, y = OR_raw, ymin = lower_CI, ymax = upper_CI)) +
  geom_pointrange(size = 0.5) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  
  facet_grid(rows = dplyr::vars(analysis),  switch = "y") +   
  labs(y = "Odd Ratios") + 
  scale_x_discrete(labels = NULL) +
  theme_lucid() +
  theme(axis.text.x = element_text(size = 18, face = "bold", color = "black"), 
        axis.title.x = element_text(size = 18, face = "bold", color = "black"), 
        legend.position = "bottom", 
        strip.text.y.left = element_text(hjust = 0.5, vjust = 0.5, angle = 0, face = "bold", size = 18, color = "black"), 
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank()) +
  coord_flip()

## Figure 2 ----
ratios_sensi_1 <- 
  bdd_danish |>
  mutate(
    proteomic_neuro_explo_NEFL = ifelse(match == 159, NA, proteomic_neuro_explo_NEFL)) |>
  group_by(match) |>
  summarise(
    ratio_proteomic_neuro_explo_NEFL = proteomic_neuro_explo_NEFL[als == 1] / mean(proteomic_neuro_explo_NEFL[als == 0]),
    follow_up = unique(follow_up[als == 1])) |>
  ungroup() |> 
  mutate(follow_up_neg = -follow_up, 
         follow_up_neg = follow_up_neg/12)

# Visualisation avec courbe LOESS
figure_2 <- 
  ggplot(ratios_sensi_1, aes(x = follow_up_neg, y = ratio_proteomic_neuro_explo_NEFL)) +
  geom_point(alpha = 0.6, color = "darkblue") +
  geom_smooth(method = "loess", se = TRUE, color = "red", span = 0.75) +
  geom_hline(yintercept = 1, color = "black") +  
  labs(
    x = "Time to ALS diagnosis (years)",
    y = "Ratio of NfL in cases to\nmatched controls") +
  theme_lucid() + 
  theme(axis.text = element_text(size = 18, colour = "black", face = "bold"), 
        axis.title = element_text(size = 18, colour = "black", face = "bold")) 
rm(ratios_sensi_1)


## Figure 3 ----

## NfL AUC, sensi, speci ----
### All data, unadjusted ----
roc_NfL_all <- roc(
  response = bdd_danish_sensi_1$als,
  predictor = bdd_danish_sensi_1$proteomic_neuro_explo_NEFL,
  levels = c(0, 1), 
  direction = "<")

auc(roc_NfL_all)
ci.auc(roc_NfL_all)

youden_NfL_all <- coords(             # youden = J=Se+Sp−1 donc rapporte 3 memes valeurs youden. donc il vaut mieux choisir celle avec la meilleur sensibilité (ne pas rater des ALS) 
  roc_NfL_all,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity")) |>
  as.data.frame()

youden_best_NfL_all <- 
  youden_NfL_all |>
  slice_max(sensitivity, n = 1)

### All data, adjusted ----
model_adjusted_all <- clogit(
  als ~ proteomic_neuro_explo_NEFL + strata(match) + smoking_2cat_i + bmi,
  data = bdd_danish_sensi_1)

bdd_danish_sensi_1$pred_adjusted_all <- predict(model_adjusted_all, type = "lp")

roc_NfL_all_adjusted <- 
  roc(
    response = bdd_danish_sensi_1$als, 
    predictor = bdd_danish_sensi_1$pred_adjusted_all, 
    direction = "<")

auc(roc_NfL_all_adjusted)
ci.auc(roc_NfL_all_adjusted)

youden_NfL_all_adjusted <- coords(
  roc_NfL_all_adjusted,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"))

youden_NfL_all_adjusted



### Follow-up < 5 years, unadjusted ----
roc_NfL_sensi_2 <- roc(
  response = bdd_danish_sensi_2$als,
  predictor = bdd_danish_sensi_2$proteomic_neuro_explo_NEFL,
  levels = c(0, 1), 
  direction = "<")

auc(roc_NfL_sensi_2)
ci.auc(roc_NfL_sensi_2)

youden_NfL_sensi_2 <- coords(             # youden = J=Se+Sp−1 donc rapporte 3 memes valeurs youden. donc il vaut mieux choisir celle avec la meilleur sensibilité (ne pas rater des ALS) 
  roc_NfL_sensi_2,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity")) |>
  as.data.frame()

youden_best_NfL_sensi_2 <- 
  youden_NfL_sensi_2 |>
  slice_max(sensitivity, n = 1)

### Follow-up < 5 years, adjusted ----
model_adjusted_sensi_2 <- clogit(
  als ~ proteomic_neuro_explo_NEFL + strata(match) + smoking_2cat_i + bmi,
  data = bdd_danish_sensi_2)

bdd_danish_sensi_2$pred_adjusted_sensi_2 <- predict(model_adjusted_sensi_2, type = "lp")

roc_NfL_sensi_2_adjusted <- 
  roc(
    response = bdd_danish_sensi_2$als, 
    predictor = bdd_danish_sensi_2$pred_adjusted_sensi_2, 
    direction = "<")

auc(roc_NfL_sensi_2_adjusted)
ci.auc(roc_NfL_sensi_2_adjusted)

youden_NfL_sensi_2_adjusted <- coords(
  roc_NfL_sensi_2_adjusted,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"))

youden_NfL_sensi_2_adjusted


### Follow-up > 5 years, unadjusted ----
roc_NfL_sensi_1_3 <- roc(
  response = bdd_danish_sensi_1_3$als,
  predictor = bdd_danish_sensi_1_3$proteomic_neuro_explo_NEFL,
  levels = c(0, 1), 
  direction = "<")

auc(roc_NfL_sensi_1_3)
ci.auc(roc_NfL_sensi_1_3)

youden_NfL_sensi_1_3 <- coords(             # youden = J=Se+Sp−1 donc rapporte 3 memes valeurs youden. donc il vaut mieux choisir celle avec la meilleur sensibilité (ne pas rater des ALS) 
  roc_NfL_sensi_1_3,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity")) |>
  as.data.frame()

youden_best_NfL_sensi_1_3 <- 
  youden_NfL_sensi_1_3 |>
  slice_max(sensitivity, n = 1)

### Follow-up > 5 years, adjusted ----
model_adjusted_sensi_1_3 <- clogit(
  als ~ proteomic_neuro_explo_NEFL + strata(match) + smoking_2cat_i + bmi,
  data = bdd_danish_sensi_1_3)

bdd_danish_sensi_1_3$pred_adjusted_sensi_1_3 <- predict(model_adjusted_sensi_1_3, type = "lp")

roc_NfL_sensi_1_3_adjusted <- 
  roc(
    response = bdd_danish_sensi_1_3$als, 
    predictor = bdd_danish_sensi_1_3$pred_adjusted_sensi_1_3, 
    direction = "<")

auc(roc_NfL_sensi_1_3_adjusted)
ci.auc(roc_NfL_sensi_1_3_adjusted)

youden_NfL_sensi_1_3_adjusted <- coords(
  roc_NfL_sensi_1_3_adjusted,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"))

youden_NfL_sensi_1_3_adjusted


### Follow-up > 5 years and < 14.6 years, unadjusted ----
roc_NfL_sensi_1_3_4 <- roc(
  response = bdd_danish_sensi_1_3_4$als,
  predictor = bdd_danish_sensi_1_3_4$proteomic_neuro_explo_NEFL,
  levels = c(0, 1), 
  direction = "<")

auc(roc_NfL_sensi_1_3_4)
ci.auc(roc_NfL_sensi_1_3_4)


youden_NfL_sensi_1_3_4 <- coords(             # youden = J=Se+Sp−1 donc rapporte 3 memes valeurs youden. donc il vaut mieux choisir celle avec la meilleur sensibilité (ne pas rater des ALS) 
  roc_NfL_sensi_1_3_4,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity")) |>
  as.data.frame()

youden_best_NfL_sensi_1_3_4 <- 
  youden_NfL_sensi_1_3_4 |>
  slice_max(sensitivity, n = 1)


### Follow-up > 5 years and < 14.6 years, adjusted ----
model_adjusted_sensi_1_3_4 <- clogit(
  als ~ proteomic_neuro_explo_NEFL + strata(match) + smoking_2cat_i + bmi,
  data = bdd_danish_sensi_1_3_4)

bdd_danish_sensi_1_3_4$pred_adjusted_sensi_1_3_4 <- predict(model_adjusted_sensi_1_3_4, type = "lp")

roc_NfL_sensi_1_3_4_adjusted <- 
  roc(
    response = bdd_danish_sensi_1_3_4$als, 
    predictor = bdd_danish_sensi_1_3_4$pred_adjusted_sensi_1_3_4, 
    direction = "<")

auc(roc_NfL_sensi_1_3_4_adjusted)
ci.auc(roc_NfL_sensi_1_3_4_adjusted)

youden_NfL_sensi_1_3_4_adjusted <- coords(
  roc_NfL_sensi_1_3_4_adjusted,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"))

youden_NfL_sensi_1_3_4_adjusted


### Follow-up > 14.6 years, unadjusted ----
roc_NfL_sensi_1_3_5 <- roc(
  response = bdd_danish_sensi_1_3_5$als,
  predictor = bdd_danish_sensi_1_3_5$proteomic_neuro_explo_NEFL,
  levels = c(0, 1), 
  direction = "<")

auc(roc_NfL_sensi_1_3_5)
ci.auc(roc_NfL_sensi_1_3_5)

youden_NfL_sensi_1_3_5 <- coords(             # youden = J=Se+Sp−1 donc rapporte 3 memes valeurs youden. donc il vaut mieux choisir celle avec la meilleur sensibilité (ne pas rater des ALS) 
  roc_NfL_sensi_1_3_5,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity")) |>
  as.data.frame()

youden_best_NfL_sensi_1_3_5 <- 
  youden_NfL_sensi_1_3_5 |>
  slice_max(sensitivity, n = 1)



### Follow-up > 14.6 years, adjusted ----
model_adjusted_sensi_1_3_5 <- clogit(
  als ~ proteomic_neuro_explo_NEFL + strata(match) + smoking_2cat_i + bmi,
  data = bdd_danish_sensi_1_3_5)

bdd_danish_sensi_1_3_5$pred_adjusted_sensi_1_3_5 <- predict(model_adjusted_sensi_1_3_5, type = "lp")

roc_NfL_sensi_1_3_5_adjusted <- 
  roc(
    response = bdd_danish_sensi_1_3_5$als, 
    predictor = bdd_danish_sensi_1_3_5$pred_adjusted_sensi_1_3_5, 
    direction = "<")

auc(roc_NfL_sensi_1_3_5_adjusted)
ci.auc(roc_NfL_sensi_1_3_5_adjusted)

youden_NfL_sensi_1_3_5_adjusted <- coords(
  roc_NfL_sensi_1_3_5_adjusted,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"))

youden_NfL_sensi_1_3_5_adjusted




#### unadjusted_color ----
label_main_analysis <- 
  paste0("All cases and controls\n", 
         "AUC = ", round(auc(roc_NfL_all), 2), 
         "\nOptimal NfL cut-off: ", round(youden_best_NfL_all["threshold"], 2), 
         "\n(sensitivity: ", round(youden_best_NfL_all["sensitivity"], 2), 
         " and specificity: ", round(youden_best_NfL_all["specificity"], 2), ")\n")

label_sensi_2 <- 
  paste0("Years to ALS diagnosis < 5 years\n", 
         "AUC = ", round(auc(roc_NfL_sensi_2), 2), 
         "\nOptimal NfL cut-off: ", round(youden_best_NfL_sensi_2["threshold"], 2), 
         "\n(sensitivity: ", round(youden_best_NfL_sensi_2["sensitivity"], 2), 
         " and specificity: ", round(youden_best_NfL_sensi_2["specificity"], 2), ")\n")

label_sensi_1_3_4 <- 
  paste0("Years to ALS diagnosis between 5-14.6 years\n", 
         "AUC = ", round(auc(roc_NfL_sensi_1_3_4), 2), 
         "\nOptimal NfL cut-off: ", round(youden_best_NfL_sensi_1_3_4["threshold"], 2), 
         "\n(sensitivity: ", round(youden_best_NfL_sensi_1_3_4["sensitivity"], 2), 
         " and specificity: ", round(youden_best_NfL_sensi_1_3_4["specificity"], 2), ")\n")

label_sensi_1_3_5 <- 
  paste0("Years to ALS diagnosis > 14.6 years\n", 
         "AUC = ", round(auc(roc_NfL_sensi_1_3_5), 2), 
         "\nOptimal NfL cut-off: ", round(youden_best_NfL_sensi_1_3_5["threshold"], 2), 
         "\n(sensitivity: ", round(youden_best_NfL_sensi_1_3_5["sensitivity"], 2), 
         " and specificity: ", round(youden_best_NfL_sensi_1_3_5["specificity"], 2), ")\n")



figure_3_a <- ggroc(
  list(
    #label_main_analysis = roc_NfL_all_adjusted,
    label_sensi_2 = roc_NfL_sensi_2_adjusted
    #label_sensi_1_3_4 = roc_NfL_sensi_1_3_4_adjusted,
    #label_sensi_1_3_5 = roc_NfL_sensi_1_3_5_adjusted
    ) |>
    setNames(c(
      #label_main_analysis,
      label_sensi_2
      #label_sensi_1_3_4,
      #label_sensi_1_3_5
      )),
  legacy.axes = TRUE,
  aes = c("color"), 
  linewidth = 2) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey50") +
  labs(
    x = "1 − Specificity",
    y = "Sensitivity", 
    color = "") +
  scale_color_manual(values = setNames(c("#F8766D"),
                                       names(list(
                                         #label_main_analysis = roc_NfL_all_adjusted,
                                         label_sensi_2 = roc_NfL_sensi_2_adjusted
                                         #label_sensi_1_3_4 = roc_NfL_sensi_1_3_4_adjusted, 
                                         #label_sensi_1_3_5 = roc_NfL_sensi_1_3_5_adjusted
                                       ) |>
                                         setNames(c(
                                           #label_main_analysis,
                                           label_sensi_2
                                           #label_sensi_1_3_4, 
                                           #label_sensi_1_3_5
                                         ))))) +
  theme_lucid() +
  theme(axis.title = element_text(size = 20, color = "black", face = "bold"),
        axis.text = element_text(size = 20, color = "black", face = "bold"), 
        legend.text = element_text(size = 20, color = "black", face = "bold"), 
        legend.position = "none") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 

figure_3_b <- ggroc(
  list(
    #label_main_analysis = roc_NfL_all_adjusted,
    label_sensi_2 = roc_NfL_sensi_2_adjusted, 
    label_sensi_1_3_4 = roc_NfL_sensi_1_3_4_adjusted
    #label_sensi_1_3_5 = roc_NfL_sensi_1_3_5_adjusted
  ) |>
    setNames(c(
      #label_main_analysis,
      label_sensi_2, 
      label_sensi_1_3_4
      #label_sensi_1_3_5
    )),
  legacy.axes = TRUE,
  aes = c("color"), 
  linewidth = 2) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey50") +
  labs(
    x = "1 − Specificity",
    y = "Sensitivity", 
    color = "") +
  scale_color_manual(values = setNames(c("#F8766D", "#00BFC4"),
                                       names(list(
                                         #label_main_analysis = roc_NfL_all_adjusted,
                                         label_sensi_2 = roc_NfL_sensi_2_adjusted, 
                                         label_sensi_1_3_4 = roc_NfL_sensi_1_3_4_adjusted
                                         #label_sensi_1_3_5 = roc_NfL_sensi_1_3_5_adjusted
                                       ) |>
                                         setNames(c(
                                           #label_main_analysis,
                                           label_sensi_2, 
                                           label_sensi_1_3_4
                                           #label_sensi_1_3_5
                                         ))))) +
  theme_lucid() +
  theme(axis.title = element_text(size = 20, color = "black", face = "bold"),
        axis.text = element_text(size = 20, color = "black", face = "bold"), 
        legend.text = element_text(size = 20, color = "black", face = "bold"), 
        legend.position = "none") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 

figure_3_c <- ggroc(
  list(
    #label_main_analysis = roc_NfL_all_adjusted,
    label_sensi_2 = roc_NfL_sensi_2_adjusted, 
    label_sensi_1_3_4 = roc_NfL_sensi_1_3_4_adjusted, 
    label_sensi_1_3_5 = roc_NfL_sensi_1_3_5_adjusted
  ) |>
    setNames(c(
      #label_main_analysis,
      label_sensi_2, 
      label_sensi_1_3_4, 
      label_sensi_1_3_5
    )),
  legacy.axes = TRUE,
  aes = c("color"), 
  linewidth = 2) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey50") +
  labs(
    x = "1 − Specificity",
    y = "Sensitivity", 
    color = "") +
  scale_color_manual(values = setNames(c("#F8766D", "#00BFC4", "#7CAE00"),
                                       names(list(
                                         #label_main_analysis = roc_NfL_all_adjusted,
                                         label_sensi_2 = roc_NfL_sensi_2_adjusted, 
                                         label_sensi_1_3_4 = roc_NfL_sensi_1_3_4_adjusted, 
                                         label_sensi_1_3_5 = roc_NfL_sensi_1_3_5_adjusted
                                       ) |>
                                         setNames(c(
                                           #label_main_analysis,
                                           label_sensi_2, 
                                           label_sensi_1_3_4, 
                                           label_sensi_1_3_5
                                         ))))) +
  theme_lucid() +
  theme(axis.title = element_text(size = 20, color = "black", face = "bold"),
        axis.text = element_text(size = 20, color = "black", face = "bold"), 
        legend.text = element_text(size = 20, color = "black", face = "bold"), 
        legend.position = "none") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 



## Figure 4 ----
n_diseases <- length(unique(bdd_danish$c_diag_name)) - 1
diag_levels <- setdiff(unique(bdd_danish$c_diag_name), "None")

figure_4 <- bdd_danish |>
  filter(match != 159) |>
  mutate(als_label = factor(als, levels = c(0, 1), labels = c("Controls", "Cases"))) |>
  ggplot(aes(x = als_label, y = proteomic_neuro_explo_NEFL)) +
  geom_violin(fill = "grey95", color = "grey50", alpha = 0.5, linewidth = 0.8) +
  geom_boxplot(width = 0.1, color = "grey30", outlier.shape = NA,
               alpha = 0.5, linewidth = 0.9) +
  geom_jitter(aes(color = c_diag_name, alpha = c_diag_name),
              width = 0.15, size = 3.5) +
  coord_cartesian(ylim = c(1, 5.1)) +
  scale_color_manual(values = c("None" = "grey30",
                                setNames(brewer.pal(min(n_diseases, 9), "Set1"),
                                         diag_levels))) +
  scale_alpha_manual(
    values = c("None" = 0.25, setNames(rep(1, n_diseases), diag_levels)),
    guide = "none") +
  guides(color = guide_legend(override.aes = list(size = 5, alpha = 1))) +
  theme_minimal(base_size = 20) +
  theme(
    axis.title.x = element_text(size = 22, face = "bold", margin = ggplot2::margin(t = 10)),
    axis.title.y = element_text(size = 22, face = "bold", margin = ggplot2::margin(r = 10)),
    axis.text    = element_text(size = 20, colour = "black"),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text  = element_text(size = 16),
    legend.key.height = unit(1.2, "lines"),
    panel.grid.minor = element_blank(),
    plot.margin = ggplot2::margin(10, 15, 10, 10)
  ) +
  labs(
    x = "ALS",
    y = "Neurofilament light polypeptide (NPX)",
    color = "Other neurological diagnoses")

rm(n_diseases, diag_levels)




ggsave(                                                                         # Forest plots of logistic regressions results (ALS risk)
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/7. ALS and MND international meeting Amsterdam 2026/figure_1.tiff",
  figure_1,
  height = 7,
  width = 10,
  units = "in", 
  dpi = 300,
  device = "tiff")

ggsave(                                                                         # LOESS curve of NfL ratios depending on time to diagnosis
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/7. ALS and MND international meeting Amsterdam 2026/figure_2.tiff",
  figure_2,
  height = 5,
  width = 8,
  units = "in", 
  dpi = 300,
  device = "tiff")

ggsave(                                                                         # AUC curve
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/7. ALS and MND international meeting Amsterdam 2026/figure_3_a.tiff",
  figure_3_a,
  height = 7,
  width = 11,
  units = "in", 
  dpi = 300,
  device = "tiff")

ggsave(                                                                         # AUC curve
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/7. ALS and MND international meeting Amsterdam 2026/figure_3_b.tiff",
  figure_3_b,
  height = 7,
  width = 11,
  units = "in", 
  dpi = 300,
  device = "tiff")

ggsave(                                                                         # AUC curve
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/7. ALS and MND international meeting Amsterdam 2026/figure_3_c.tiff",
  figure_3_c,
  height = 7,
  width = 11,
  units = "in", 
  dpi = 300,
  device = "tiff")


ggsave(
  "~/Documents/POP_ALS_2025_02_03/2_output/Oral presentations/7. ALS and MND international meeting Amsterdam 2026/figure_4_ppt.png",
  figure_4,
  width = 12, height = 6.75, units = "in", dpi = 300, bg = "white")

