

# Prise en compte differences de proteins EPIC vs UK biobank ----
library(readxl)
library(tidyverse)
library(questionr)
library(gtsummary)
Olink_explore <- read_excel("~/Documents/Appels à projets/9. UK biobank access 2026/Olink Explore protein list.xltx")
Olink_target <- read_excel("~/Documents/Appels à projets/9. UK biobank access 2026/Olink Target 96 protein list.xltx")


test <- left_join(Olink_target, Olink_explore, by = c("UniProt ID", "Gene", "Protein name"))

