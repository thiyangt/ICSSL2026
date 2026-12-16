library(dplyr)
library(tsibble)
library(feasts)
library(fabletools)

data_tsibble <- srilanka_weekly_data %>%
  mutate(
    yearweek = yearweek(start.date)
  ) %>%
  as_tsibble(
    key = district,
    index = yearweek
  )

# Extract all STL features for each district
features <- data_tsibble %>%
  features(cases,   feature_set(pkgs = "feasts"))

features
library(tidyverse)
write_csv(features, "results/features.csv")
