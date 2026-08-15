library(tidyverse)
library(here)
library(nlme)
library(emmeans)

source(here::here("Analyses/data_formatting.R"))

# ---- log before/after ----
# model with relaxed variance assumption for location
model_fwd <- lme(log(load) ~ treatment * before_after + location,
                 weights = varIdent(form = ~ 1|location),
                 random = ~1|site,
                 data = long_fwd)

# creating residuals
long_fwd <-  long_fwd %>% mutate(
  res = residuals(model_fwd, type = "pearson", scaled = T),
  fit = fitted(model_fwd)
)

# residuals vs. fitted
ggplot(long_fwd, aes(x = fit, y = res)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    title = "Residuals vs. Fitted Values",
    x = "Fitted values",
    y = "Standardized residuals"
  ) +
  theme_bw()

# residuals vs treatment
# variance different across treatments
qplot(
  x = treatment, y = res,
  color = location,
  shape = location,
  data = long_fwd,
  xlab = "Treatment",
  ylab = "Standardized Residuals",
  main = "Residuals vs Treatment by Location"
)

# residuals vs treatment
qplot(
  x = location, y = res,
  color = treatment,
  shape = treatment,
  data = long_fwd,
  xlab = "Location",
  ylab = "Standardized Residuals",
  main = "Residuals vs Location by Treatment"
)

# symmetry
ggplot(long_fwd, aes( x = res)) +
  geom_histogram() +
  theme_bw()


# change from before to after within each treatment on log scale, 
# back transformed to ratios on data scale
emm_treat_fwd <- emmeans(
  model_fwd,
  ~ treatment*before_after
) %>% contrast(., "consec", 
               simple = "before_after",
               reverse = T, 
               infer = T) %>%
  summary(type = "response") %>%
  mutate(percent_change = (ratio -1)*100,
         lower_per = (lower.CL-1)*100,
         upper_per = (upper.CL-1)*100) %>%
  as_tibble()

# Get emmeans for each treatment:time combination
emm_fwd <- emmeans(model_fwd, ~ treatment * before_after)

# pairwise differences in before-after change between treatments
trt_con_fwd <- contrast(emm_fwd, 
                        interaction = c("pairwise", "consec"), 
                        adjust = "mvt",
                        reverse = T) %>%
  summary(type = "response") %>%
  as_tibble()


# ---- additional comparisons ----
# analysis of treatments with only one observation
(
  obs_fwd <- df_change_all %>%
    filter(class %in% c("one_hr", "ten_hr", "hundred_hr"),
           treatment %in% c("Selection_Cable_basic","VR_Cable_basic")) %>%
    group_by(site, treatment) %>%
    summarise(
      load_2024 = sum(load_2024, na.rm = TRUE),
      load_2025 = sum(load_2025, na.rm = TRUE),
      load_diff = sum(load_diff, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(treatment) %>%
    summarise(
      load_2024 = mean(load_2024, na.rm = TRUE),
      load_2025 = mean(load_2025, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(load_diff = load_2025 - load_2024,
           percent_change = (load_2025/load_2024)-1)
)

# ---- plots ----
# 
# back-transformed ratios
g_ratio_fwd <- ggplot(emm_treat_fwd, aes(x = treatment, y = ratio)) +
  geom_point() +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower.CL,
                    ymax = upper.CL),
                width = 0.15,
                linewidth = 0.5)+
  labs(
    x = "Treatment",
    y = "Fuel load 2025 over fuel load 2024"
  ) +
  scale_x_discrete(labels = treatment_abbrev)+
  theme_bw(base_size = 16)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

g_ratio_fwd

