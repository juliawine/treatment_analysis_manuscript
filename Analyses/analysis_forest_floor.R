library(tidyverse)
library(here)
library(nlme)
library(emmeans)
library(stringr)
library(knitr)
library(dplyr)
library(patchwork)

source(here::here("Analyses/data_formatting.R"))

# ---- model log before/after ----
# model with relaxed variance assumption for location
model_ld <- lme(log(load) ~ treatment * before_after + location,
                 weights = varIdent(form = ~ 1|location),
                 random = ~1|site,
                 data = long_df_ld)

# model without relaxed variance
model_equal_ld <- lme(log(load) ~ treatment * before_after + location,
                       random = ~1|site, 
                      data = long_df_ld)

# ----- residuals -----
# creating residuals for relaxed variance model
long_df_ld <-  long_df_ld %>% mutate(
  res = residuals(model_ld, type = "pearson", scaled = T),
  fit = fitted(model_ld)
)

# residuals vs. fitted
ggplot(long_df_ld, aes(x = fit, y = res)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    title = "Residuals vs. Fitted Values",
    x = "Fitted values",
    y = "Standardized residuals"
  ) +
  theme_bw()

# residuals vs treatment
qplot(
  x = treatment, y = res,
  color = location,
  shape = location,
  data = long_df_ld,
  xlab = "Treatment",
  ylab = "Standardized Residuals",
  main = "Residuals vs Treatment by Location"
)

# residuals vs treatment
qplot(
  x = location, y = res,
  color = treatment,
  shape = treatment,
  data = long_df_ld,
  xlab = "Location",
  ylab = "Standardized Residuals",
  main = "Residuals vs Location by Treatment"
)

# symmetry
ggplot(long_df_ld, aes( x = res)) +
  geom_histogram() +
  theme_bw()

# ---- fuel load calcs and statistics ----
# change from before to after within each treatment on log scale, 
# back transformed to ratios on data scale
emm_treat_ld <- emmeans(
  model_ld,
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

# overall F test(treatment:time is the interaction)
anova(model_ld, type = "marginal")

# emmeans for each treatment:time combination
emm_ld <- emmeans(model_ld, ~ treatment * before_after)

# pairwise differences in before-after change between treatments
trt_con_ld <- contrast(emm_ld, 
         interaction = c("pairwise", "consec"),
         adjust = "mvt",
         reverse = T) %>%
  summary(type = "response")%>%
  as_tibble()

# getting pairwise comparison table
# save contrast object
trt_con_ld <- contrast(emm_ld,
                          interaction = c("pairwise", "consec"),
                          adjust = "mvt",
                          reverse = TRUE)

# get ratios, CIs, and p-values in one table
trt_con_ld_tbl <- summary(trt_con_ld,
                             infer = c(TRUE, TRUE),   # c(CIs, p-values)
                             type = "response") %>%
  as_tibble()

abbrev <- c("Selection_Ground_none"   = "SGN",
            "Selection_Ground_basic"  = "SGB",
            "Selection_Cable_none"    = "SCN",
            "VR_Ground_none"          = "VRGN",
            "VR_Ground_basic"         = "VRGB",
            "VR_Ground_pile_burn"     = "VRGPB",
            "VR_Cable_none"           = "VRCN")

# edit table to be more readable
pairwise_ld <- trt_con_ld_tbl %>%
  mutate(
    Comparison = str_replace_all(treatment_pairwise, abbrev) %>%
      str_replace(" / ", " vs "),
    across(c(ratio, lower.CL, upper.CL, SE), ~ round(.x, 2)),
    p.value = signif(p.value, 2)
  ) %>%
  select(Comparison,
         Ratio = ratio,
         `Lower CI` = lower.CL,
         `Upper CI` = upper.CL,
         `Adjusted p` = p.value,
         SE = SE)

# put table into latex format
kable(pairwise_ld, format = "latex", booktabs = TRUE)


# ---- additional comparisons ----
# absolute change in fuel load
emm_abs <- emmeans(model_ld, ~ treatment * before_after) %>%
  regrid(transform = "response") %>%
  contrast("consec",
           simple = "before_after",
           reverse = TRUE,
           infer = TRUE) %>%
  summary() %>%
  as_tibble()

# analysis of treatments with only one observation
(
  obs_ld <- df_change_all %>%
    filter(class %in% c("litter", "duff"),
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
g_ratio_ld <- ggplot(emm_treat_ld, aes(x = treatment, y = ratio)) +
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

g_ratio_ld


# residual plots
# dataframe of residuals
diag_df <- long_df_ld %>%
  mutate(
    res_common = resid(model_equal_ld, type = "pearson"),  # common variance
    res_loc    = resid(model_ld, type = "pearson"),  # location-specific variance
    fit_final  = fitted(model_ld),
    treatment_ab = factor(unname(abbrev[as.character(treatment)]),
                          levels = abbrev),
    location_lab = factor(ifelse(location == "Ft_Bragg", "Fort Bragg",
                                 as.character(location)),
                          levels = c("Humboldt", "Fort Bragg", "Mendocino"))
  )

loc_cols   <- c("Humboldt" = "#D55E00", "Fort Bragg" = "#009E73", "Mendocino" = "#0072B2")
loc_shapes <- c("Humboldt" = 16, "Fort Bragg" = 17, "Mendocino" = 15)
ylims      <- c(-2.5, 2.5)

# function for creating residuals graphs for both models
resid_by_trt <- function(res_col, subtitle) {
  ggplot(diag_df, aes(x = treatment_ab, y = .data[[res_col]],
                      color = location_lab, shape = location_lab)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(size = 2.2, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    scale_color_manual(name = "Location", values = loc_cols) +
    scale_shape_manual(name = "Location", values = loc_shapes) +
    coord_cartesian(ylim = ylims) +
    labs(x = "Treatment", y = "Standardized residuals", subtitle = subtitle) +
    theme_bw(base_size = 12)
}
 # individual residual plots
pa <- resid_by_trt("res_common", "Common residual variance")
pb <- resid_by_trt("res_loc",    "Location-specific residual variance")

pc <- ggplot(diag_df, aes(x = fit_final, y = res_loc)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(size = 2) +
  coord_cartesian(ylim = ylims) +
  labs(x = "Fitted values", y = "Standardized residuals",
       subtitle = "Final model: residuals vs. fitted values") +
  theme_bw(base_size = 12)

# combining residual plots into one
fig_resid <- (pa | pb) / (pc | guide_area()) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a")

fig_resid
ggsave("figS_residuals_ld.png", fig_resid, width = 10, height = 7, dpi = 600)

