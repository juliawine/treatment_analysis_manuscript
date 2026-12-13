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
model_fwd <- lme(log(load) ~ treatment * before_after + location,
                 weights = varIdent(form = ~ 1|location),
                 random = ~1|site,
                 data = long_fwd)

# model with normal variance
model_equal_fwd <- lme(log(load) ~ treatment * before_after + location,
                       random = ~1|site, data = long_fwd)

# ---- residuals ----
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

# ---- fuel load calcs and statistics ----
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

# overall F test (treatment:time row is interaction)
anova(model_fwd, type = "marginal")

# create model without VRCN treatment
dat_noVRCN <- long_fwd %>%
  filter(treatment != "VR_Cable_none") %>%
  droplevels()

model_fwd_noVRCN <- update(model_fwd, data = dat_noVRCN)

# overall f test without VRCN treatment
anova(model_fwd_noVRCN, type = "marginal")

# emmeans/pairwise with VCN
# get emmeans for each treatment:time combination
emm_fwd <- emmeans(model_fwd, ~ treatment * before_after)

# pairwise differences in before-after change between treatments
trt_con_fwd <- contrast(emm_fwd, 
                        interaction = c("pairwise", "consec"), 
                        adjust = "mvt",
                        reverse = T) %>%
  summary(type = "response")%>%
  as_tibble()

# save the contrast object
trt_con_fwd <- contrast(emm_fwd,
                        interaction = c("pairwise", "consec"),
                        adjust = "mvt",
                        reverse = TRUE)

# get ratios, CIs, and p-values in one table
trt_con_fwd_tbl <- summary(trt_con_fwd,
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

# make table more readable
pairwise_fwd <- trt_con_fwd_tbl %>%
  mutate(
    Comparison = str_replace_all(treatment_pairwise, abbrev) %>%
      str_replace(" / ", " vs "),
    across(c(ratio, lower.CL, upper.CL, SE), ~ signif(.x, 2)),
    p.value = ifelse(p.value < 0.0001, "<0.0001", sprintf("%.3f", p.value))
  ) %>%
  select(Comparison,
         Ratio = ratio,
         `Lower CI` = lower.CL,
         `Upper CI` = upper.CL,
         `Adjusted p` = p.value,
         SE = SE)

# get in latex format
kable(pairwise_fwd, format = "latex", booktabs = TRUE)

# emmeans/pairwise comparisons without VRCN
# get emmeans for each treatment:time combination
emm_fwd_noVRCN <- emmeans(model_fwd_noVRCN, ~ treatment * before_after)

# pairwise differences in before-after change between treatments
trt_con_fwd_noVRCN <- contrast(emm_fwd_noVRCN, 
                               interaction = c("pairwise", "consec"), 
                               adjust = "mvt",
                               reverse = T) %>%
  summary(type = "response")%>%
  as_tibble()

# save the contrast object
trt_con_fwd_noVRCN <- contrast(emm_fwd_noVRCN,
                               interaction = c("pairwise", "consec"),
                               adjust = "mvt",
                               reverse = TRUE)

# get ratios, CIs, and p-values in one table
trt_con_fwd_tbl_noVRCN <- summary(trt_con_fwd_noVRCN,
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

# make table more readable
pairwise_fwd_noVRCN <- trt_con_fwd_tbl_noVRCN %>%
  mutate(
    Comparison = str_replace_all(treatment_pairwise, abbrev) %>%
      str_replace(" / ", " vs "),
    across(c(ratio, lower.CL, upper.CL, SE), ~ signif(.x, 2)),
    p.value = ifelse(p.value < 0.0001, "<0.0001", sprintf("%.3f", p.value))
  ) %>%
  select(Comparison,
         Ratio = ratio,
         `Lower CI` = lower.CL,
         `Upper CI` = upper.CL,
         `Adjusted p` = p.value,
         SE = SE)
# get in latex format
kable(pairwise_fwd_noVRCN, format = "latex", booktabs = TRUE)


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

# residuals plots
# dataframs of residuals
diag_df <- long_df_total %>%
  mutate(
    res_common = resid(model_equal_fwd, type = "pearson"),  # common variance
    res_loc    = resid(model_fwd, type = "pearson"),  # location-specific variance
    fit_final  = fitted(model_fwd),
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
ggsave("figS_residuals_fwd.png", fig_resid, width = 10, height = 7, dpi = 600)
