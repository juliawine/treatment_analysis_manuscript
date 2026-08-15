library(tidyverse)
library(here)
library(nlme)
library(emmeans)
library(grid)
library(gridExtra)
library(gtable)
library(ggpattern)

source(here::here("Analyses/data_formatting.R"))


# ---- log model before/after ----

# model with relaxed variance assumption for location
model_total <- lme(log(load) ~ treatment * before_after + location,
                    weights = varIdent(form = ~ 1|location),
                    random = ~1|site,
                    data = long_df_total)

summary(model_total)

# creating residuals
long_df_total <-  long_df_total %>% mutate(
  res3 = residuals(model_total, type = "pearson", scaled = T),
  fit3 = fitted(model_total)
)

# residuals vs. fitted
ggplot(long_df_total, aes(x = fit3, y = res3)) +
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
  x = treatment, y = res3,
  color = location,
  shape = location,
  data = long_df_total,
  xlab = "Treatment",
  ylab = "Standardized Residuals",
  main = "Residuals vs Treatment by Location"
)

# residuals vs location
qplot(
  x = location, y = res3,
  color = treatment,
  data = long_df_total,
  xlab = "Location",
  ylab = "Standardized Residuals",
  main = "Residuals vs Location by Treatment"
)

# symmetry
ggplot(long_df_total, aes( x = res3)) +
  geom_histogram() +
  theme_bw()

# change from before to after within each treatment on log scale, 
# back transformed to ratios on data scale
emm_treat1 <- emmeans(
  model_total,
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

# emmeans for each treatment:time combination
emm_cb <- emmeans(model_total, ~ treatment * before_after)

# pairwise differences in before-after change between treatments
trt_con_total <- contrast(emm_cb, 
                          interaction = c("pairwise", "consec"), 
                          adjust = "mvt",
                          reverse = T) %>%
  summary(type = "response") %>%
  as_tibble()


# ---- additional comparisons ----
# absolute change in fuel load
emm_abs <- emmeans(model_total, ~ treatment * before_after) %>%
  regrid(transform = "response") %>%
  contrast("consec",
           simple = "before_after",
           reverse = TRUE,
           infer = TRUE) %>%
  summary() %>%
  as_tibble()

# final fuel load
emm_final <- emmeans(model_total, ~ treatment * before_after) %>%
  regrid(transform = "response") %>%
  summary() %>%
  as_tibble()

change_total %>%
  group_by(treatment) %>%
  summarise(mean_baseline = mean(load_2024))

# analysis of treatments with only one observation
(
obs <- df_change_all %>%
  filter(class == "total",
         treatment %in% c("Selection_Cable_basic","VR_Cable_basic")
         )
)

change_total %>%
  group_by(site_prep, silv) %>%
  summarise(mean = mean(load_2025))

# commercial thin analysis
# mean 2025 fuel load
df_change_thin %>%
  group_by(., class) %>%
  summarise(fuel_load = mean(load_2025),
            SD = sd(load_2025),
            .groups = "drop")

# trees - average, min, max height by canopy location and species
tree_data %>%
  filter(year == 2024,
         species %in% c("psme", "sese"),
         site != "sf3a_ground_vr")%>%
  group_by(dcis, species) %>%
    summarise(mean_height = mean(total_height, na.rm = TRUE),
              min_height = min(total_height, na.rm = T),
              max_height = max(total_height, na.rm = T),
              .groups = "drop")

# number of sites 
fuel_data %>%
  filter(class == "total")%>%
  group_by(year)%>%
  summarise(number_sites = n(),
            .groups = "drop")

# fuel comp numbers - difference in proportion of fuel bed from 2024 to 2025 
  # by size class and treatment combination
fuel_comp_diff <- fuel_comp %>% 
  group_by(treatment, class, year) %>%
  summarise(prop = mean(pct), .groups = "drop") %>%
  group_by(treatment, class) %>%           
  arrange(year, .by_group = TRUE) %>%      
  mutate(diff = prop - lag(prop)) %>%
  ungroup() %>%
  filter(year == 2025) %>%
  select(treatment, class, diff) %>%
  pivot_wider(
    names_from = class,
    values_from = diff,
    names_prefix = "diff_"
  )


# ground cover - difference in proportion from 2024 to 2025 
# by size class and treatment combination
cover_comp_diff <- percent_cover_comp %>% 
  group_by(treatment, cover_type, year) %>%
  summarise(prop = mean(percent_cover), 
            .groups = "drop") %>%
  complete(treatment, cover_type, year, 
           fill = list(prop = 0)) %>%  
  filter(!treatment %in% c("VR_Cable_basic", "Selection_Cable_basic", "Comm_thin_Ground_thin")) %>%                  # no 2024 baseline
  group_by(treatment, cover_type) %>%
  arrange(year, .by_group = TRUE) %>%
  mutate(diff = prop - lag(prop)) %>%
  ungroup() %>%
  filter(year == 2025) %>%
  select(treatment, cover_type, diff) %>%
  pivot_wider(names_from = cover_type,
              values_from = diff,
              names_prefix = "diff_")

# ---- plots ----

# back-transformed ratios
(
g1_ratio <- ggplot(emm_treat1, aes(x = treatment, y = ratio)) +
  geom_point() +
  geom_errorbar(aes(ymin = lower.CL,
                    ymax = upper.CL),
                width = 0.15,
                linewidth = 0.5)+
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    x = "Treatment",
    y = "Fuel load 2025 over fuel load 2024"
  ) +
  scale_x_discrete(labels = treatment_abbrev)+
  theme_bw(base_size = 16)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# table of percent change in fuel load by treatment
emmtreat_t1 <- emm_treat1 %>%
  select(treatment, percent_change, lower_per, upper_per) %>%
  rename("Treatment" = treatment,
         "Percent change" = percent_change,
         "Lower CL" = lower_per,
         "Upper CL" = upper_per)


# fuel bed composition change
(
  g2_composition <- ggplot(fuel_comp, 
                           aes(x = factor(year), 
                               y = pct, 
                               fill = class)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~ treatment, 
             ncol = 3,
             labeller = as_labeller(treatment_abbrev_thin)
             ) +
 
  scale_fill_discrete(
    name = "Fuel class",
    labels = c(
      "one_hr" = "1 hr",
      "ten_hr" = "10 hr",
      "hundred_hr" = "100 hr",
      "thousand_hr_s" = "1000 hr, solid",
      "thousand_hr_r" = "1000 hr, rotten",
      "litter" = "Litter",
      "duff" = "Duff"
    )
  ) + 
  labs(
    x = "Treatment",
    y = "Percent of total fuel load",
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_bw(base_size = 16) +
  theme(
    panel.grid.minor = element_blank()
  )
)


# percent cover
(
g_cover <- ggplot(percent_cover_comp,
                         aes(x = factor(year), 
                             y = percent_cover, 
                             fill = cover_type)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~ treatment, 
             ncol = 3,
             labeller = as_labeller(treatment_abbrev_thin)
  ) +
  labs(
    x = "Treatment",
    y = "Percent of total ground cover",
    fill = "Cover type"
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_bw(base_size = 16) +
  theme(
    panel.grid.minor = element_blank()
  )
)


# before v difference
(
g_scatter <- ggplot(change_total,
                    aes(x = load_diff, 
                        y = load_2024, 
                        color = silv, 
                        shape = yarding)) +
    geom_point(size = 3) +
    geom_vline(xintercept = 0, linetype = "dotted")+
    labs(
      x = "Change in total fuel load (tons/acre)",
      y = "Total fuel load pre-harvest (tons/acre)",
      color = "Silviculture", shape = "Harvesting system"
    ) +
    scale_color_manual(values = c("green4", "#F57C00"))+ 
    theme_bw(base_size = 16)+
    theme(panel.grid.minor = element_blank()
    )
)
