library(tidyverse)
library(here)

# ---- FUEL ----
# read in data
fuel_data <- read_csv(here::here("Data/fuel_loads_compiled.csv"))
summary(fuel_data)

unit_data <- read_csv(here::here("Data/unit_metrics.csv"))
summary(unit_data)

# set variables as factors
fuel_data <- fuel_data %>%  
  mutate(unit = interaction(site, year)
  ) %>%
  rename(site_prep = treatment) %>%
  mutate(
    location = case_when(
          year == 2024 & week %in% 1:3 ~ "Humboldt",
          year == 2024 & week %in% 4 ~ "Mendocino",   
          year == 2024 & week %in% 5 ~ "Ft_Bragg",
          year == 2025 & week %in% 1:4 ~ "Humboldt",
          year == 2025 & week %in% 5 ~ "Mendocino",   
          year == 2025 & week %in% 6 ~ "Ft_Bragg",
          year <= 2023 ~ "Humboldt",
          TRUE ~ NA_character_
        )
      ) %>% mutate(
        across(
          c(site, week:class, silv:location),
          ~factor(.x))
      )

str(fuel_data)
head(fuel_data)

unit_data <- unit_data %>%  
  mutate(unit = interaction(site, year)
  ) %>%
  mutate(
    location = case_when(
      year == 2024 & week %in% 1:3 ~ "Humboldt",
      year == 2024 & week %in% 4 ~ "Mendocino",   
      year == 2024 & week %in% 5 ~ "Ft_Bragg",
      year == 2025 & week %in% 1:4 ~ "Humboldt",
      year == 2025 & week %in% 5 ~ "Mendocino",   
      year == 2025 & week %in% 6 ~ "Ft_Bragg",
      year <= 2023 ~ "Humboldt",
      TRUE ~ NA_character_
    )
  ) %>% mutate(
    across(
      c(site:plot_number, silv, yarding),
      ~factor(.x))
  )

treatment_order <- c("Selection_Ground_none", 
                     "Selection_Ground_basic",
                     "Selection_Cable_none",
                     "Selection_Cable_basic",
                     "VR_Ground_none",
                     "VR_Ground_basic",
                     "VR_Ground_pile_burn",
                     "VR_Cable_none",
                     "VR_Cable_basic")

treatment_abbrev <- c(
  Selection_Ground_none       = "SGN",
  Selection_Ground_basic      = "SGB",
  Selection_Cable_none        = "SCN",
  Selection_Cable_basic       = "SCB",
  VR_Ground_none              = "VRGN",
  VR_Ground_basic             = "VRGB",
  VR_Ground_pile_burn         = "VRGPB",
  VR_Cable_none               = "VRCN",
  VR_Cable_basic              = "VRCB"
)
  
# calculate difference in fuel load across years
df_change_all <- fuel_data %>%
  filter(year %in% c(2024, 2025),
         site != "SF3A_Ground_VR",
         silv != "Comm_thin",
         site_prep != "no_harvest") %>%
  select(site, class, year, silv, yarding, site_prep, location, load) %>%
  pivot_wider(
    names_from = year,
    values_from = load,
    names_prefix = "load_"
  ) %>%
  mutate(load_diff = load_2025 - load_2024,
         percent_change = (load_2025/load_2024)-1,
         treatment = paste(silv, yarding, site_prep, sep = "_"),
         treatment = factor(treatment, levels = treatment_order),
         treatment_abbrev = recode(treatment, !!!treatment_abbrev),
         location = fct_relevel(location, "Humboldt"),
         )

## ---- total ----
change_total <- df_change_all %>%
  filter(class == "total",
         !is.na(load_diff),
         treatment != "Selection_Cable_basic", # too few observations
         treatment != "VR_Cable_basic")

xtabs(data = change_total, ~ silv + yarding + site_prep)

# Create the long format dataframe
before_df_total <- change_total %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_df_total <- change_total %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_df_total <- bind_rows(before_df_total, after_df_total) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))

## ---- one hr -----
change_one_hr <- df_change_all %>%
  filter(class == "one_hr",
         !is.na(load_diff),
         treatment != "Selection_Cable_basic", # too few observations
         treatment != "VR_Cable_basic")


# Create the long format dataframe
before_df_one <- change_one_hr %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_df_one <- change_one_hr %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_df_one <- bind_rows(before_df_one, after_df_one) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))

## ---- ten hr ----
change_ten <- df_change_all %>%
  filter(class == "ten_hr",
         !is.na(load_diff),
         treatment != "Selection_Cable_basic", # too few observations
         treatment != "VR_Cable_basic")

# Create the long format dataframe
before_df_ten <- change_ten %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_df_ten <- change_ten %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_df_ten <- bind_rows(before_df_ten, after_df_ten) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))

## ---- hundred hr -----
change_hundred <- df_change_all %>%
  filter(class == "hundred_hr",
         !is.na(load_diff),
         treatment != "Selection_Cable_basic", # too few observations
         treatment != "VR_Cable_basic")

before_df_hun <- change_hundred %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_df_hun <- change_hundred %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_df_hun <- bind_rows(before_df_hun, after_df_hun) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))

## ---- forest floor (litter and duff) ----

change_ld <- df_change_all %>%
  filter(class %in% c("litter", "duff"),
         !is.na(load_diff),
         treatment != "Selection_Cable_basic",
         treatment != "VR_Cable_basic") %>%
  group_by(site, silv, yarding, site_prep, location, treatment) %>%
  summarise(
    load_2024 = sum(load_2024, na.rm = TRUE),
    load_2025 = sum(load_2025, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    class = "forest_floor",
    load_diff = load_2025 - load_2024,
    percent_change = (load_diff / load_2024) * 100
  )

before_ld <- change_ld %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_ld <- change_ld %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_df_ld <- bind_rows(before_ld, after_ld) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))

## ---- coarse woody debris ----

change_cwd <- df_change_all %>%
  filter(class %in% c("thousand_hr_s", "thousand_hr_r"),
         !is.na(load_diff),
         treatment != "Selection_Cable_basic",
         treatment != "VR_Cable_basic") %>%
  group_by(site, silv, yarding, site_prep, location, treatment) %>%
  summarise(
    load_2024 = sum(load_2024, na.rm = TRUE),
    load_2025 = sum(load_2025, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    class = "cwd",
    load_diff = load_2025 - load_2024,
    percent_change = (load_diff / load_2024) * 100
  )

before_cwd <- change_cwd %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_cwd <- change_cwd %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_cwd <- bind_rows(before_cwd, after_cwd) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))

## ---- fine woody debris ----

change_fwd <- df_change_all %>%
  filter(class %in% c("one_hr", "ten_hr", "hundred_hr"),
         !is.na(load_diff),
         treatment != "Selection_Cable_basic",
         treatment != "VR_Cable_basic") %>%
  group_by(site, silv, yarding, site_prep, location, treatment) %>%
  summarise(
    load_2024 = sum(load_2024, na.rm = TRUE),
    load_2025 = sum(load_2025, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    class = "fwd",
    load_diff = load_2025 - load_2024,
    percent_change = (load_diff / load_2024) * 100
  )

before_fwd <- change_fwd %>%
  mutate(
    load = load_2024,
    before_after = "before"
  )

after_fwd <- change_fwd %>%
  mutate(
    load = load_2025,
    before_after = "after"
  )

long_fwd <- bind_rows(before_fwd, after_fwd) %>%
  mutate(time = factor(before_after, levels = c("before", "after")))


## ---- times series ----

time_series <- fuel_data %>%
  filter(year %in% c(2019, 2020, 2021, 2022, 2023),
         ) %>%
  select(site, class, year, silv, yarding, site_prep, location, load) %>%
  pivot_wider(
    names_from = class,
    values_from = load,
    names_prefix = "load_"
  ) %>%
  mutate(time_since = 2025 - year,
         treatment = paste(silv, yarding, site_prep, sep = "_"),
         treatment = factor(treatment, levels = treatment_order),
         location = fct_relevel(location, "Humboldt"),
         load_fwd = load_one_hr + load_ten_hr + load_hundred_hr,
         load_cwd = load_thousand_hr_s + load_thousand_hr_r,
         load_ld = load_litter + load_duff
  )



## ---- composition ----
# percent of fuel load made up of each fuel class by year and treatment

# order fuel classes
fuel_class_order <- c("one_hr", 
                      "ten_hr", 
                      "hundred_hr", 
                      "thousand_hr_r", 
                      "thousand_hr_s", 
                      "litter", 
                      "duff")

treatment_order_thin <- c("Selection_Ground_none", 
                     "Selection_Ground_basic",
                     "Selection_Cable_none",
                     "Selection_Cable_basic",
                     "VR_Ground_none",
                     "VR_Ground_basic",
                     "VR_Ground_pile_burn",
                     "VR_Cable_none",
                     "VR_Cable_basic",
                     "Comm_thin_Ground_thin")

treatment_abbrev_thin <- c(
  Selection_Ground_none       = "SGN",
  Selection_Ground_basic      = "SGB",
  Selection_Cable_none        = "SCN",
  Selection_Cable_basic       = "SCB",
  VR_Ground_none              = "VRGN",
  VR_Ground_basic             = "VRGB",
  VR_Ground_pile_burn         = "VRGPB",
  VR_Cable_none               = "VRCN",
  VR_Cable_basic              = "VRCB",
  Comm_thin_Ground_thin       = "CTG"
)

fuel_comp <- fuel_data %>%
  filter(
    year %in% c(2024, 2025),
    site_prep != "no_harvest",
    class != "total"
  ) %>%
  mutate(
    class = factor(class, levels = fuel_class_order),
    treatment = paste(silv, yarding, site_prep, sep = "_"),
    treatment = factor(treatment, levels = treatment_order_thin),
    treatment_abbrev = recode(treatment, !!!treatment_abbrev_thin)
    ) %>%
  filter(treatment != "VR_Cable_basic",
         treatment != "Selection_Cable_basic") %>%
  group_by(treatment, year, class) %>%
  summarise(class_load = mean(load, na.rm = TRUE), .groups = "drop") %>%
  group_by(treatment, year) %>%
  mutate(
    total_load = sum(class_load),
    pct = 100 * class_load / total_load
  ) %>%
  ungroup()

fuel_comp_series <- fuel_data %>%
  filter(
    !year %in% c(2024, 2025),
    !site_prep %in% c("thin", "no_harvest"),
    class != "total"
  ) %>%
  mutate(
    time_since = 2025 - year,
    time_since = factor(time_since),
    year = factor(year),
    class = factor(class, levels = fuel_class_order),
    treatment = paste(silv, yarding, site_prep, sep = "_"),
    treatment = factor(treatment, levels = treatment_order),
    treatment_abbrev = recode(treatment, !!!treatment_abbrev)
  ) %>%
  group_by(treatment, time_since, class) %>%
  summarise(class_load = mean(load, na.rm = TRUE), .groups = "drop") %>%
  group_by(treatment, time_since) %>%
  mutate(
    total_load = sum(class_load),
    pct = 100 * class_load / total_load
  ) %>%
  ungroup()

# pile fuel load per site (tons/acre), entered by hand for sites with piles
# = sum of (pile load x proportion in plot) across the 5 plots x 4
pile_manual <- tibble::tribble(
  ~site,    ~year, ~load,
  "site_A", 2025,  12.3,   # replace with your values
  "site_B", 2025,   8.7
)

# all site-years in the data, so every other site gets 0
site_keys <- fuel_data %>%
  filter(year %in% c(2024, 2025)) %>%
  distinct(site, year, silv, yarding, site_prep)

pile_rows <- site_keys %>%
  left_join(pile_manual, by = c("site", "year")) %>%
  mutate(load  = tidyr::replace_na(load, 0),
         class = "pile")

fuel_data_all <- bind_rows(fuel_data, pile_rows)

## ---- thinned ----

# dataset for thinned stands
df_change_thin <- fuel_data %>%
  filter(silv == "Comm_thin") %>%
  select(site, class, year, silv, yarding, site_prep, location, load) %>%
  pivot_wider(
    names_from = year,
    values_from = load,
    names_prefix = "load_"
  ) %>%
  mutate(treatment = paste(silv, yarding, site_prep, sep = "_"),
         treatment = factor(treatment),
         location = fct_relevel(location, "Humboldt"),
  )



# ---- GROUND COVER ----

cover_data <- read_csv(here::here("Data/ground_cover.csv"))
summary(cover_data)

cover_replacements <- c(
  "moss" = "forb",
  "rock/moss" = "forb",
  "stump" = "woody debris"
) 

cover_data <- cover_data %>%
  left_join(fuel_data %>% 
              distinct(site, site_prep) %>%
              select(site, site_prep), 
            by = "site") %>%
  mutate(year = case_when(
    grepl("2019", site) ~ 2019,
    grepl("2020", site) ~ 2020,
    grepl("2021", site) ~ 2021,
    grepl("2022", site) ~ 2022,
    grepl("2023", site) ~ 2023,
    TRUE ~ year  # keeps year as-is for 2024 and beyond
  ))
  
cover_long <- cover_data %>%
  pivot_longer(cols = starts_with("transect_"),
               names_to = "transect",
               values_to = "cover_type") %>%
  mutate(cover_type = recode(cover_type, !!!cover_replacements))

percent_cover_comp <- cover_long %>%
  filter(
    year %in% c(2024, 2025),
    site_prep != "no_harvest") %>%
  filter(!is.na(cover_type)) %>%
  mutate(
    cover_type = factor(cover_type),
    treatment = paste(silv, yarding, site_prep, sep = "_"),
    treatment = factor(treatment, levels = treatment_order_thin),
    treatment_abbrev = recode(treatment, !!!treatment_abbrev_thin)
  ) %>%
  filter(treatment != "VR_Cable_basic",
         treatment != "Selection_Cable_basic")%>%
  group_by(treatment, year, cover_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(treatment, year) %>%
  mutate(percent_cover = (count / sum(count)) * 100) %>%
  ungroup()

percent_cover <- cover_long %>%
  filter(
    site_prep != "no_harvest") %>%
  filter(!is.na(cover_type)) %>%
  group_by(site, year, silv, yarding, site_prep, cover_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(site, year, silv, yarding, site_prep) %>%
  mutate(percent_cover = (count / sum(count)) * 100,
         treatment = paste(silv, yarding, site_prep, sep = "_"),
         treatment = factor(treatment, levels = treatment_order_thin),
         treatment_abbrev = recode(treatment, !!!treatment_abbrev_thin)
         ) %>%
  ungroup()

percent_cover_comp_ts <- cover_long %>%
  filter(
    year %in% c(2019, 2020, 2021, 2022, 2023),
    site_prep != "no_harvest") %>%
  filter(!is.na(cover_type)) %>%
  mutate(
    cover_type = factor(cover_type),
    time_since = 2025 - year,
    treatment = paste(silv, yarding, site_prep, sep = "_"),
    treatment = factor(treatment, levels = treatment_order_thin),
    treatment_abbrev = recode(treatment, !!!treatment_abbrev_thin)
  ) %>%
  group_by(year, time_since, cover_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(year, time_since) %>%
  mutate(percent_cover = (count / sum(count)) * 100) %>%
  ungroup()

# ---- TREES ----

tree_data <- read_csv(here::here("Data/trees_data.csv"))
summary(tree_data)
replacements <- c(
  "c" = "co",
  "rw" = "sese",
  "df" = "psme",
  "m" = "arme",
  "pm" = "arme"
)
tree_data <- tree_data %>%
  mutate(across(where(is.character), tolower))%>%
  mutate(dcis = recode(dcis, !!!replacements),
         species = recode(species, !!!replacements),
         dcis = replace_na(dcis, "dead"))%>%
  mutate(
    across(
      c(site:species, dcis, decay_class, silv:yarding),
      ~factor(.x))
  )
  
# ---- SEEDLINGS ----
seedlings <- unit_data %>%
  left_join(fuel_data %>% 
              distinct(site, site_prep) %>%
              select(site, site_prep), 
            by = "site") %>%
  filter(
    year %in% c(2024, 2025),
    site_prep != "no_harvest") %>%
  mutate(
    treatment = paste(silv, yarding, site_prep, sep = "_"),
    treatment = factor(treatment, levels = treatment_order_thin),
    treatment_abbrev = recode(treatment, !!!treatment_abbrev_thin)
  ) %>%
  filter(treatment != "VR_Cable_basic",
         treatment != "Selection_Cable_basic")%>%
  group_by(treatment, year) %>%
  summarise(mean_seed = mean(seedlings),
            .groups = "drop") %>%
  ungroup()

