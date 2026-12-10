#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
#-#-#-#-#-#-#-#-# Modelling Malaria CRT - Case Detection #-#-#-#-#-#-#-#-#-#-#-
#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#


## Modelling case detection in malaria CRTs using verbose simulations:
## comparing results across runs and preparing plots for publication.



# SET-UP ------------------------------------------------------------------


rm(list = ls())

# Packages

library(tidyverse)
library(ggpubr)
library(ggh4x)
library(rcartocolor)

# Functions

source("functions/trial_tidy_outputs.R")
source("functions/trial_metadata.R")
source("functions/trial_visualisation.R")

# General options

year <- 365
month <- 30

# Folder

dir.create("outputs/paper")


#### Data ####

# Trial for which we will present main results

main_trial_name <- "Med transmission, seasonal"
main_cohort <- "age_0_5_MDA"

main_metadata <- load_trial_metadata(trial_name = main_trial_name)

# Trials to which we will compare

trials_supp <- data.frame(names = c("Low transmission, seasonal",
                                    "Med transmission, seasonal",
                                    "High transmission, seasonal",
                                    "Low transmission, perennial",
                                    "Med transmission, perennial",
                                    "High transmission, perennial"),
                          init_EIR = NA)

# Characteristics:
# retrieve chars from the metadata of each

for (trial in 1:nrow(trials_supp)) {
  
  metadata <- load_trial_metadata(trial_name = trials_supp[trial, "names"])
  
  trials_supp[trial, "init_EIR"] <- metadata$simulation$init_EIR
  
  rm(metadata)
}
rm(trial)



# MAIN FIGS ---------------------------------------------------------------


#### F1 ####

## Exploring true values (DESCRIPTION)

main_file_name <- main_metadata$trial_slug
key_intervention_time <- c(main_metadata$trial$trial_start, main_metadata$trial$trial_second_intervention)
sim_length <- main_metadata$simulation$sim_length

years_post_int <- key_intervention_time + c(1, 2, 3)

main_estimates  <- read.csv(paste0("outputs/estimates/prevalence_incidence/", main_file_name, "_summary.csv"))
main_effect     <- read.csv(paste0("outputs/estimates/effect_size/", main_file_name, "_relative_effect.csv"))
main_effect_all <- read.csv(paste0("outputs/estimates/effect_size/", main_file_name, "_all_effects.csv"))
main_tte        <- read.csv(paste0("outputs/estimates/time_to_event/", main_file_name, "_true_1_intervention.csv"))
follow_up_years <- sim_length - key_intervention_time[1]

# 1A

fig_1a_I <- main_estimates %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "True Instantaneous") %>% filter(measure == "Infection Prevalence") %>%
  ggplot(aes(x = timestep, y = mean, group = run, color = run, fill = run)) +
  geom_ribbon(aes(ymin = lower_95quant, ymax = upper_95quant), alpha = 0.3, color = NULL) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = key_intervention_time * year,
             color = "firebrick", linetype = "dashed") +
  scale_color_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_fill_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year), labels = 0:sim_length) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Simulation year", y = "True Infection Prevalence") + theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank())

fig_1a_II <- main_effect %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "True Instantaneous") %>% filter(measure == "Infection Prevalence") %>%
  ggplot(aes(x = timestep, y = mean)) +
  geom_ribbon(aes(ymin = lower_95quant, ymax = upper_95quant), alpha = 0.3) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = key_intervention_time * year,
             color = "firebrick", linetype = "dashed") +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year), labels = 0:sim_length) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(-0.1:1)) +
  labs(x = "Simulation year", y = "Effect Size from\nTrue Instantaneous Infection Prevalence") + theme_bw()

# 1B

fig_1b <- main_effect %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "Cross-sectional surveys") %>% filter(measure == "Infection Prevalence") %>%
  filter(timestep %in% (years_post_int * year)) %>%
  ggplot(aes(x = timestep, y = mean, color = as.factor(timestep))) +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant), width = 20) +
  geom_point(size = 3) +
  scale_color_carto_d() +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year),
                     labels = (0:sim_length - key_intervention_time)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Years post-intervention", y = "Effect Size from True\nInfection Prevalence") + theme_bw() +
  theme(legend.position = "none", legend.title = element_blank())

# 1C

fig_1c_I <- main_estimates %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "True Instantaneous") %>% filter(measure == "Infection Incidence p.p.day") %>%
  filter(timestep %% month == 0) %>%
  ggplot(aes(x = timestep, y = mean, group = run, color = run, fill = run)) +
  geom_ribbon(aes(ymin = lower_95quant, ymax = upper_95quant), alpha = 0.3, color = NULL) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = key_intervention_time * year,
             color = "firebrick", linetype = "dashed") +
  scale_color_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_fill_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year), labels = 0:sim_length) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Simulation year", y = "True Infection Incidence p.p.day") + theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank())

fig_1c_II <- main_effect %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "True Instantaneous") %>% filter(measure == "Infection Incidence p.p.day") %>%
  filter(timestep %% month == 0) %>%
  ggplot(aes(x = timestep, y = mean)) +
  geom_ribbon(aes(ymin = lower_95quant, ymax = upper_95quant), alpha = 0.3) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = key_intervention_time * year,
             color = "firebrick", linetype = "dashed") +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year), labels = 0:sim_length) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(-0.1:1)) +
  labs(x = "Simulation year", y = "Effect Size from\nTrue Instantaneous Infection Incidence p.p.day") + theme_bw()

# 1D

fig_1d <- main_effect %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "True, aggregate over 12 mos.") %>% filter(measure == "Infection Incidence p.p.year") %>%
  filter(timestep %in% c((years_post_int * year) , (years_post_int * year)-1)) %>%
  ggplot(aes(x = timestep, y = mean, color = as.factor(timestep))) +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant), width = 20) +
  geom_point(size = 3) +
  scale_color_carto_d() +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year),
                     labels = (0:sim_length - key_intervention_time)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Years post-intervention", y = "Effect Size from true p.p.year Infection Incidence") + theme_bw() +
  theme(legend.position = "none", legend.title = element_blank())

# 1E — True time-to-infection: KM survival curves

require(survival)

tte_inf <- main_tte %>%
  filter(analysis_population == main_cohort) %>%
  mutate(stratum = run)

surv_inf <- survfit(Surv(time_to_infection, ever_infected) ~ stratum, data = tte_inf) %>%
  broom::tidy() %>%
  mutate(run = gsub("stratum=", "", strata))

fig_1e <- ggplot(surv_inf, aes(x = time, y = estimate, color = run, fill = run)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.3, color = NA) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_fill_manual(values  = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_x_continuous(breaks = seq(0, follow_up_years * year, by = year),
                     labels = 0:follow_up_years) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Years after trial start", y = "Proportion without infection",
       color = NULL, fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank())

# 1F — Effect size from true time-to-infection: HR at post-intervention years

fig_1f <- main_effect_all %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(type_measure == "True Time-to-event", measure == "Infection Hazard Ratio") %>%
  filter(timestep %in% c(years_post_int * year, (years_post_int * year) - 1)) %>%
  ggplot(aes(x = timestep, y = mean, color = as.factor(timestep))) +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant), width = 20) +
  geom_point(size = 3) +
  scale_color_carto_d() +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year),
                     labels = (0:sim_length - key_intervention_time)) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(-0.1, 1)) +
  labs(x = "Years post-intervention", y = "Effect Size from True\nInfection Time-to-Event") + theme_bw() +
  theme(legend.position = "none", legend.title = element_blank())

## All

panel_A <- ggarrange(fig_1a_I, fig_1a_II, nrow = 2, labels = c("A", ""))
panel_C <- ggarrange(fig_1c_I, fig_1c_II, nrow = 2, labels = c("C", ""))

png("outputs/paper/fig_1.png", height = 12, width = 18, res = 1200, units = "in")
ggarrange(panel_A, panel_C, fig_1e,
          fig_1b,  fig_1d,  fig_1f,
          ncol = 3, nrow = 2, labels = c("", "", "E", "B", "D", "F"),
          heights = c(0.65, 0.35))
dev.off()


#### F2 ####

## Exploring true vs measured values (RESULTS)

main_file_name <- main_metadata$trial_slug
key_intervention_time <- c(main_metadata$trial$trial_start, main_metadata$trial$trial_second_intervention)
sim_length <- main_metadata$simulation$sim_length

years_post_int <- key_intervention_time + c(1, 2, 3)
follow_up_years <- sim_length - key_intervention_time[1]

main_estimates <- read.csv(paste0("outputs/estimates/prevalence_incidence/", main_file_name, "_summary.csv"))
main_tte <- read.csv(paste0("outputs/estimates/time_to_event/", main_file_name, "_true_1_intervention.csv"))
main_tte_acd <- read.csv(paste0("outputs/estimates/time_to_event/", main_file_name, "_acd_1_intervention.csv"))
main_effect <- read.csv(paste0("outputs/estimates/effect_size/", main_file_name, "_all_effects.csv"))

pd <- position_jitterdodge(
  jitter.width = 150,  # 150 days
  jitter.height = 0,
  dodge.width = 100
)

# 2A

fig_2a <- main_estimates %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(grepl("aggr", type_measure)) %>% filter(measure == "Case Incidence p.p.year") %>%
  mutate(type_measure = gsub(",\naggr. over  12  mos.", "", type_measure)) %>%
  mutate(type_measure = gsub(", aggregate over 12 mos.", "", type_measure)) %>%
  ggplot(aes(x = timestep, y = mean, group = type_measure, linetype = type_measure)) +
  #geom_line() +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant,
                    color = run, fill = run), position = pd) +
  geom_point(aes(shape = type_measure, color = run, fill = run),
             position = pd, size = 3) +
  geom_vline(xintercept = key_intervention_time * year,
             color = "firebrick", linetype = "dashed") +
  scale_shape_manual(values = c(2, 15)) +
  scale_color_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_fill_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year),
                     labels = 0:sim_length) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Simulation year", y = "Case Incidence p.p.year") +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.title = element_blank())

# 2B — Effect size from case incidence: true vs ACD, grouped bars at post-intervention years

fig_2b <- main_effect %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(grepl("aggr", type_measure)) %>% filter(measure == "Case Incidence p.p.year") %>%
  mutate(type_measure = gsub(",\naggr. over  12  mos.", "", type_measure)) %>%
  mutate(type_measure = gsub(", aggregate over 12 mos.", "", type_measure)) %>%
  mutate(type_measure = forcats::fct_relevel(type_measure, "True")) %>%
  filter(timestep > key_intervention_time * year) %>%
  mutate(timestep = (round(timestep/year) - key_intervention_time)) %>%
  ggplot(aes(x = timestep, y = mean, fill = type_measure, color = type_measure)) +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant),
                width = 0.1, position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 3) +
  scale_fill_manual(values = carto_pal(name = "Safe")[c(3, 6)]) +
  scale_color_manual(values = carto_pal(name = "Safe")[c(3, 6)]) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Years post-intervention", y = "Effect Size from Case Incidence p.p.year") +
  theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank())

# 2C — Time-to-event: true vs ACD KM curves (case endpoint), faceted by detection method
# Pools all sims — same approach as plot_time_to_event_pair()

require(survival)

tte_combined <- main_tte %>%
  mutate(type_measure = "True") %>%
  bind_rows(main_tte_acd %>% mutate(type_measure = "ACD")) %>%
  filter(analysis_population == main_cohort) %>%
  mutate(stratum = paste(run, type_measure, sep = "."))

surv_case <- survfit(Surv(time_to_case, ever_case) ~ stratum, data = tte_combined) %>%
  broom::tidy() %>%
  mutate(
    run = ifelse(grepl("Control", strata), "Control", "Intervention"),
    type_measure = ifelse(grepl("\\.True", strata), "True", "ACD")
  )

fig_2c <- ggplot(surv_case, aes(x = time, y = estimate, color = run, fill = run)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1) +
  geom_point(data = filter(surv_case, n.censor != 0), shape = 4, size = 3) +
  facet_wrap(~ type_measure) +
  scale_color_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_fill_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_x_continuous(breaks = seq(0, follow_up_years * year, by = year),
                     labels = 0:follow_up_years) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Years after trial start", y = "Proportion without clinical case",
       color = NULL, fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

# 2D — HR effect size: true TTE vs ACD TTE, points at annual windows

fig_2d <- main_effect %>%
  filter(analysis_population == main_cohort) %>% tidy_plot_labels() %>%
  filter(grepl("Time-to-event", as.character(type_measure))) %>%
  filter(measure == "Case Hazard Ratio") %>%
  ggplot(aes(x = timestep, y = mean, color = type_measure, fill = type_measure)) +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant),
                width = 10, position = position_dodge(width = 100)) +
  geom_point(position = position_dodge(width = 100), size = 3) +
  scale_fill_manual(values = carto_pal(name = "Safe")[c(3, 6)]) +
  scale_color_manual(values = carto_pal(name = "Safe")[c(3, 6)]) +
  scale_x_continuous(breaks = seq(0, sim_length * year, by = year),
                     labels = 0:sim_length - key_intervention_time) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(-0.1, 1)) +
  labs(x = "Years post-intervention", y = "Effect Size from Case Time-to-Event") +
  theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank())

## All

png("outputs/paper/fig_2.png", height = 11, width = 15, res = 1200, units = "in")
ggarrange(fig_2a, fig_2b,
          fig_2c, fig_2d,
          ncol = 2, nrow = 2, labels = c("A", "B", "C", "D"))
dev.off()


#### F3 ####

## Effect size across seasonal trials, cohorts and endpoints
## Rows: transmission level (Low, Med, High seasonal)
## Cols: endpoint (True incidence, ACD incidence, True TTE, ACD TTE)
## Color: cohort (0-5 MDA, 5-15 MDA, all ages) — NonMDA and ArtMDA excluded

seasonal_trials <- c("Low transmission, seasonal",
                     "Med transmission, seasonal",
                     "High transmission, seasonal")

f3_data <- lapply(seasonal_trials, function(trial_name) {
  meta        <- load_trial_metadata(trial_name = trial_name)
  trial_start <- meta$trial$trial_start
  read.csv(paste0("outputs/estimates/effect_size/", meta$trial_slug, "_all_effects.csv")) %>%
    mutate(trial_name  = trial_name,
           trial_start = trial_start)
}) %>% bind_rows()

f3_plot <- f3_data %>%
  filter(!grepl("NonMDA|ArtMDA", analysis_population)) %>%
  mutate(endpoint = case_when(
    type_measure == "True Instantaneous" &
      measure == "Infection Prevalence"                                  ~ "True prev",
    grepl("survey|Survey", type_measure) &
      measure == "Infection Prevalence"                                  ~ "Survey prev",
    grepl("aggr|aggregate", type_measure) & !grepl("ACD", type_measure) &
      measure == "Case Incidence p.p.year"                               ~ "True incidence",
    grepl("ACD", type_measure) & !grepl("Time-to-event", type_measure) &
      measure == "Case Incidence p.p.year"                               ~ "ACD incidence",
    type_measure == "True Time-to-event" &
      measure == "Case Hazard Ratio"                                     ~ "True TTE",
    grepl("ACD", type_measure) &
      measure == "Case Hazard Ratio"                                     ~ "ACD TTE"
  )) %>%
  filter(!is.na(endpoint)) %>%
  filter(!(endpoint == "True prev" & timestep %% year != 0)) %>%
  mutate(endpoint = factor(endpoint,
                           levels = c("True prev", "Survey prev",
                                      "True incidence", "ACD incidence",
                                      "True TTE", "ACD TTE"))) %>%
  mutate(cohort = case_when(
    grepl("0_5",  analysis_population) ~ "0-5 years",
    grepl("5_15", analysis_population) ~ "5-15 years",
    grepl("^all", analysis_population) ~ "All ages"
  )) %>%
  filter(!is.na(cohort)) %>%
  mutate(transmission = case_when(
    grepl("Low",  trial_name) ~ "Low",
    grepl("Med",  trial_name) ~ "Medium",
    grepl("High", trial_name) ~ "High"
  )) %>%
  mutate(transmission = factor(transmission, levels = c("Low", "Medium", "High"))) %>%
  mutate(years_post_int = timestep / year - trial_start) %>%
  filter(years_post_int > 0)

fig_3 <- ggplot(f3_plot, aes(x = years_post_int, y = mean,
                              color = cohort, fill = cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = lower_95quant, ymax = upper_95quant),
                width = 0.05, position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2.5) +
  facet_grid(transmission ~ endpoint, scales = "free_y") +
  scale_color_manual(values = carto_pal(name = "Safe")[c(1, 5, 7)]) +
  scale_fill_manual(values  = carto_pal(name = "Safe")[c(1, 5, 7)]) +
  scale_x_continuous(breaks = 1:3) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Years post-intervention", y = "Effect Size",
       color = "Cohort", fill = "Cohort") +
  theme_bw() +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 8))

png("outputs/paper/fig_3.png", height = 8, width = 12, res = 1200, units = "in")
fig_3
dev.off()


#### F4 ####

## Cluster variation (k) and power across seasonal trials and endpoints
## Same trial/cohort/endpoint selection as F3

f4_data <- lapply(seasonal_trials, function(trial_name) {
  meta        <- load_trial_metadata(trial_name = trial_name)
  trial_start <- meta$trial$trial_start
  read.csv(paste0("outputs/estimates/cluster_variation/", meta$trial_slug, "_cluster_variation.csv")) %>%
    mutate(trial_name  = trial_name,
           trial_start = trial_start)
}) %>% bind_rows()

f4_plot <- f4_data %>%
  filter(!grepl("NonMDA|ArtMDA", analysis_population)) %>%
  mutate(endpoint = case_when(
    type_measure == "True Instantaneous" &
      measure == "Infection Prevalence"                                  ~ "True prev",
    grepl("survey|Survey", type_measure) &
      measure == "Infection Prevalence"                                  ~ "Survey prev",
    grepl("aggr|aggregate", type_measure) & !grepl("ACD", type_measure) &
      measure == "Case Incidence p.p.year"                               ~ "True incidence",
    grepl("ACD", type_measure) & !grepl("Time-to-event", type_measure) &
      measure == "Case Incidence p.p.year"                               ~ "ACD incidence",
    type_measure == "True Time-to-event" &
      measure == "Case Hazard Ratio"                                     ~ "True TTE",
    grepl("ACD", type_measure) &
      measure == "Case Hazard Ratio"                                     ~ "ACD TTE"
  )) %>%
  filter(!is.na(endpoint)) %>%
  filter(!(endpoint == "True prev" & timestep %% year != 0)) %>%
  mutate(endpoint = factor(endpoint,
                           levels = c("True prev", "Survey prev",
                                      "True incidence", "ACD incidence",
                                      "True TTE", "ACD TTE"))) %>%
  mutate(cohort = case_when(
    grepl("0_5",  analysis_population) ~ "0-5 years",
    grepl("5_15", analysis_population) ~ "5-15 years",
    grepl("^all", analysis_population) ~ "All ages"
  )) %>%
  filter(!is.na(cohort)) %>%
  mutate(transmission = case_when(
    grepl("Low",  trial_name) ~ "Low",
    grepl("Med",  trial_name) ~ "Medium",
    grepl("High", trial_name) ~ "High"
  )) %>%
  mutate(transmission = factor(transmission, levels = c("Low", "Medium", "High"))) %>%
  mutate(years_post_int = timestep / year - trial_start) %>%
  filter(years_post_int > 0)

# 4A — Coefficient of variation (k) by arm

fig_4a <- ggplot(f4_plot, aes(x = years_post_int, y = k_mean,
                               color = run, fill = run,
                               group = interaction(run, cohort),
                               linetype = cohort)) +
  geom_ribbon(aes(ymin = k_lower, ymax = k_upper), alpha = 0.1, color = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(transmission ~ endpoint, scales = "free_y") +
  scale_color_manual(values = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_fill_manual(values  = carto_pal(name = "Safe")[c(11, 10)]) +
  scale_x_continuous(breaks = 1:3) +
  labs(x = "Years post-intervention", y = "Coefficient of variation (k)",
       color = "Arm", fill = "Arm", linetype = "Cohort") +
  theme_bw() +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))

# 4B — Power (any direction and benefit direction)
# Power is trial-level (same per arm), so deduplicate to Intervention arm only

f4_power <- f4_plot %>%
  filter(run == "Intervention") %>%
  pivot_longer(c(power_any, power_benefit), names_to = "power_type", values_to = "power") %>%
  mutate(power_type = recode(power_type,
                             "power_any"     = "Any effect (two-sided)",
                             "power_benefit" = "Benefit (intervention < control)"))

fig_4b <- ggplot(f4_power, aes(x = years_post_int, y = power,
                                color = cohort, fill = cohort, linetype = power_type)) +
  geom_hline(yintercept = 0.8, linetype = "dotted", color = "grey40") +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(transmission ~ endpoint) +
  scale_color_manual(values = carto_pal(name = "Safe")[c(1, 5, 7)]) +
  scale_fill_manual(values  = carto_pal(name = "Safe")[c(1, 5, 7)]) +
  scale_x_continuous(breaks = 1:3) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Years post-intervention", y = "Power",
       color = "Cohort", fill = "Cohort", linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))

## All

png("outputs/paper/fig_4.png", height = 8, width = 18, res = 1200, units = "in")
fig_4a
dev.off()

png("outputs/paper/fig_5.png", height = 8, width = 18, res = 1200, units = "in")
fig_4b
dev.off()