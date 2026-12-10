
# INPUT: a df with new infections or cases flagged (still one obs per time per person).
# OUTPUT: a df with one observation per timestep, with information on prevalence and incidence.


# DESCRIPTION:

# Function to get:
# infection prevalence at each timestep (infected at timestep/population),
# infection incidence at each timestep (newly infected at timestep/population at risk),
# case prevalence at each timestep (case at timestep/population),
# case incidence at each timestep (newly clinical case at timestep/population at risk).


# HELPER: first-detection censoring ----------------------------------------

# Marks rows occurring AFTER an individual's first positive detection event.
# Apply AFTER subsetting to relevant timesteps (visit times for ACD, all times for true).
# Requires the df to already be arranged by (id_cols, timestep).
# To extend to a time-limited censoring window, replace `timestep > .first_t`
# with `timestep > .first_t & timestep <= .first_t + window_days`.

.flag_post_detection <- function(df, detection_col = "new_infection_at_time",
                                  id_cols = c("analysis_population", "sim",
                                              "cluster_id", "individual_index")) {
  df %>%
    group_by(across(all_of(id_cols))) %>%
    mutate(
      # Detect the first infection of an individual and assign timestep of such first infection
      .first_t  = suppressWarnings(min(timestep[.data[[detection_col]] > 0], na.rm = TRUE)),
      # For each timestep, flag if this is after the first infection
      # (If it is, individual is censored from that timestep onward)
      .censored = is.finite(.first_t) & timestep > .first_t
    ) %>%
    ungroup()
}

.apply_detection_censoring <- function(df, detection_col = "new_infection_at_time",
                                        id_cols = c("analysis_population", "sim",
                                                    "cluster_id", "individual_index")) {
  df %>%
    .flag_post_detection(detection_col = detection_col, id_cols = id_cols) %>%
    # Eliminate all rows that are flagged as censored
    # (i.e., eliminate rows of an individual after their first detection)
    filter(!.censored) %>%
    select(-.censored, -.first_t)
}

estimate_true_realtime_outcomes <- function(df) {
  
  require(dplyr)
  
  grouping_vars <- c("analysis_population", "cluster_id", "timestep", "sim")
  
  # Prepare data once before grouped calcs
  # then get prevalence and incidence each timestep
  
  result <- df %>%
    # To ensure timings of transitions come okay...
    arrange(analysis_population, sim, cluster_id, individual_index, timestep) %>%
    ## Get no. at risk in this timestep considering prev timstep:
    # To later get no. at risk, get the state at our prior timestep.
    # No at risk of incident infection won't include infected in previous timestep.
    group_by(analysis_population, sim, cluster_id, individual_index) %>%
    mutate(prev_state = lag(state)) %>%
    ungroup() %>%
    ## Ready for the each timestep calcs
    # Filter to each timestep and remove everyone dead by then (for denom)
    group_by(across(all_of(grouping_vars))) %>%
    filter(is.na(timestep_died) | timestep_died > timestep) %>%
    # Get some basic counts
    mutate(n = n()) %>%
    mutate(person_days_at_risk = sum(!(prev_state %in% c("U", "A", "D", "Tr")))) %>%
    mutate(infections = sum(infected_at_time)) %>%
    mutate(cases = sum(case_at_time)) %>%
    mutate(new_infections = sum(new_infection_at_time)) %>%
    mutate(new_cases = sum(new_case_at_time)) %>%
    # Incidence and Prevalence calcs
    mutate(prevalence_infection = infections/n) %>%
    mutate(prevalence_case = cases/n) %>%
    mutate(incidence_ppd_infection = new_infections/person_days_at_risk) %>%
    mutate(incidence_ppd_case = new_cases/person_days_at_risk) %>%
    mutate(incidence_ppy_infection = new_infections/(person_days_at_risk/365)) %>%
    mutate(incidence_ppy_case = new_cases/(person_days_at_risk/365)) %>%
    # Cleaning
    filter(row_number() == 1) %>% ungroup() %>%
    mutate(type_measure = "True Instantaneous") %>%
    select(type_measure, all_of(grouping_vars), n, person_days_at_risk,
           infections, cases, new_infections, new_cases,
           prevalence_infection, prevalence_case,
           incidence_ppd_infection, incidence_ppd_case,
           incidence_ppy_infection, incidence_ppy_case)
  
  return(result)
}

# AGGREGATED INCIDENCE OVER FOLLOW-UP PERIODS
# Main diff: instead each timestep, each row will represent aggregate new infections in a period

# Aggregates incident infections/cases over longer follow-up windows, such as
# 6 months or 1 year, instead of estimating incidence at each timestep.

estimate_true_aggregate_incidence <- function(df, sim_start = 0,
                                              followup_period_year = 1,
                                              followup_end = max(df$timestep, na.rm = TRUE),
                                              censor_after_detection = TRUE) {
  
  require(dplyr)
  year <- 365
  
  # Define how many periods we will have considering length of followup_period:
  
  # IMP: followup period passed as year measure, i.e. 6 month = 0.5 year
  
  number_periods <- round((followup_end - sim_start*year) / (followup_period_year*year))
  
  periods <- data.frame(period = 1:number_periods,
                        period_label = paste0(
                          seq(0, by = followup_period_year*12, length.out = number_periods),
                          "-",
                          seq(followup_period_year*12, by = followup_period_year*12, length.out = number_periods),
                          " months"
                        ))
  
  # Identifying to which period does each timestep belong to
  
  followup_period_days <- round(followup_period_year * year)
  
  df <- df %>%
    # Because this is true estimates, analyse all from sim_start
    # (although possible to only follow after trial start)
    filter(timestep >= sim_start*year) %>%
    # Getting period for each timestep
    mutate(
      period = pmin(
        floor((timestep - sim_start*year)/followup_period_days) + 1, # Add a one so that periods don't start at zero
        number_periods # pmin so that last timestep doesn't get assigned to other period out of a bad denominator
      )
    ) %>% merge(periods)

  # Prepare data once before grouped calcs
  # then get aggregated incidence for each period

  grouping_vars <- c("analysis_population", "cluster_id", "period", "sim")

  result <- df %>%
    # To ensure timings of transitions come okay...
    arrange(analysis_population, sim, cluster_id, individual_index, timestep) %>%
    ## Get no. at risk in this timestep considering prev timstep:
    # To later get no. at risk, get the state at our prior timestep.
    # No at risk of incident infection won't include infected in previous timestep.
    group_by(analysis_population, sim, cluster_id, individual_index) %>%
    mutate(prev_state = lag(state)) %>%
    ungroup() %>%
    ## Censor each individual after their first detected infection (optional)
    { if (censor_after_detection) .apply_detection_censoring(.) else . } %>%
    ## Ready for the each period calcs
    # Filter to each timestep and remove everyone dead by then (for denom)
    group_by(across(all_of(grouping_vars))) %>%
    filter(is.na(timestep_died) | timestep_died > timestep) %>%
    # Get some basic counts
    mutate(n = n()) %>%
    mutate(person_days_at_risk = sum(!(prev_state %in% c("U", "A", "D", "Tr")))) %>%
    mutate(new_infections = sum(new_infection_at_time)) %>%
    mutate(new_cases = sum(new_case_at_time)) %>%
    # Incidence 
    mutate(incidence_ppd_infection = new_infections/person_days_at_risk) %>%
    mutate(incidence_ppd_case = new_cases/person_days_at_risk) %>%
    mutate(incidence_ppy_infection = new_infections/(person_days_at_risk/365)) %>%
    mutate(incidence_ppy_case = new_cases/(person_days_at_risk/365)) %>%
    # Get the last timestep of each period to plot
    mutate(timestep = max(timestep)) %>%
    # Cleaning
    filter(row_number() == 1) %>% ungroup() %>%
    mutate(type_measure = paste0("True, aggregate over ", followup_period_year*12, " mos.")) %>%
    select(analysis_population, type_measure, timestep, sim,
           cluster_id, period, period_label,
           n, person_days_at_risk,
           new_infections, new_cases,
           incidence_ppd_infection, incidence_ppd_case,
           incidence_ppy_infection, incidence_ppy_case)
  
  return(result)
  
}


### ONLY FOR SELECTED TIMESTEPS (CROSS-SECTIONAL SURVEYS or ROUTINE VISITS)

estimate_survey_prevalence <- function(df, cross_surveys_in_years, trial_start) {
  
  require(dplyr)
  year <- 365
  
  # Before getting any prevalence estimate,
  # subset to the timepoints of the cross-sectional survey
  
  # IMP: cross surveys passed as year measure, i.e. 6 month = 0.5 year
  
  cross_survey_times <- round((trial_start + cross_surveys_in_years)*year)
  
  df <- df %>%
    filter(timestep %in% cross_survey_times)
  
  # Prepare data once before grouped calcs
  # then get prevalence each timestep
  
  grouping_vars <- c("analysis_population", "cluster_id", "timestep", "sim")
  
  result <- df %>%
    # To ensure timings of transitions come okay...
    arrange(analysis_population, sim, cluster_id, individual_index, timestep) %>%
    ## Ready for the each timestep calcs
    # Filter to each timestep and remove everyone dead by then (for denom)
    group_by(across(all_of(grouping_vars))) %>%
    filter(is.na(timestep_died) | timestep_died > timestep) %>%
    # Get some basic counts
    mutate(n = n()) %>%
    mutate(infections = sum(infected_at_time)) %>%
    mutate(cases = sum(case_at_time)) %>%
    # Incidence and Prevalence calcs
    mutate(prevalence_infection = infections/n) %>%
    mutate(prevalence_case = cases/n) %>%
    # Cleaning
    filter(row_number() == 1) %>% ungroup() %>%
    mutate(type_measure = "Cross-sectional surveys") %>%
    select(type_measure, all_of(grouping_vars), n,
           infections, cases, prevalence_infection, prevalence_case)
  
  return(result)
}

estimate_acd_incidence <- function(df, trial_start,
                                   routine_visits_in_weeks, days_catchment,
                                   followup_period_year = 1,
                                   followup_end = max(df$timestep, na.rm = TRUE),
                                   censor_after_detection = TRUE) {

  require(dplyr)
  year <- 365

  # Compute prev_state on the full dataset before any subsetting.
  # This is critical: the denominator (person_days_at_risk) must come from
  # the full follow-up period, not just the ACD visit catchment windows.
  df <- df %>%
    arrange(analysis_population, sim, cluster_id, individual_index, timestep) %>%
    group_by(analysis_population, sim, cluster_id, individual_index) %>%
    mutate(prev_state = lag(state)) %>%
    ungroup()

  # --- Period definitions ---
  # IMP: followup period passed as year measure, i.e. 6 month = 0.5 year
  followup_period_days <- followup_period_year * year
  number_periods <- round((followup_end - trial_start*year) / (followup_period_year*year))
  periods <- data.frame(
    period = 1:number_periods,
    period_label = paste0(
      seq(0, by = followup_period_year*12, length.out = number_periods), "-",
      seq(followup_period_year*12, by = followup_period_year*12, length.out = number_periods),
      " months"))

  # --- PATH A: full data for DENOMINATOR ---
  # Keeps every day of follow-up so person_days_at_risk reflects the whole period.
  df_full <- df %>%
    filter(timestep >= trial_start*year) %>%
    mutate(period = pmin(
      floor((timestep - trial_start*year) / followup_period_days) + 1,
      number_periods)) %>%
    merge(periods)

  # --- PATH B: visit-window data for NUMERATOR ---
  # IMP: routine visits passed as week measure (7 days)
  routine_visits_times     <- (trial_start*year + routine_visits_in_weeks*7)
  routine_visits_timesteps <- unlist(
    lapply(routine_visits_times, function(t) (t - days_catchment):t))
  time_eq <- data.frame(
    timestep     = routine_visits_timesteps,
    timestep_agg = unlist(lapply(routine_visits_times, rep, times = (1 + days_catchment))))

  df_visits <- df %>%
    filter(timestep %in% routine_visits_timesteps) %>%
    merge(time_eq) %>% select(-timestep) %>% rename(timestep = timestep_agg) %>%
    filter(timestep >= trial_start*year) %>%
    mutate(period = pmin(
      floor((timestep - trial_start*year) / followup_period_days) + 1,
      number_periods)) %>%
    merge(periods)

  # --- Censoring ---
  # First-detection times are identified from ACD visits only, then applied to both paths
  # so that person-time and event counts are censored consistently.
  if (censor_after_detection) {
    first_det <- df_visits %>%
      filter(new_infection_at_time > 0) %>%
      group_by(analysis_population, sim, cluster_id, individual_index) %>%
      summarise(first_detection_t = min(timestep), .groups = "drop")

    # Drop days after first ACD detection from denominator path
    df_full <- df_full %>%
      left_join(first_det,
                by = c("analysis_population", "sim", "cluster_id", "individual_index")) %>%
      filter(is.na(first_detection_t) | timestep <= first_detection_t) %>%
      select(-first_detection_t)

    # Drop visit rows after first ACD detection from numerator path
    df_visits <- .apply_detection_censoring(df_visits)
  }

  grouping_vars <- c("analysis_population", "cluster_id", "period", "sim")

  # --- Denominator: person-time from the full follow-up data ---
  denom <- df_full %>%
    group_by(across(all_of(grouping_vars))) %>%
    filter(is.na(timestep_died) | timestep_died > timestep) %>%
    summarise(
      n                   = n_distinct(individual_index),
      person_days_at_risk = sum(!(prev_state %in% c("U", "A", "D", "Tr"))),
      .groups = "drop")

  # --- Numerator: ACD-detected events from visit-window data ---
  numer <- df_visits %>%
    group_by(across(all_of(grouping_vars))) %>%
    filter(is.na(timestep_died) | timestep_died > timestep) %>%
    summarise(
      new_infections = sum(new_infection_at_time),
      new_cases      = sum(new_case_at_time),
      timestep       = max(timestep),
      .groups = "drop")

  # --- Join and compute rates ---
  result <- numer %>%
    left_join(denom, by = grouping_vars) %>%
    left_join(periods, by = "period") %>%
    mutate(
      incidence_ppd_infection = new_infections / person_days_at_risk,
      incidence_ppd_case      = new_cases      / person_days_at_risk,
      incidence_ppy_infection = new_infections / (person_days_at_risk / 365),
      incidence_ppy_case      = new_cases      / (person_days_at_risk / 365)
    ) %>%
    mutate(type_measure = paste(
      paste0("ACD every ", routine_visits_in_weeks[1], " weeks"),
      paste0("with ", days_catchment, " days window,"),
      paste("aggr. over ", followup_period_year*12, " mos."),
      sep = "\n")) %>%
    select(analysis_population, type_measure, timestep, sim,
           cluster_id, period, period_label,
           n, person_days_at_risk,
           new_infections, new_cases,
           incidence_ppd_infection, incidence_ppd_case,
           incidence_ppy_infection, incidence_ppy_case)

  return(result)
}


