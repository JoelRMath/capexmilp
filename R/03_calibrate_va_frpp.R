library(dplyr)
library(tidyr)

#' Build a canonical Model 0 instance from the VA Northeast FRPP slice
#'
#' Depends on make_model0_instance() from R/model0_core.R
calibrate_va_frpp <- function(
    rds_path      = "data/processed/frpp_va_northeast.rds",
    T_years       = 5L,
    r_d           = 0.05,     # Nominal portfolio discount rate
    r_s           = 0.02,     # Nominal reserve cash interest rate (0 <= r_s < r_d)
    esc_rate      = 0.03,     # Nominal annual CapEx escalation
    op_esc_rate   = 0.03,     # Nominal annual OpEx escalation
    b_esc_rate    = 0.03,     # Nominal annual reserve-deposit escalation
    c_b           = 0.15,     # Emergency capital-call penalty (15%)
    funding_ratio = 0.80,     # Year-1 reserve deposit / annual straight-line depreciation
    weibull_k     = 3.0,      # Wear-out shape parameter (NHPP minimal repair)
    seed          = 42L
) {
  bldg_raw <- readRDS(rds_path)
  
  req_cols <- c("installation_id", "installation", "rpuid", "prv",
                "repair_needs", "annual_maint", "property_use")
  missing_cols <- setdiff(req_cols, names(bldg_raw))
  if (length(missing_cols) > 0L) {
    stop("Missing expected FRPP columns: ", paste(missing_cols, collapse = ", "))
  }
  
  has_hr   <- "height_range" %in% names(bldg_raw)
  has_hft  <- "height_ft"    %in% names(bldg_raw)
  has_sqft <- "sqft"         %in% names(bldg_raw)
  
  bldg <- bldg_raw |>
    mutate(
      entity_id    = as.character(installation_id),
      entity_name  = as.character(installation),
      rpuid        = as.character(rpuid),
      prv          = as.numeric(prv),
      repair_needs = coalesce(as.numeric(repair_needs), 0),
      annual_maint = coalesce(as.numeric(annual_maint), 0),
      h_range_chr  = if (has_hr)   as.character(height_range) else NA_character_,
      h_ft_num     = if (has_hft)  as.numeric(height_ft)      else NA_real_,
      sqft_num     = if (has_sqft) as.numeric(sqft)           else NA_real_,
      has_elevator = case_when(
        grepl("> 30 feet|> 100 feet|>= 200 feet", h_range_chr) ~ TRUE,
        !is.na(h_ft_num) & h_ft_num > 30                       ~ TRUE,
        is.na(h_range_chr) & !is.na(sqft_num) & sqft_num >= 40000 ~ TRUE,
        TRUE                                                   ~ FALSE
      ),
      is_clinical = property_use %in% c("Hospital", "Outpatient Healthcare Facility")
    ) |>
    filter(!is.na(prv), prv > 0)
  
  if (nrow(bldg) < nrow(bldg_raw)) {
    warning(sprintf("Dropped %d buildings with missing or non-positive PRV.",
                    nrow(bldg_raw) - nrow(bldg)))
  }
  
  # UNIFORMAT II-style major system shares, service lives, and breakdown severity
  trade_params <- tibble(
    trade     = c("Roof", "HVAC", "Envelope", "Elevator"),
    prv_share = c(0.07,   0.20,   0.12,       0.06),
    life_yr   = c(25,     20,     35,         25),
    phi_fail  = c(0.45,   0.55,   0.35,       0.50)
  )
  
  # Expand buildings -> discrete major building systems
  systems_raw <- bldg |>
    crossing(trade_params) |>
    filter(trade != "Elevator" | has_elevator) |>
    mutate(
      sys_id = sprintf("%s_%s", rpuid, trade),
      C0     = prv * prv_share
    ) |>
    arrange(entity_id, rpuid, trade)
  
  # Anchor system effective age to empirical FRPP deterioration ratio
  bldg_totals <- systems_raw |>
    group_by(rpuid) |>
    summarise(
      repl_prv = sum(C0),
      sum_dep  = sum(C0 / life_yr),
      .groups  = "drop"
    )
  
  set.seed(seed)
  systems <- systems_raw |>
    left_join(bldg_totals, by = "rpuid") |>
    mutate(
      d_bldg  = pmin(1.20, pmax(0.10, repair_needs / repl_prv)),
      stagger = runif(n(), 0.80, 1.20),
      a0      = pmin(1.30 * life_yr, pmax(1.0, d_bldg * life_yr * stagger)),
      theta   = 1.05 * life_yr,
      m_base  = annual_maint * (C0 / life_yr) / sum_dep,
      t_bar   = case_when(
        is_clinical & a0 >= 1.15 * life_yr ~ 1L,
        is_clinical & a0 >= 1.00 * life_yr ~ 2L,
        TRUE                               ~ NA_integer_
      )
    ) |>
    select(sys_id, entity_id, entity_name, rpuid, property_use, is_clinical,
           trade, life_yr, a0, t_bar, C0, d_bldg, m_base, phi_fail, theta)
  
  # Nominal CapEx matrix [n_sys x (T + 1)] covering t = 1..T and terminal C_{i, T+1}
  n_sys <- nrow(systems)
  C_mat <- matrix(0, nrow = n_sys, ncol = T_years + 1L)
  for (k in 0:T_years) {
    C_mat[, k + 1L] <- systems$C0 * (1 + esc_rate)^k
  }
  
  # Entity-level ring-fenced reserve accounts
  entities <- systems |>
    group_by(entity_id, entity_name) |>
    summarise(
      n_bldg     = n_distinct(rpuid),
      n_sys      = n(),
      n_crit     = sum(!is.na(t_bar)),
      total_C0   = sum(C0),
      annual_dep = sum(C0 / life_yr),
      .groups    = "drop"
    ) |>
    mutate(
      B_yr1 = funding_ratio * annual_dep,
      s0    = 1.50 * B_yr1,
      S_min = 0.50 * B_yr1
    ) |>
    arrange(entity_id)
  
  # Scheduled annual deposits [E x T]
  B_mat <- matrix(0, nrow = nrow(entities), ncol = T_years)
  for (t in seq_len(T_years)) {
    B_mat[, t] <- entities$B_yr1 * (1 + b_esc_rate)^(t - 1)
  }
  
  # Self-contained nominal NHPP minimal-repair OpEx closure
  m_base_vec <- systems$m_base
  phi_vec    <- systems$phi_fail
  C0_vec     <- systems$C0
  theta_vec  <- systems$theta
  
  c_op_fun <- function(i, t_vec, a_vec) {
    lambda_yr <- ((a_vec + 1) / theta_vec[i])^weibull_k - (a_vec / theta_vec[i])^weibull_k
    base_yr   <- m_base_vec[i] + phi_vec[i] * C0_vec[i] * lambda_yr
    base_yr * (1 + op_esc_rate)^(t_vec - 1)
  }
  
  params <- list(
    T_years       = as.integer(T_years),
    r_d           = r_d,
    r_s           = r_s,
    c_b           = c_b,
    esc_rate      = esc_rate,
    op_esc_rate   = op_esc_rate,
    b_esc_rate    = b_esc_rate,
    funding_ratio = funding_ratio,
    weibull_k     = weibull_k
  )
  
  make_model0_instance(
    entities = entities,
    systems  = systems,
    C_mat    = C_mat,
    B_mat    = B_mat,
    c_op_fun = c_op_fun,
    params   = params
  )
}