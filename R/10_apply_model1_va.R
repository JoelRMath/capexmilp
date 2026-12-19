library(dplyr)
library(tidyr)

source("R/model0_core.R")
source("R/model1_core.R")

res_m0 <- readRDS("data/processed/model0_va_results.rds")
inst0  <- res_m0$instance
eids   <- as.character(inst0$entities$entity_id)
lbl_map <- setNames(res_m0$campus_summary$label, as.character(res_m0$campus_summary$entity_id))

# ------------------------------------------------------------------
# 1. Attach Baseline Model 1 Procurement Parameters
# ------------------------------------------------------------------
F_base  <- c(HVAC = 250e3, Roof = 200e3, Envelope = 175e3, Elevator = 150e3)
d_trade <- c(HVAC = 0.06,  Roof = 0.06,  Envelope = 0.06,  Elevator = 0.06)
Q_base  <- c(HVAC = 100e6, Roof = 55e6, Envelope = 50e6, Elevator = 55e6)
K_min   <- 3L

inst1 <- attach_model1_params(
  inst0,
  F_base  = F_base,
  d_trade = d_trade,
  Q_base  = Q_base,
  K_min   = K_min
)
mp     <- inst1$m1_params
trades <- mp$trades
T_yr   <- as.integer(inst1$params$T_years)

#' Evaluate any fixed replacement schedule x_mat under exact Model 1a accounting
eval_schedule_under_m1a <- function(instance, entity_id, x_mat) {
  mp     <- instance$m1_params
  e_idx  <- match(entity_id, as.character(instance$entities$entity_id))
  ent    <- instance$entities[e_idx, , drop = FALSE]
  B_vec  <- as.numeric(instance$B_mat[e_idx, ])
  i_keep <- which(as.character(instance$systems$entity_id) == entity_id)
  sys_e  <- instance$systems[i_keep, , drop = FALSE]
  C_e    <- instance$C_mat[i_keep, seq_len(T_yr), drop = FALSE]
  ct_e   <- instance$coeffs$c_tilde[i_keep, seq_len(T_yr), drop = FALSE]
  
  r_s  <- instance$params$r_s
  c_b  <- instance$params$c_b
  g_st <- instance$coeffs$gamma_start
  tr_e <- as.character(sys_e[[mp$trade_col]])
  tr_u <- unique(tr_e)
  
  y_mat <- matrix(0, nrow = length(tr_u), ncol = T_yr, dimnames = list(tr_u, paste0("t", seq_len(T_yr))))
  F_sub <- matrix(0, nrow = length(tr_u), ncol = T_yr)
  for (p in seq_along(tr_u)) {
    idx_m <- which(tr_e == tr_u[p])
    y_mat[p, ] <- as.numeric(colSums(x_mat[idx_m, , drop = FALSE]) > 0)
    F_sub[p, ] <- as.numeric(mp$F_arr[as.character(entity_id), tr_u[p], seq_len(T_yr)])
  }
  
  s_vec <- numeric(T_yr); b_vec <- numeric(T_yr)
  capex_yr <- numeric(T_yr); mob_yr <- numeric(T_yr)
  s_prev <- ent$s0
  
  for (t in seq_len(T_yr)) {
    capex_yr[t] <- sum(C_e[, t] * x_mat[, t])
    mob_yr[t]   <- sum(F_sub[, t] * y_mat[, t])
    post_raw    <- s_prev + B_vec[t] - capex_yr[t] - mob_yr[t]
    b_vec[t]    <- max(0, ent$S_min - post_raw)
    s_vec[t]    <- (1 + r_s) * (post_raw + b_vec[t])
    s_prev      <- s_vec[t]
  }
  
  obj <- sum(ct_e * x_mat) + sum(sweep(F_sub, 2, g_st, "*") * y_mat) + sum(g_st * c_b * b_vec)
  
  list(
    obj        = obj,
    n_replaced = as.integer(sum(x_mat)),
    n_mob      = as.integer(sum(y_mat)),
    capex_tot  = sum(capex_yr),
    mob_tot    = sum(mob_yr),
    emerg_tot  = sum(b_vec),
    y_mat      = y_mat,
    s_vec      = s_vec,
    b_vec      = b_vec
  )
}

# ------------------------------------------------------------------
# 2. Solve Model 1a Across All 24 Campuses + Evaluate M0 Under 1a Fees
# ------------------------------------------------------------------
cat("Solving Model 1a (24 independent entities)...\n")
comp_m1a_sols <- setNames(lapply(eids, \(id) eval_compliance_baseline_m1a(inst1, id)), eids)
m0_in_1a_sols <- setNames(lapply(eids, \(id) eval_schedule_under_m1a(inst1, id, res_m0$milp_sols[[id]]$x_mat)), eids)
m1a_sols      <- setNames(lapply(eids, \(id) solve_model1a(inst1, entity_ids = id)), eids)

# Self-consistency & optimality dominance audits for Model 1a
for (id in eids) {
  s1a <- m1a_sols[[id]]
  chk <- eval_schedule_under_m1a(inst1, id, s1a$x_mat)
  stopifnot(
    s1a$status == "Optimal",
    s1a$max_res_err < 1e-4,
    s1a$no_arb_ok,
    abs(chk$obj - s1a$obj_milp) < 1e-3,
    s1a$obj_milp <= comp_m1a_sols[[id]]$obj + 1e-4,
    s1a$obj_milp <= m0_in_1a_sols[[id]]$obj + 1e-4
  )
}
solo_objs <- setNames(vapply(eids, \(id) m1a_sols[[id]]$obj_milp, numeric(1)), eids)
comp_objs <- setNames(vapply(eids, \(id) comp_m1a_sols[[id]]$obj, numeric(1)), eids)
m0_1a_objs <- setNames(vapply(eids, \(id) m0_in_1a_sols[[id]]$obj, numeric(1)), eids)

cat(sprintf("PASS: Model 1a optimal on all 24 entities in %.0f ms total.\n",
            sum(vapply(m1a_sols, `[[`, numeric(1), "solve_ms"))))

# ------------------------------------------------------------------
# 3. Inspect Model 1a Trade-by-Year Spend vs. Regional Thresholds
# ------------------------------------------------------------------
# Assemble full portfolio x_mat for Model 1a to compare cleanly with Model 1b
x_m1a_full <- matrix(0, nrow = nrow(inst1$systems), ncol = T_yr)
for (id in eids) {
  i_keep <- which(as.character(inst1$systems$entity_id) == id)
  x_m1a_full[i_keep, ] <- m1a_sols[[id]]$x_mat
}

summarize_trade_year <- function(x_mat, z_mat = NULL) {
  tr_i <- as.character(inst1$systems[[mp$trade_col]])
  e_i  <- as.character(inst1$systems$entity_id)
  rows <- list()
  for (tr in trades) {
    ii <- which(tr_i == tr)
    for (t in seq_len(T_yr)) {
      active_ii <- ii[x_mat[ii, t] > 0.5]
      spend_M   <- sum(inst1$C_mat[active_ii, t]) / 1e6
      n_camp    <- length(unique(e_i[active_ii]))
      n_sys     <- length(active_ii)
      q_M       <- mp$Q_mat[tr, t] / 1e6
      k_req     <- mp$K_min[tr]
      rows[[length(rows) + 1L]] <- tibble(
        trade   = tr,
        year    = t,
        spend_M = spend_M,
        campuses = n_camp,
        systems = n_sys,
        Q_M     = q_M,
        K_req   = k_req,
        qual    = (spend_M >= q_M - 1e-9) & (n_camp >= k_req),
        z_on    = if (!is.null(z_mat)) as.integer(z_mat[tr, t] > 0.5) else NA_integer_
      )
    }
  }
  bind_rows(rows)
}

ty_m1a <- summarize_trade_year(x_m1a_full)

# ------------------------------------------------------------------
# 4. Solve Model 1b: LP Relaxations + Fair & Unfair MIPs
# ------------------------------------------------------------------
cat("\nSolving Model 1b LP relaxations (Naive vs. Raw RLT)...\n")
m1b_lp_rlt <- solve_model1b(
  inst1, solo_objs = solo_objs,
  enforce_no_harm = TRUE, use_entity_floor = FALSE, use_solo_anchor = FALSE,
  threshold_form = "rlt", lp_only = TRUE
)
m1b_lp_naive <- solve_model1b(
  inst1, solo_objs = solo_objs,
  enforce_no_harm = TRUE, use_entity_floor = FALSE, use_solo_anchor = FALSE,
  threshold_form = "naive", lp_only = TRUE
)

cat("Solving Model 1b (Primary: RLT + Entity-Floor & Solo-Anchor Cuts + No-Harm)...\n")
m1b_fair <- solve_model1b(
  inst1,
  solo_objs        = solo_objs,
  enforce_no_harm  = TRUE,
  use_entity_floor = TRUE,
  use_solo_anchor  = TRUE,
  threshold_form   = "rlt",
  mip_rel_gap      = 1e-4,
  mip_abs_gap      = 1e-3,
  time_limit       = 120
)
all_disc_objs <- m1b_fair$all_disc_objs

m1b_lp_cuts <- solve_model1b(
  inst1, solo_objs = solo_objs, all_disc_objs = all_disc_objs,
  enforce_no_harm = TRUE, use_entity_floor = TRUE, use_solo_anchor = TRUE,
  threshold_form = "rlt", lp_only = TRUE
)

cat("Solving Model 1b (Auxiliary: RLT + Cuts, No-Harm OFF for Price of Fairness)...\n")
m1b_unfair <- solve_model1b(
  inst1,
  solo_objs        = solo_objs,
  all_disc_objs    = all_disc_objs,
  enforce_no_harm  = FALSE,
  use_entity_floor = TRUE,
  use_solo_anchor  = TRUE,
  threshold_form   = "rlt",
  mip_rel_gap      = 1e-4,
  mip_abs_gap      = 1e-3,
  time_limit       = 120
)

cat(sprintf("\nAll-Discount Theoretical Ceiling: $%.3fM (Max Possible Dividend = +$%.3fM)\n",
            sum(all_disc_objs) / 1e6, (sum(solo_objs) - sum(all_disc_objs)) / 1e6))
cat(sprintf("LP Bounds: Naive = $%.3fM | Raw RLT = $%.3fM | Cut-Tightened RLT = $%.3fM\n",
            m1b_lp_naive$obj_milp / 1e6, m1b_lp_rlt$obj_milp / 1e6, m1b_lp_cuts$obj_milp / 1e6))
cat(sprintf("Model 1b Fair   [%s] in %.2f s | obj = $%.3fM | dual = $%.3fM | gap = %.4f%% | rlt = %.2e | res = %.2e\n",
            m1b_fair$status, m1b_fair$solve_ms / 1000, m1b_fair$obj_milp / 1e6,
            m1b_fair$mip_dual_bound / 1e6, 100 * m1b_fair$mip_gap,
            m1b_fair$max_rlt_err, m1b_fair$max_res_err))
cat(sprintf("Model 1b Unfair [%s] in %.2f s | obj = $%.3fM | dual = $%.3fM | gap = %.4f%% | rlt = %.2e | res = %.2e\n",
            m1b_unfair$status, m1b_unfair$solve_ms / 1000, m1b_unfair$obj_milp / 1e6,
            m1b_unfair$mip_dual_bound / 1e6, 100 * m1b_unfair$mip_gap,
            m1b_unfair$max_rlt_err, m1b_unfair$max_res_err))

# Strict structural & accounting audits
mip_tol <- max(1e-2, 2e-4 * max(abs(m1b_fair$obj_milp), abs(m1b_unfair$obj_milp)))
stopifnot(
  m1b_fair$max_rlt_err < 1e-6,
  m1b_fair$max_res_err < 1e-3,
  m1b_fair$no_arb_ok,
  m1b_fair$no_harm_ok,
  m1b_fair$obj_milp <= sum(solo_objs) + mip_tol,
  m1b_unfair$max_rlt_err < 1e-6,
  m1b_unfair$max_res_err < 1e-3,
  m1b_unfair$no_arb_ok,
  m1b_unfair$mip_dual_bound <= m1b_fair$obj_milp + mip_tol
)

if (m1b_fair$status == "Optimal" && m1b_unfair$status == "Optimal") {
  stopifnot(m1b_unfair$obj_milp <= m1b_fair$obj_milp + mip_tol)
  cat("PASS: Both Model 1b runs proved optimal within 0.01% gap.\n")
} else {
  warning("At least one Model 1b run hit time_limit; compare dual bounds before interpreting Price of Fairness.")
}

# ------------------------------------------------------------------
# 5. Diagnostic Tables: Portfolio Scorecard, Trade-Year Bundles, Campus Gains
# ------------------------------------------------------------------
base_comp_M <- sum(comp_objs) / 1e6
base_tot_M  <- (sum(inst1$coeffs$K0) + sum(comp_objs)) / 1e6

m1_scorecard <- tibble(
  Stage = c(
    "0. Compliance-Only (1a fees)",
    "1. Model 0 Plan (evaluated w/ 1a fees)",
    "2. Model 1a (Siloed Mobilization)",
    "3. Model 1b (Regional RLT + No-Harm)",
    "4. Model 1b (Regional RLT, No-Harm OFF)"
  ),
  Replaced = c(
    sum(vapply(comp_m1a_sols, `[[`, integer(1), "n_replaced")),
    sum(vapply(m0_in_1a_sols, `[[`, integer(1), "n_replaced")),
    sum(x_m1a_full),
    sum(m1b_fair$x_mat),
    sum(m1b_unfair$x_mat)
  ),
  Visits = c(
    sum(vapply(comp_m1a_sols, `[[`, integer(1), "n_mob")),
    sum(vapply(m0_in_1a_sols, `[[`, integer(1), "n_mob")),
    sum(vapply(m1a_sols, \(s) as.integer(sum(s$y_mat)), integer(1))),
    as.integer(sum(m1b_fair$y_mat)),
    as.integer(sum(m1b_unfair$y_mat))
  ),
  Gross_CapEx_M = round(c(
    sum(vapply(comp_m1a_sols, `[[`, numeric(1), "capex_tot")),
    sum(vapply(m0_in_1a_sols, `[[`, numeric(1), "capex_tot")),
    sum(vapply(m1a_sols, \(s) sum(s$capex_mat), numeric(1))),
    sum(m1b_fair$gross_capex_mat),
    sum(m1b_unfair$gross_capex_mat)
  ) / 1e6, 1),
  Discount_M = round(c(
    0, 0, 0,
    sum(m1b_fair$disc_cash_mat),
    sum(m1b_unfair$disc_cash_mat)
  ) / 1e6, 2),
  Mob_Fees_M = round(c(
    sum(vapply(comp_m1a_sols, `[[`, numeric(1), "mob_tot")),
    sum(vapply(m0_in_1a_sols, `[[`, numeric(1), "mob_tot")),
    sum(vapply(m1a_sols, \(s) sum(s$mob_mat), numeric(1))),
    sum(m1b_fair$mob_mat),
    sum(m1b_unfair$mob_mat)
  ) / 1e6, 2),
  Emerg_M = round(c(
    sum(vapply(comp_m1a_sols, `[[`, numeric(1), "emerg_tot")),
    sum(vapply(m0_in_1a_sols, `[[`, numeric(1), "emerg_tot")),
    sum(vapply(m1a_sols, \(s) sum(s$b_mat), numeric(1))),
    sum(m1b_fair$b_mat),
    sum(m1b_unfair$b_mat)
  ) / 1e6, 1),
  Savings_vs_Comp_M = round(c(
    0,
    base_comp_M - sum(m0_1a_objs) / 1e6,
    base_comp_M - sum(solo_objs) / 1e6,
    base_comp_M - m1b_fair$obj_milp / 1e6,
    base_comp_M - m1b_unfair$obj_milp / 1e6
  ), 2)
) |>
  mutate(
    Delta_vs_Prev_M = round(c(0, diff(Savings_vs_Comp_M)), 2),
    Cost_Red_Pct    = round(100 * Savings_vs_Comp_M / base_tot_M, 2)
  )

cat("\n=== Portfolio Progression Scorecard (Model 1a & Model 1b) ===\n")
print(m1_scorecard, width = Inf)

# Trade-by-year bundle comparison
ty_m1b <- summarize_trade_year(m1b_fair$x_mat, m1b_fair$z_mat)
ty_compare <- ty_m1a |>
  select(trade, year, Q_M, K_req,
         m1a_spend_M = spend_M, m1a_camp = campuses, m1a_qual = qual) |>
  left_join(
    ty_m1b |>
      select(trade, year, m1b_spend_M = spend_M, m1b_camp = campuses, z_on),
    by = c("trade", "year")
  ) |>
  mutate(
    disc_cash_M = ifelse(z_on == 1L, m1b_spend_M * mp$d_vec[trade], 0),
    bundle_type = case_when(
      z_on == 0L ~ "—",
      m1a_qual   ~ "Organic (already >= Q,K)",
      TRUE       ~ "Coordinated (shifted to qualify)"
    ),
    across(c(Q_M, m1a_spend_M, m1b_spend_M, disc_cash_M), \(x) round(x, 2))
  )

cat("\n=== Trade-by-Year Volume & Regional Bundle Activation (Model 1a -> Model 1b Fair) ===\n")
print(ty_compare, n = 20, width = Inf)

# Campus-level coordination dividend & schedule shift audit
campus_m1 <- tibble(entity_id = eids, label = unname(lbl_map[eids])) |>
  rowwise() |>
  mutate(
    i_idx = list(which(as.character(inst1$systems$entity_id) == entity_id)),
    m0_visits      = m0_in_1a_sols[[entity_id]]$n_mob,
    m1a_visits     = as.integer(sum(m1a_sols[[entity_id]]$y_mat)),
    m1b_visits     = as.integer(sum(m1b_fair$y_mat[m1b_fair$em_df$entity_id == entity_id, , drop = FALSE])),
    m1a_rep        = as.integer(sum(m1a_sols[[entity_id]]$x_mat)),
    m1b_rep        = as.integer(sum(m1b_fair$x_mat[i_idx, , drop = FALSE])),
    # Systems replaced in both 1a and 1b but shifted to a different year
    n_shifted_yr   = {
      x1a <- m1a_sols[[entity_id]]$x_mat
      x1b <- m1b_fair$x_mat[i_idx, , drop = FALSE]
      t1a <- apply(x1a, 1, \(r) ifelse(any(r > 0.5), which.max(r), 0L))
      t1b <- apply(x1b, 1, \(r) ifelse(any(r > 0.5), which.max(r), 0L))
      sum(t1a > 0L & t1b > 0L & t1a != t1b)
    },
    n_added_sys    = {
      x1a <- m1a_sols[[entity_id]]$x_mat
      x1b <- m1b_fair$x_mat[i_idx, , drop = FALSE]
      sum(rowSums(x1a) == 0 & rowSums(x1b) == 1)
    },
    batch_gain_k   = (m0_1a_objs[entity_id] - solo_objs[entity_id]) / 1e3,
    bundle_gain_M  = (solo_objs[entity_id] - m1b_fair$entity_objs[entity_id]) / 1e6,
    unfair_gain_M  = (solo_objs[entity_id] - m1b_unfair$entity_objs[entity_id]) / 1e6,
    disc_cash_M    = sum(m1b_fair$disc_cash_mat[entity_id, ]) / 1e6,
    emerg_diff_M   = (sum(m1b_fair$b_mat[entity_id, ]) - sum(m1a_sols[[entity_id]]$b_mat)) / 1e6
  ) |>
  ungroup() |>
  select(-i_idx) |>
  arrange(desc(bundle_gain_M))

cat("\n=== Campus-Level Model 1a Batching & Model 1b Coordination Dividend ===\n")
campus_m1 |>
  mutate(
    batch_gain_k  = round(batch_gain_k, 1),
    bundle_gain_M = round(bundle_gain_M, 2),
    unfair_gain_M = round(unfair_gain_M, 2),
    disc_cash_M   = round(disc_cash_M, 2),
    emerg_diff_M  = round(emerg_diff_M, 2)
  ) |>
  print(n = 24, width = Inf)

# Highlight any campuses harmed when No-Harm safeguard is turned off
harmed <- campus_m1 |> filter(unfair_gain_M < -1e-4)
cat(sprintf("\nPrice of Fairness: $%.3fM | Campuses harmed if No-Harm OFF: %d\n",
            (m1b_fair$obj_milp - m1b_unfair$obj_milp) / 1e6, nrow(harmed)))
if (nrow(harmed) > 0L) print(harmed |> select(label, bundle_gain_M, unfair_gain_M))

# Exact LP gap report for Model 1b Fair
lp_gap_rlt_pct <- 100 * abs(m1b_fair$obj_milp - m1b_lp_rlt$obj_milp) / abs(m1b_fair$obj_milp)
lp_gap_nai_pct <- 100 * abs(m1b_fair$obj_milp - m1b_lp_naive$obj_milp) / abs(m1b_fair$obj_milp)
cat(sprintf("LP-to-MIP Gap (Model 1b Fair): RLT = %.3f%% vs. Naive = %.3f%%\n",
            lp_gap_rlt_pct, lp_gap_nai_pct))

saveRDS(
  list(
    instance      = inst1,
    comp_m1a_sols = comp_m1a_sols,
    m0_in_1a_sols = m0_in_1a_sols,
    m1a_sols      = m1a_sols,
    m1b_fair      = m1b_fair,
    m1b_unfair    = m1b_unfair,
    m1b_lp_rlt    = m1b_lp_rlt,
    m1b_lp_naive  = m1b_lp_naive,
    m1_scorecard  = m1_scorecard,
    ty_compare    = ty_compare,
    campus_m1     = campus_m1
  ),
  file = "data/processed/model1_va_results.rds"
)
cat("\nCached Model 1 results to data/processed/model1_va_results.rds\n")