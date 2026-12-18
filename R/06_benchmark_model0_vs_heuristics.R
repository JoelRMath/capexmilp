library(dplyr)
library(tidyr)

res_m0 <- readRDS("data/processed/model0_va_results.rds")
stopifnot(!is.null(res_m0$comp_sols))

inst           <- res_m0$instance
milp_sols      <- res_m0$milp_sols
comp_sols      <- res_m0$comp_sols
campus_summary <- res_m0$campus_summary

#' Simulate a myopic year-by-year heuristic under exact Model 0 accounting
solve_heuristic_entity <- function(instance, entity_id,
                                   policy = c("worst_first", "smart_greedy", "smart_greedy_bridge"),
                                   wf_age_threshold = 0.90) {
  policy <- match.arg(policy)
  
  e_idx <- match(entity_id, instance$entities$entity_id)
  ent   <- instance$entities[e_idx, , drop = FALSE]
  B_vec <- as.numeric(instance$B_mat[e_idx, ])
  
  i_keep <- which(instance$systems$entity_id == entity_id)
  sys_e  <- instance$systems[i_keep, , drop = FALSE]
  C_e    <- instance$C_mat[i_keep, , drop = FALSE]
  ct_e   <- instance$coeffs$c_tilde[i_keep, , drop = FALSE]
  
  N    <- nrow(sys_e)
  T_yr <- as.integer(instance$params$T_years)
  r_s  <- instance$params$r_s
  c_b  <- instance$params$c_b
  g_st <- instance$coeffs$gamma_start
  
  x_mat    <- matrix(0, nrow = N, ncol = T_yr)
  s_vec    <- numeric(T_yr)
  b_vec    <- numeric(T_yr)
  capex_yr <- numeric(T_yr)
  replaced <- rep(FALSE, N)
  
  s_prev <- ent$s0
  
  for (t in seq_len(T_yr)) {
    # Step 1: Mandatory deadlines due in year t (if not already replaced earlier)
    due_now <- which(!replaced & !is.na(sys_e$t_bar) & sys_e$t_bar == t)
    if (length(due_now) > 0L) {
      x_mat[due_now, t] <- 1
      replaced[due_now] <- TRUE
    }
    
    spend_t  <- sum(C_e[due_now, t])
    headroom <- s_prev + B_vec[t] - spend_t - ent$S_min
    
    # Step 2: Discretionary selection in year t
    if (policy == "worst_first") {
      if (headroom > 0) {
        cand <- which(!replaced)
        if (length(cand) > 0L) {
          rel_age <- (sys_e$a0[cand] + (t - 1)) / sys_e$life_yr[cand]
          elig    <- cand[rel_age >= wf_age_threshold]
          if (length(elig) > 0L) {
            ord <- elig[order(-((sys_e$a0[elig] + (t - 1)) / sys_e$life_yr[elig]),
                              C_e[elig, t])]
            for (i in ord) {
              if (C_e[i, t] <= headroom + 1e-9) {
                x_mat[i, t] <- 1
                replaced[i] <- TRUE
                spend_t     <- spend_t + C_e[i, t]
                headroom    <- headroom - C_e[i, t]
              }
            }
          }
        }
      }
    } else {
      # Smart Greedy pass 1: pack NPV-positive projects into available cash headroom by PI
      if (headroom > 0) {
        cand <- which(!replaced & ct_e[, t] < 0)
        if (length(cand) > 0L) {
          ord <- cand[order(-((-ct_e[cand, t]) / C_e[cand, t]))]
          for (i in ord) {
            if (C_e[i, t] <= headroom + 1e-9) {
              x_mat[i, t] <- 1
              replaced[i] <- TRUE
              spend_t     <- spend_t + C_e[i, t]
              headroom    <- headroom - C_e[i, t]
            }
          }
        }
      }
      
      # Smart Greedy + Bridge pass 2: allow voluntary call if net marginal NPV > 0
      if (policy == "smart_greedy_bridge") {
        repeat {
          cand <- which(!replaced & ct_e[, t] < 0)
          if (length(cand) == 0L) break
          
          # Exact incremental emergency call for each candidate given current headroom
          b_before <- max(0, -headroom)
          b_after  <- pmax(0, C_e[cand, t] - headroom)
          db_inc   <- b_after - b_before
          net_gain <- (-ct_e[cand, t]) - g_st[t] * c_b * db_inc
          
          pos <- which(net_gain > 1e-9)
          if (length(pos) == 0L) break
          
          # Pick highest net marginal return per CapEx dollar
          best_local <- pos[which.max(net_gain[pos] / C_e[cand[pos], t])]
          best_i     <- cand[best_local]
          
          x_mat[best_i, t] <- 1
          replaced[best_i] <- TRUE
          spend_t          <- spend_t + C_e[best_i, t]
          headroom         <- headroom - C_e[best_i, t]
        }
      }
    }
    
    # Step 3: Exact Model 0 post-spending reserve update
    capex_yr[t] <- spend_t
    post_raw    <- s_prev + B_vec[t] - spend_t
    b_vec[t]    <- max(0, ent$S_min - post_raw)
    s_vec[t]    <- (1 + r_s) * (post_raw + b_vec[t])
    s_prev      <- s_vec[t]
  }
  
  obj <- sum(ct_e * x_mat) + sum(g_st * c_b * b_vec)
  
  # Strict feasibility audits (identical to Model 0)
  crit_idx <- which(!is.na(sys_e$t_bar))
  crit_ok  <- if (length(crit_idx) > 0L) {
    all(sapply(crit_idx, \(i) sum(x_mat[i, seq_len(sys_e$t_bar[i])]) == 1))
  } else TRUE
  
  stopifnot(
    all(rowSums(x_mat) <= 1),
    crit_ok,
    all(s_vec >= (1 + r_s) * ent$S_min - 1e-6)
  )
  
  list(
    entity_id  = entity_id,
    policy     = policy,
    obj        = obj,
    n_replaced = as.integer(sum(x_mat)),
    capex_tot  = sum(capex_yr),
    emerg_tot  = sum(b_vec),
    x_mat      = x_mat,
    s_vec      = s_vec,
    b_vec      = b_vec,
    capex_yr   = capex_yr
  )
}

# ------------------------------------------------------------------
# 1. Run All Three Heuristics Across All 24 Entities
# ------------------------------------------------------------------
eids <- inst$entities$entity_id

wf_sols  <- setNames(lapply(eids, \(id) solve_heuristic_entity(inst, id, "worst_first")), eids)
sg_sols  <- setNames(lapply(eids, \(id) solve_heuristic_entity(inst, id, "smart_greedy")), eids)
sgb_sols <- setNames(lapply(eids, \(id) solve_heuristic_entity(inst, id, "smart_greedy_bridge")), eids)

# Dominance audit: Model 0 MILP must be <= every feasible heuristic on every campus
for (id in eids) {
  m_obj <- milp_sols[[id]]$obj_milp
  stopifnot(
    m_obj <= comp_sols[[id]]$obj + 1e-4,
    m_obj <= wf_sols[[id]]$obj   + 1e-4,
    m_obj <= sg_sols[[id]]$obj   + 1e-4,
    m_obj <= sgb_sols[[id]]$obj  + 1e-4
  )
}
cat("PASS: Exact feasibility and MILP optimality dominance verified on all 24 campuses.\n\n")

# ------------------------------------------------------------------
# 2. Assemble Portfolio & Campus Comparison Tables (Compliance Anchor)
# ------------------------------------------------------------------
bench_campus <- campus_summary |>
  select(entity_id, label, n_bldg, n_sys, n_crit, comp_obj_M, milp_obj_M) |>
  mutate(
    wf_save_M   = comp_obj_M - sapply(entity_id, \(id) wf_sols[[id]]$obj) / 1e6,
    sg_save_M   = comp_obj_M - sapply(entity_id, \(id) sg_sols[[id]]$obj) / 1e6,
    sgb_save_M  = comp_obj_M - sapply(entity_id, \(id) sgb_sols[[id]]$obj) / 1e6,
    milp_save_M = comp_obj_M - milp_obj_M,
    
    wf_capex_M   = sapply(entity_id, \(id) wf_sols[[id]]$capex_tot) / 1e6,
    sg_capex_M   = sapply(entity_id, \(id) sg_sols[[id]]$capex_tot) / 1e6,
    sgb_capex_M  = sapply(entity_id, \(id) sgb_sols[[id]]$capex_tot) / 1e6,
    milp_capex_M = sapply(entity_id, \(id) sum(milp_sols[[id]]$capex_mat)) / 1e6,
    
    wf_emerg_M   = sapply(entity_id, \(id) wf_sols[[id]]$emerg_tot) / 1e6,
    sg_emerg_M   = sapply(entity_id, \(id) sg_sols[[id]]$emerg_tot) / 1e6,
    sgb_emerg_M  = sapply(entity_id, \(id) sgb_sols[[id]]$emerg_tot) / 1e6,
    milp_emerg_M = sapply(entity_id, \(id) sum(milp_sols[[id]]$b_mat)) / 1e6,
    
    wf_n_rep   = sapply(entity_id, \(id) wf_sols[[id]]$n_replaced),
    sg_n_rep   = sapply(entity_id, \(id) sg_sols[[id]]$n_replaced),
    sgb_n_rep  = sapply(entity_id, \(id) sgb_sols[[id]]$n_replaced),
    milp_n_rep = sapply(entity_id, \(id) as.integer(sum(milp_sols[[id]]$x_mat))),
    
    gain_vs_wf_M  = milp_save_M - wf_save_M,
    gain_vs_sg_M  = milp_save_M - sg_save_M,
    gain_vs_sgb_M = milp_save_M - sgb_save_M
  )

comp_capex_tot <- sum(sapply(comp_sols, `[[`, "capex_tot")) / 1e6
comp_emerg_tot <- sum(sapply(comp_sols, `[[`, "emerg_tot")) / 1e6
comp_n_rep_tot <- sum(sapply(comp_sols, `[[`, "n_replaced"))

policy_scorecard <- tibble(
  Policy = c(
    "0. Compliance-Only (Anchor)",
    "1. Worst-First (Age >= 90%)",
    "2. Smart Greedy (Myopic PI)",
    "3. Smart Greedy + Bridge",
    "4. Model 0 (Exact MILP)"
  ),
  Replaced = c(
    comp_n_rep_tot,
    sum(bench_campus$wf_n_rep),
    sum(bench_campus$sg_n_rep),
    sum(bench_campus$sgb_n_rep),
    sum(bench_campus$milp_n_rep)
  ),
  CapEx_M = round(c(
    comp_capex_tot,
    sum(bench_campus$wf_capex_M),
    sum(bench_campus$sg_capex_M),
    sum(bench_campus$sgb_capex_M),
    sum(bench_campus$milp_capex_M)
  ), 1),
  Emerg_M = round(c(
    comp_emerg_tot,
    sum(bench_campus$wf_emerg_M),
    sum(bench_campus$sg_emerg_M),
    sum(bench_campus$sgb_emerg_M),
    sum(bench_campus$milp_emerg_M)
  ), 1),
  Savings_M = round(c(
    0.0,
    sum(bench_campus$wf_save_M),
    sum(bench_campus$sg_save_M),
    sum(bench_campus$sgb_save_M),
    sum(bench_campus$milp_save_M)
  ), 2)
) |>
  mutate(
    Pct_of_Opt = round(100 * Savings_M / Savings_M[5], 1),
    Gap_to_Opt_M = round(Savings_M[5] - Savings_M, 2)
  )

cat("=== Portfolio Policy Scorecard (Savings vs. Compliance-Only Baseline) ===\n")
print(policy_scorecard, width = Inf)

cat("\n=== Campuses Where MILP Beats Smart Greedy (Sorted by Gain vs. Smart Greedy) ===\n")
bench_campus |>
  arrange(desc(gain_vs_sg_M), desc(gain_vs_wf_M)) |>
  select(label, wf_save_M, sg_save_M, sgb_save_M, milp_save_M,
         gain_vs_wf_M, gain_vs_sg_M, gain_vs_sgb_M) |>
  mutate(across(where(is.numeric), \(x) round(x, 2))) |>
  print(n = 15, width = Inf)

saveRDS(
  list(
    policy_scorecard = policy_scorecard,
    bench_campus     = bench_campus,
    wf_sols          = wf_sols,
    sg_sols          = sg_sols,
    sgb_sols         = sgb_sols
  ),
  file = "data/processed/model0_heuristics_benchmark.rds"
)
cat("\nCached benchmark results to data/processed/model0_heuristics_benchmark.rds\n")