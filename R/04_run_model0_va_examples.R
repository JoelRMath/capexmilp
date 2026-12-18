source("R/model0_core.R")
source("R/03_calibrate_va_frpp.R")

# Helper: compact entity-level summary row from a single-entity solve
summarize_entity_sol <- function(sol) {
  m     <- sol$meta
  ent   <- m$entities[1, ]
  sys   <- m$systems
  min_c <- apply(m$ct_sub, 1, min)
  
  tibble(
    entity_id      = ent$entity_id,
    entity_name    = substr(ent$entity_name, 1, 28),
    n_bldg         = ent$n_bldg,
    n_sys          = m$N,
    n_npv_pos      = sum(min_c < 0),
    n_crit         = sum(!is.na(sys$t_bar)),
    n_replaced     = sum(sol$x_mat),
    capex_M        = round(sum(sol$capex_mat) / 1e6, 2),
    emerg_call_M   = round(sum(sol$b_mat) / 1e6, 2),
    net_savings_M  = round(-sol$obj_milp / 1e6, 2), # > 0 means beats do-nothing K0
    lp_gap_pct     = round(sol$lp_gap_pct, 4),
    solve_ms       = round(sol$solve_ms, 1),
    no_arb_ok      = sol$no_arb_ok,
    max_bal_err    = signif(sol$max_bal_err, 2)
  )
}

# Helper: year-by-year cash-flow and replacement schedule for a single-entity solve
year_schedule_tbl <- function(sol) {
  m     <- sol$meta
  ent   <- m$entities[1, ]
  T_yr  <- m$T_yr
  floor <- (1 + m$r_s) * ent$S_min
  
  tibble(
    year          = seq_len(T_yr),
    n_replaced    = as.integer(colSums(sol$x_mat)),
    deposit_M     = round(as.numeric(m$B_sub[1, ]) / 1e6, 2),
    capex_M       = round(as.numeric(sol$capex_mat[1, ]) / 1e6, 2),
    emerg_call_M  = round(as.numeric(sol$b_mat[1, ]) / 1e6, 2),
    reserve_end_M = round(as.numeric(sol$s_mat[1, ]) / 1e6, 2),
    floor_end_M   = round(floor / 1e6, 2)
  )
}

# 1. Build canonical Model 0 instance from VA Northeast FRPP data
inst <- calibrate_va_frpp()

cat("=== VA Northeast Entity Size Distribution (24 Entities) ===\n")
inst$entities |>
  arrange(n_bldg, n_sys) |>
  select(entity_id, entity_name, n_bldg, n_sys, n_crit, B_yr1) |>
  mutate(B_yr1_M = round(B_yr1 / 1e6, 2)) |>
  select(-B_yr1) |>
  print(n = 24, width = Inf)

# 2. Pick 4 representative campuses across building counts (small -> medium -> large -> max)
ranked <- inst$entities |> filter(n_bldg >= 3) |> arrange(n_bldg, n_sys)
pick_idx <- unique(round(seq(1, nrow(ranked), length.out = 4)))
sample_ids <- ranked$entity_id[pick_idx]

sample_sols <- setNames(
  lapply(sample_ids, \(id) solve_model0(inst, entity_ids = id)),
  sample_ids
)

cat("\n=== Model 0: Four Representative Campuses ===\n")
bind_rows(lapply(sample_sols, summarize_entity_sol)) |> print(width = Inf)

# 3. Inspect year-by-year schedule for the medium (~10-15 bldg) and largest campus
med_id <- sample_ids[2]
max_id <- sample_ids[length(sample_ids)]

cat(sprintf("\n=== Year-by-Year Schedule: Medium Campus (%s — %s) ===\n",
            med_id, sample_sols[[med_id]]$meta$entities$entity_name[1]))
year_schedule_tbl(sample_sols[[med_id]]) |> print()

cat(sprintf("\n=== Year-by-Year Schedule: Largest Campus (%s — %s) ===\n",
            max_id, sample_sols[[max_id]]$meta$entities$entity_name[1]))
year_schedule_tbl(sample_sols[[max_id]]) |> print()

# 4. System-level inspection on medium campus: what got replaced vs. deferred?
sol_med <- sample_sols[[med_id]]
rep_yr  <- apply(sol_med$x_mat, 1, \(r) if (any(r == 1)) which(r == 1)[1] else NA_integer_)

sys_inspect <- sol_med$meta$systems |>
  mutate(
    age_pct     = round(100 * a0 / life_yr, 1),
    C0_k        = round(C0 / 1e3, 1),
    best_ct_k   = round(apply(sol_med$meta$ct_sub, 1, min) / 1e3, 1),
    replaced_yr = rep_yr
  ) |>
  filter(best_ct_k < 0 | !is.na(t_bar) | !is.na(replaced_yr)) |>
  arrange(is.na(replaced_yr), replaced_yr, best_ct_k) |>
  select(sys_id, trade, age_pct, t_bar, C0_k, best_ct_k, replaced_yr)

cat(sprintf("\n=== System Decisions (NPV-Positive / Critical) for %s ===\n", med_id))
print(sys_inspect, n = 25, width = Inf)

# 5. Quick full-portfolio check: all 24 entities solved independently vs. jointly
all_solo <- lapply(inst$entities$entity_id, \(id) solve_model0(inst, entity_ids = id))
all_sum  <- bind_rows(lapply(all_solo, summarize_entity_sol))
joint    <- solve_model0(inst)

cat("\n=== Full Portfolio Sanity Check (All 24 Entities, 320 Buildings) ===\n")
all_sum |>
  summarise(
    total_bldg     = sum(n_bldg),
    total_sys      = sum(n_sys),
    total_npv_pos  = sum(n_npv_pos),
    total_crit     = sum(n_crit),
    total_replaced = sum(n_replaced),
    total_capex_M  = round(sum(capex_M), 2),
    total_emerg_M  = round(sum(emerg_call_M), 2),
    total_save_M   = round(sum(net_savings_M), 2),
    max_lp_gap_pct = max(lp_gap_pct),
    sum_solo_ms    = round(sum(solve_ms), 1),
    joint_solve_ms = round(joint$solve_ms, 1),
    decouple_err   = signif(abs(joint$obj_milp - sum(sapply(all_solo, `[[`, "obj_milp"))), 3),
    all_no_arb_ok  = all(no_arb_ok) && joint$no_arb_ok
  ) |>
  print(width = Inf)
