library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

source("R/model0_core.R")
source("R/03_calibrate_va_frpp.R")

# ------------------------------------------------------------------
# Helpers: Salvage Weighting + Self-Contained Heuristic Evaluator
# ------------------------------------------------------------------
apply_salvage_weight <- function(inst, alpha = 1.0) {
  if (abs(alpha - 1.0) < 1e-12) return(inst)
  
  T_yr   <- as.integer(inst$params$T_years)
  g_st   <- inst$coeffs$gamma_start
  g_T    <- inst$coeffs$gamma_end[T_yr]
  V_init <- inst$C_mat[, 1L] *
    pmax(0, 1 - inst$systems$a0 / inst$systems$life_yr)
  
  # Confirm exact c_tilde algebraic identity before scaling salvage
  ct_check <- sweep(inst$C_mat[, seq_len(T_yr), drop = FALSE], 2, g_st, "*") -
    inst$coeffs$dO - g_T * inst$coeffs$dV
  stopifnot(max(abs(ct_check - inst$coeffs$c_tilde)) < 1e-6)
  
  inst2 <- inst
  inst2$coeffs$dV      <- alpha * inst$coeffs$dV
  inst2$coeffs$V_never <- alpha * inst$coeffs$V_never
  inst2$coeffs$c_tilde <- inst$coeffs$c_tilde + (1 - alpha) * g_T * inst$coeffs$dV
  inst2$coeffs$K0      <- inst$coeffs$O_never + alpha * (V_init - g_T * inst$coeffs$V_never)
  inst2
}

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
  replaced <- rep(FALSE, N)
  s_prev   <- ent$s0
  
  for (t in seq_len(T_yr)) {
    due_now <- which(!replaced & !is.na(sys_e$t_bar) & sys_e$t_bar == t)
    if (length(due_now) > 0L) {
      x_mat[due_now, t] <- 1
      replaced[due_now] <- TRUE
    }
    
    spend_t  <- sum(C_e[due_now, t])
    headroom <- s_prev + B_vec[t] - spend_t - ent$S_min
    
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
      
      if (policy == "smart_greedy_bridge") {
        repeat {
          cand <- which(!replaced & ct_e[, t] < 0)
          if (length(cand) == 0L) break
          
          b_before <- max(0, -headroom)
          b_after  <- pmax(0, C_e[cand, t] - headroom)
          db_inc   <- b_after - b_before
          net_gain <- (-ct_e[cand, t]) - g_st[t] * c_b * db_inc
          
          pos <- which(net_gain > 1e-9)
          if (length(pos) == 0L) break
          
          best_i <- cand[pos[which.max(net_gain[pos] / C_e[cand[pos], t])]]
          x_mat[best_i, t] <- 1
          replaced[best_i] <- TRUE
          spend_t          <- spend_t + C_e[best_i, t]
          headroom         <- headroom - C_e[best_i, t]
        }
      }
    }
    
    post_raw <- s_prev + B_vec[t] - spend_t
    b_vec[t] <- max(0, ent$S_min - post_raw)
    s_vec[t] <- (1 + r_s) * (post_raw + b_vec[t])
    s_prev   <- s_vec[t]
  }
  
  list(
    obj       = sum(ct_e * x_mat) + sum(g_st * c_b * b_vec),
    emerg_tot = sum(b_vec)
  )
}

# Evaluate all 24 entities for a single parameter configuration
eval_scenario <- function(c_b = 0.15, funding_ratio = 0.80,
                          salvage_mult = 1.00, weibull_k = 3.0) {
  t0   <- proc.time()[["elapsed"]]
  inst <- calibrate_va_frpp(
    c_b           = c_b,
    funding_ratio = funding_ratio,
    weibull_k     = weibull_k
  ) |>
    apply_salvage_weight(alpha = salvage_mult)
  
  eids <- inst$entities$entity_id
  
  milp_obj <- comp_obj <- wf_obj <- sg_obj <- sgb_obj <- numeric(length(eids))
  milp_rep <- milp_cap <- milp_emg <- sgb_emg <- numeric(length(eids))
  no_arb   <- logical(length(eids))
  
  for (k in seq_along(eids)) {
    id <- eids[k]
    m  <- solve_model0(inst, entity_ids = id)
    co <- eval_compliance_baseline(inst, entity_id = id)
    wf <- solve_heuristic_entity(inst, id, "worst_first")
    sg <- solve_heuristic_entity(inst, id, "smart_greedy")
    sb <- solve_heuristic_entity(inst, id, "smart_greedy_bridge")
    
    stopifnot(
      m$obj_milp <= co$obj + 1e-4,
      m$obj_milp <= wf$obj + 1e-4,
      m$obj_milp <= sg$obj + 1e-4,
      m$obj_milp <= sb$obj + 1e-4
    )
    
    milp_obj[k] <- m$obj_milp
    comp_obj[k] <- co$obj
    wf_obj[k]   <- wf$obj
    sg_obj[k]   <- sg$obj
    sgb_obj[k]  <- sb$obj
    milp_rep[k] <- sum(m$x_mat)
    milp_cap[k] <- sum(m$capex_mat)
    milp_emg[k] <- sum(m$b_mat)
    sgb_emg[k]  <- sb$emerg_tot
    no_arb[k]   <- m$no_arb_ok
  }
  
  base_total_M <- (sum(inst$coeffs$K0) + sum(comp_obj)) / 1e6
  wf_save_M    <- sum(comp_obj - wf_obj)   / 1e6
  sg_save_M    <- sum(comp_obj - sg_obj)   / 1e6
  sgb_save_M   <- sum(comp_obj - sgb_obj)  / 1e6
  milp_save_M  <- sum(comp_obj - milp_obj) / 1e6
  
  n_npv_pos <- sum(apply(inst$coeffs$c_tilde, 1, min) < 0)
  sites_gt_01 <- sum((sg_obj - milp_obj) / 1e6 >= 0.10)
  
  tibble(
    c_b           = c_b,
    funding_ratio = funding_ratio,
    salvage_mult  = salvage_mult,
    weibull_k     = weibull_k,
    n_npv_pos     = n_npv_pos,
    milp_rep      = as.integer(sum(milp_rep)),
    milp_capex_M  = round(sum(milp_cap) / 1e6, 1),
    milp_emerg_M  = round(sum(milp_emg) / 1e6, 1),
    sgb_emerg_M   = round(sum(sgb_emg) / 1e6, 1),
    wf_save_M     = round(wf_save_M, 2),
    sg_save_M     = round(sg_save_M, 2),
    sgb_save_M    = round(sgb_save_M, 2),
    milp_save_M   = round(milp_save_M, 2),
    edge_vs_sg_M  = round(milp_save_M - sg_save_M, 2),
    edge_vs_sgb_M = round(milp_save_M - sgb_save_M, 2),
    cost_red_pct  = round(100 * milp_save_M / base_total_M, 2),
    sites_gap_01  = as.integer(sites_gt_01),
    all_no_arb_ok = all(no_arb),
    elapsed_s     = round(proc.time()[["elapsed"]] - t0, 2)
  )
}

# ------------------------------------------------------------------
# 1. Run One-Way Sensitivity Sweeps (15 Unique Scenarios)
# ------------------------------------------------------------------
cat("Running baseline + 14 one-way sensitivity scenarios...\n")
base_row <- eval_scenario()

run_sweep <- function(param_name, values, base_val) {
  rows <- lapply(values, function(v) {
    if (abs(v - base_val) < 1e-12) {
      r <- base_row
    } else {
      args <- list()
      args[[param_name]] <- v
      r <- do.call(eval_scenario, args)
    }
    r |> mutate(sweep = param_name, param_val = v, is_base = abs(v - base_val) < 1e-12)
  })
  bind_rows(rows)
}

sens_tbl <- bind_rows(
  run_sweep("c_b",           c(0.05, 0.15, 0.30, 0.50, 1.00), 0.15),
  run_sweep("funding_ratio", c(0.50, 0.65, 0.80, 1.00, 1.20), 0.80),
  run_sweep("salvage_mult",  c(1.00, 0.85, 0.70, 0.50, 0.00), 1.00),
  run_sweep("weibull_k",     c(2.50, 3.00, 3.50),             3.00)
)

# Print compact table per sweep
show_cols <- c(
  "param_val", "is_base", "n_npv_pos", "milp_rep", "milp_capex_M", "milp_emerg_M",
  "wf_save_M", "sg_save_M", "sgb_save_M", "milp_save_M",
  "edge_vs_sg_M", "edge_vs_sgb_M", "cost_red_pct", "sites_gap_01"
)

for (sw in unique(sens_tbl$sweep)) {
  cat(sprintf("\n=== Sensitivity Sweep: %s ===\n", sw))
  sens_tbl |>
    filter(sweep == sw) |>
    select(all_of(show_cols)) |>
    print(width = Inf)
}

stopifnot(all(sens_tbl$all_no_arb_ok))
cat("\nPASS: All scenarios verified feasible, MILP-dominant, and no-arbitrage clean.\n")

saveRDS(sens_tbl, file = "data/processed/model0_sensitivity.rds")

# ------------------------------------------------------------------
# 2. Publication-Ready 2x2 Sensitivity Figure (Signed Pseudo-Log Y)
# ------------------------------------------------------------------
dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)

sweep_labels <- c(
  "c_b"           = "Emergency Call Penalty (fraction of shortfall)",
  "funding_ratio" = "Annual Reserve Funding (share of depreciation)",
  "salvage_mult"  = "Terminal Salvage Credit Weight (1.0 = full)",
  "weibull_k"     = "Aging Wear-Out Exponent (higher = steeper wear)"
)

plot_df <- sens_tbl |>
  select(sweep, param_val, wf_save_M, sg_save_M, sgb_save_M, milp_save_M) |>
  pivot_longer(ends_with("_save_M"), names_to = "policy", values_to = "savings_M") |>
  mutate(
    sweep_lbl = factor(sweep_labels[sweep], levels = unname(sweep_labels)),
    policy = factor(
      policy,
      levels = c("milp_save_M", "sgb_save_M", "sg_save_M", "wf_save_M"),
      labels = c("Model 0 (MILP)", "Smart Greedy + Bridge", "Smart Greedy", "Worst-First")
    )
  )

base_vlines <- sens_tbl |>
  filter(is_base) |>
  distinct(sweep, param_val) |>
  mutate(sweep_lbl = factor(sweep_labels[sweep], levels = unname(sweep_labels)))

zero_hlines <- tibble(
  sweep_lbl = factor(
    sweep_labels[c("salvage_mult", "weibull_k")],
    levels = unname(sweep_labels)
  ),
  y0 = 0
)

# Clean tick positions tailored to each facet's range on the signed-log scale
signed_log_breaks <- function(lims) {
  if (diff(lims) > 300) {
    c(-750, -200, -50, 0, 25, 75)
  } else if (lims[1] < 0) {
    c(-25, 0, 25, 50, 100, 150)
  } else if (lims[1] > 20) {
    c(25, 40, 55, 75)
  } else {
    c(0, 10, 25, 50, 100)
  }
}

p_sens <- ggplot(plot_df, aes(x = param_val, y = savings_M, color = policy, shape = policy)) +
  geom_hline(
    data = zero_hlines, aes(yintercept = y0),
    color = "#627d98", linewidth = 0.45
  ) +
  geom_vline(
    data = base_vlines, aes(xintercept = param_val),
    linetype = "dashed", color = "#829ab1", linewidth = 0.6
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.6) +
  facet_wrap(~ sweep_lbl, scales = "free") +
  scale_color_manual(values = c(
    "Model 0 (MILP)"        = "#102a43",
    "Smart Greedy + Bridge" = "#e69f54",
    "Smart Greedy"          = "#62b0e8",
    "Worst-First"           = "#d9534f"
  )) +
  scale_shape_manual(values = c(
    "Model 0 (MILP)"        = 17,
    "Smart Greedy + Bridge" = 18,
    "Smart Greedy"          = 16,
    "Worst-First"           = 15
  )) +
  scale_y_continuous(
    transform = scales::pseudo_log_trans(sigma = 10, base = 10),
    breaks    = signed_log_breaks,
    labels    = function(x) {
      xr <- round(x)
      ifelse(is.na(xr), "", ifelse(xr < 0, sprintf("-$%.0fM", abs(xr)), sprintf("$%.0fM", xr)))
    }
  ) +
  labs(
    title    = "Model 0 One-Way Sensitivity Sweep Across 24 VA Northeast Campuses",
    subtitle = "Net 5-year lifecycle savings vs. Compliance-Only baseline (signed log y-axis); dashed line marks baseline calibration",
    x        = "Parameter Value",
    y        = "Net Lifecycle Savings ($ Millions, signed log scale)",
    caption  = "All 15 scenarios verified feasible, MILP-dominant, and no-arbitrage clean across all 24 ring-fenced entities."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title            = element_text(face = "bold", color = "#102a43", size = 13),
    plot.subtitle         = element_text(color = "#486581", size = 10, margin = margin(b = 10)),
    plot.caption          = element_text(color = "#627d98", size = 8.5, hjust = 0),
    strip.text            = element_text(face = "bold", color = "#102a43", size = 10.5),
    legend.position       = "top",
    legend.title          = element_blank(),
    panel.grid.minor      = element_blank()
  )

print(p_sens)
ggsave("docs/figures/fig_m0_07_sensitivity.png", p_sens, width = 9.8, height = 6.2, dpi = 300, bg = "white")
cat("Saved docs/figures/fig_m0_07_sensitivity.png\n")