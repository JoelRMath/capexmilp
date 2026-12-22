library(dplyr)
library(tibble)

res_m1   <- readRDS("data/processed/model1_va_results.rds")
cert_m2  <- readRDS("data/processed/model2_eps05_certified.rds")
inst     <- cert_m2$inst2_05
m1b      <- res_m1$m1b_fair
m2b      <- cert_m2$m2b_05_opt

eids     <- as.character(inst$entities$entity_id)
labels   <- res_m1$campus_m1$label[match(eids, res_m1$campus_m1$entity_id)]
E_n      <- length(eids)
N        <- nrow(inst$systems)
T_yr     <- as.integer(inst$params$T_years)
R        <- 1.0 + inst$params$r_s
S_min    <- as.numeric(inst$entities$S_min[match(eids, as.character(inst$entities$entity_id))])
C_mat    <- inst$C_mat[, seq_len(T_yr), drop = FALSE]

e_of_i   <- match(as.character(inst$systems$entity_id), eids)
trades   <- inst$m1_params$trades
M_n      <- length(trades)
tr_i     <- as.character(inst$systems[[inst$m1_params$trade_col]])
m_of_i   <- match(tr_i, trades)
d_of_i   <- as.numeric(inst$m1_params$d_vec[tr_i])

# Build per-year E x N net-spend exposure matrices for a solution
build_exposure_mats <- function(sol) {
  net_spend <- C_mat * (sol$x_mat - sweep(sol$w_mat, 1, d_of_i, "*"))
  lapply(seq_len(T_yr), function(t) {
    W <- matrix(0.0, nrow = E_n, ncol = N)
    nz <- which(net_spend[, t] > 1e-12)
    if (length(nz) > 0L) W[cbind(e_of_i[nz], nz)] <- net_spend[nz, t]
    W
  })
}

# Vectorized 5-year myopic-recourse cash-flow simulator
eval_plan_mc <- function(sol, W_list, eta_mat, tol_dollar = 1.0) {
  n_sim      <- ncol(eta_mat)
  s_nom      <- sol$s_mat[eids, seq_len(T_yr), drop = FALSE]
  slack0     <- (s_nom - R * S_min) / R
  D_prev     <- matrix(0.0, nrow = E_n, ncol = n_sim)
  tot_db_e   <- matrix(0.0, nrow = E_n, ncol = n_sim)
  breached_e <- matrix(FALSE, nrow = E_n, ncol = n_sim)
  breach_et  <- matrix(0.0, nrow = E_n, ncol = T_yr)
  
  for (t in seq_len(T_yr)) {
    delta_t <- W_list[[t]] %*% eta_mat
    req_t   <- D_prev + delta_t - slack0[, t]
    db_t    <- req_t
    db_t[db_t < tol_dollar] <- 0.0
    
    hit_t         <- db_t > 0.0
    breach_et[, t] <- rowMeans(hit_t)
    breached_e    <- breached_e | hit_t
    tot_db_e      <- tot_db_e + db_t
    D_prev        <- R * (D_prev + delta_t - db_t)
  }
  
  port_db     <- colSums(tot_db_e)
  p95_db      <- as.numeric(quantile(port_db, 0.95))
  cvar95_db   <- mean(port_db[port_db >= p95_db])
  camp_prob   <- rowMeans(breached_e)
  camp_mean_M <- rowMeans(tot_db_e) / 1e6
  camp_p95_M  <- apply(tot_db_e, 1L, quantile, probs = 0.95) / 1e6
  
  list(
    port_breach_pct = 100 * mean(colSums(breached_e) > 0L),
    max_camp_pct    = 100 * max(camp_prob),
    max_et_pct      = 100 * max(breach_et),
    avg_camp_hit    = mean(colSums(breached_e)),
    mean_db_M       = mean(port_db) / 1e6,
    p95_db_M        = p95_db / 1e6,
    cvar95_db_M     = cvar95_db / 1e6,
    max_db_M        = max(port_db) / 1e6,
    campus_tbl      = tibble(
      entity_id    = eids,
      label        = labels,
      breach_pct   = round(100 * camp_prob, 2),
      mean_short_M = round(camp_mean_M, 2),
      p95_short_M  = round(camp_p95_M, 2)
    )
  )
}

W_m1b <- build_exposure_mats(m1b)
W_m2b <- build_exposure_mats(m2b)

set.seed(2026)
N_sim <- 10000L

# Generate 5 paired N x N_sim fractional CapEx shock matrices
gen_regimes <- function(n_sim) {
  # 1. Exact BS Rademacher +/- 20%
  eta_rad <- matrix(ifelse(runif(N * n_sim) < 0.5, -0.20, 0.20), nrow = N, ncol = n_sim)
  
  # 2. Independent Uniform [-20%, +20%]
  eta_uni <- matrix(runif(N * n_sim, -0.20, 0.20), nrow = N, ncol = n_sim)
  
  # 3. Correlated within trade (rho = 0.50), Uniform [-20%, +20%] marginals
  rho_tr  <- 0.50
  U_tr    <- matrix(rnorm(M_n * n_sim), nrow = M_n, ncol = n_sim)
  Z_tr    <- sqrt(rho_tr) * U_tr[m_of_i, , drop = FALSE] +
    sqrt(1 - rho_tr) * matrix(rnorm(N * n_sim), nrow = N, ncol = n_sim)
  eta_tr  <- 0.20 * (2.0 * pnorm(Z_tr) - 1.0)
  
  # 4. Independent right-skewed Beta(2, 4) on [-5%, +35%] (mean +8.3%, P95 +21.3%)
  eta_skw <- matrix(-0.05 + 0.40 * rbeta(N * n_sim, shape1 = 2, shape2 = 4), nrow = N, ncol = n_sim)
  
  # 5. Systemic macro crisis (rho = 0.60 portfolio-wide), same right-skewed Beta(2, 4) on [-5%, +35%]
  rho_sys <- 0.60
  U_sys   <- rnorm(n_sim)
  Z_sys   <- matrix(rep(sqrt(rho_sys) * U_sys, each = N), nrow = N, ncol = n_sim) +
    sqrt(1 - rho_sys) * matrix(rnorm(N * n_sim), nrow = N, ncol = n_sim)
  eta_sys <- -0.05 + 0.40 * qbeta(pnorm(Z_sys), shape1 = 2, shape2 = 4)
  
  list(
    "1. BS-Extreme (Rademacher +/-20%)"     = eta_rad,
    "2. BS-Symmetric (Uniform +/-20%)"      = eta_uni,
    "3. Correlated Trade (rho=0.5, +/-20%)" = eta_tr,
    "4. Right-Skewed Indep ([-5%, +35%])"   = eta_skw,
    "5. Systemic Crisis (rho=0.6, Skewed)"  = eta_sys
  )
}

t0      <- proc.time()[["elapsed"]]
regimes <- gen_regimes(N_sim)

summary_rows <- list()
campus_by_regime <- list()

for (r_name in names(regimes)) {
  eta <- regimes[[r_name]]
  r1  <- eval_plan_mc(m1b, W_m1b, eta)
  r2  <- eval_plan_mc(m2b, W_m2b, eta)
  
  summary_rows[[length(summary_rows) + 1L]] <- tibble(
    regime          = r_name,
    model           = c("Model 1b (Nominal)", "Model 2b (Robust)"),
    port_breach_pct = round(c(r1$port_breach_pct, r2$port_breach_pct), 2),
    max_camp_pct    = round(c(r1$max_camp_pct,    r2$max_camp_pct),    2),
    max_et_pct      = round(c(r1$max_et_pct,      r2$max_et_pct),      2),
    avg_camp_hit    = round(c(r1$avg_camp_hit,    r2$avg_camp_hit),    2),
    mean_short_M    = round(c(r1$mean_db_M,       r2$mean_db_M),       2),
    p95_short_M     = round(c(r1$p95_db_M,        r2$p95_db_M),        2),
    cvar95_short_M  = round(c(r1$cvar95_db_M,     r2$cvar95_db_M),     2),
    max_short_M     = round(c(r1$max_db_M,        r2$max_db_M),        2)
  )
  
  campus_by_regime[[r_name]] <- left_join(
    r1$campus_tbl |> rename(m1b_breach = breach_pct, m1b_mean_M = mean_short_M, m1b_p95_M = p95_short_M),
    r2$campus_tbl |> rename(m2b_breach = breach_pct, m2b_mean_M = mean_short_M, m2b_p95_M = p95_short_M),
    by = c("entity_id", "label")
  ) |> arrange(desc(m1b_p95_M))
}

stress_summary <- bind_rows(summary_rows)
cat(sprintf("Completed %d scenarios x %d regimes in %.2fs\n\n",
            N_sim, length(regimes), proc.time()[["elapsed"]] - t0))

cat("=== Stress Test Summary: Model 1b (Nominal) vs Model 2b (Certified Robust) ===\n")
print(stress_summary, n = 10, width = 140)

cat("\n=== Top 10 Most Fragile Campuses under Regime 5 (Systemic Crisis: rho=0.6, [-5%, +35%]) ===\n")
print(head(campus_by_regime[["5. Systemic Crisis (rho=0.6, Skewed)"]], 10), n = 10, width = 140)

saveRDS(
  list(
    n_sim            = N_sim,
    seed             = 2026L,
    stress_summary   = stress_summary,
    campus_by_regime = campus_by_regime
  ),
  "data/processed/model2_stress_test.rds"
)
cat("\nSaved data/processed/model2_stress_test.rds\n")