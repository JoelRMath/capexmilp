library(Matrix)
library(highs)
library(dplyr)

#' Compute exact Model 0 lifecycle coefficients (timestamp-consistent)
#'
#' @param systems Data frame with columns: sys_id, entity_id, life_yr, a0, t_bar (NA if non-critical)
#' @param C_mat   Numeric matrix [n_sys x (T + 1)]: cols 1..T are C_{i,t}, col T+1 is C_{i,T+1}
#' @param c_op_fun Function(i, t_vec, a_vec) returning expected nominal OpEx for system i
#'                 during fiscal years t_vec at start-of-year ages a_vec
#' @param params  List with T_years, r_d, r_s, c_b
compute_lifecycle_coeffs <- function(systems, C_mat, c_op_fun, params) {
  n_sys <- nrow(systems)
  T_yr  <- as.integer(params$T_years)
  r_d   <- params$r_d
  
  stopifnot(
    nrow(C_mat) == n_sys,
    ncol(C_mat) == T_yr + 1L,
    all(systems$life_yr > T_yr),
    all(systems$a0 >= 0),
    params$r_s >= 0,
    params$r_s < r_d,
    params$c_b > 0
  )
  
  # Discount factors gamma_k = (1 + r_d)^(-k) for timestamps k = 0, 1, ..., T
  gamma_start <- (1 + r_d)^(-(0:(T_yr - 1L))) # gamma_{t-1} for start-of-year t
  gamma_end   <- (1 + r_d)^(-(1:T_yr))        # gamma_t     for end-of-year t
  gamma_T     <- gamma_end[T_yr]
  
  O_never <- numeric(n_sys)
  V_never <- numeric(n_sys)
  O_rep   <- matrix(0, nrow = n_sys, ncol = T_yr)
  V_rep   <- matrix(0, nrow = n_sys, ncol = T_yr)
  dO      <- matrix(0, nrow = n_sys, ncol = T_yr)
  dV      <- matrix(0, nrow = n_sys, ncol = T_yr)
  c_tilde <- matrix(0, nrow = n_sys, ncol = T_yr)
  
  t_all <- seq_len(T_yr)
  
  for (i in seq_len(n_sys)) {
    a0_i  <- systems$a0[i]
    L_i   <- systems$life_yr[i]
    CT1_i <- C_mat[i, T_yr + 1L]
    
    # Do-nothing trajectory
    ages_never <- a0_i + (t_all - 1)
    op_never   <- c_op_fun(i, t_all, ages_never)
    stopifnot(length(op_never) == T_yr, all(op_never >= 0))
    
    O_never[i] <- sum(gamma_end * op_never)
    V_never[i] <- CT1_i * max(0, 1 - (a0_i + T_yr) / L_i)
    
    # Replacement at start of year tau in 1..T
    for (tau in t_all) {
      ages_rep <- c(
        if (tau > 1L) a0_i + (0:(tau - 2L)) else numeric(0),
        0:(T_yr - tau)
      )
      op_rep <- c_op_fun(i, t_all, ages_rep)
      stopifnot(length(op_rep) == T_yr, all(op_rep >= 0))
      
      O_rep[i, tau]   <- sum(gamma_end * op_rep)
      V_rep[i, tau]   <- CT1_i * max(0, 1 - (T_yr - tau + 1) / L_i)
      dO[i, tau]      <- O_never[i] - O_rep[i, tau]
      dV[i, tau]      <- V_rep[i, tau] - V_never[i]
      c_tilde[i, tau] <- gamma_start[tau] * C_mat[i, tau] - dO[i, tau] - gamma_T * dV[i, tau]
    }
  }
  
  V_init <- C_mat[, 1L] * pmax(0, 1 - systems$a0 / systems$life_yr)
  K0 <- O_never + V_init - gamma_T * V_never
  
  list(
    O_never     = O_never,
    V_never     = V_never,
    O_rep       = O_rep,
    V_rep       = V_rep,
    dO          = dO,
    dV          = dV,
    c_tilde     = c_tilde,
    K0          = K0,
    gamma_start = gamma_start,
    gamma_end   = gamma_end
  )
}

#' Construct a canonical Model 0 problem instance
make_model0_instance <- function(entities, systems, C_mat, B_mat, c_op_fun, params) {
  T_yr <- as.integer(params$T_years)
  stopifnot(
    all(c("entity_id", "s0", "S_min") %in% names(entities)),
    all(c("sys_id", "entity_id", "life_yr", "a0", "t_bar") %in% names(systems)),
    all(systems$entity_id %in% entities$entity_id),
    !anyDuplicated(entities$entity_id),
    !anyDuplicated(systems$sys_id),
    nrow(B_mat) == nrow(entities),
    ncol(B_mat) == T_yr,
    all(entities$s0 >= entities$S_min),
    all(entities$S_min >= 0),
    all(B_mat >= 0)
  )
  
  # Validate mandatory deadlines where present
  crit_tb <- systems$t_bar[!is.na(systems$t_bar)]
  if (length(crit_tb) > 0L) {
    stopifnot(all(crit_tb >= 1L & crit_tb <= T_yr))
  }
  
  rownames(B_mat) <- entities$entity_id
  rownames(C_mat) <- systems$sys_id
  
  coeffs <- compute_lifecycle_coeffs(systems, C_mat, c_op_fun, params)
  
  list(
    entities = entities,
    systems  = systems,
    C_mat    = C_mat,
    B_mat    = B_mat,
    coeffs   = coeffs,
    params   = params
  )
}

#' Build general multi-entity sparse MILP for Model 0 (full portfolio or entity subset)
build_model0_milp <- function(instance, entity_ids = NULL) {
  if (is.null(entity_ids)) {
    entity_ids <- instance$entities$entity_id
  }
  
  e_keep <- match(entity_ids, instance$entities$entity_id)
  stopifnot(!anyNA(e_keep))
  
  ent_sub <- instance$entities[e_keep, , drop = FALSE]
  B_sub   <- instance$B_mat[e_keep, , drop = FALSE]
  
  i_keep  <- which(instance$systems$entity_id %in% ent_sub$entity_id)
  sys_sub <- instance$systems[i_keep, , drop = FALSE]
  C_sub   <- instance$C_mat[i_keep, , drop = FALSE]
  ct_sub  <- instance$coeffs$c_tilde[i_keep, , drop = FALSE]
  K0_sub  <- instance$coeffs$K0[i_keep]
  
  E    <- nrow(ent_sub)
  N    <- nrow(sys_sub)
  T_yr <- as.integer(instance$params$T_years)
  r_s  <- instance$params$r_s
  c_b  <- instance$params$c_b
  g_st <- instance$coeffs$gamma_start
  
  # Map each system to local entity index 1..E
  sys_e_idx <- match(sys_sub$entity_id, ent_sub$entity_id)
  
  # Variable layout:
  #   x[i, t] : (i - 1) * T + t
  #   s[e, t] : N * T + (e - 1) * T + t
  #   b[e, t] : N * T + E * T + (e - 1) * T + t
  n_x    <- N * T_yr
  n_s    <- E * T_yr
  n_b    <- E * T_yr
  n_vars <- n_x + n_s + n_b
  
  L_obj <- c(
    as.vector(t(ct_sub)),
    rep(0, n_s),
    rep(g_st * c_b, times = E)
  )
  
  lb <- c(
    rep(0, n_x),
    rep((1 + r_s) * ent_sub$S_min, each = T_yr),
    rep(0, n_b)
  )
  ub    <- c(rep(1, n_x), rep(Inf, n_s), rep(Inf, n_b))
  types <- c(rep("I", n_x), rep("C", n_s + n_b))
  
  # Mandatory deadline ub fixings: x[i, t] = 0 for t > t_bar[i]
  is_crit <- !is.na(sys_sub$t_bar)
  for (i in which(is_crit)) {
    tb <- as.integer(sys_sub$t_bar[i])
    if (tb < T_yr) {
      ub[(i - 1L) * T_yr + ((tb + 1L):T_yr)] <- 0
    }
  }
  
  # Row block 1 (rows 1..N): at-most-once / mandatory replacement
  r_rep   <- rep(seq_len(N), each = T_yr)
  c_rep   <- seq_len(n_x)
  v_rep   <- rep(1, n_x)
  lhs_rep <- ifelse(is_crit, 1, -Inf)
  rhs_rep <- rep(1, N)
  
  # Row block 2 (rows N+1 .. N+E*T): ring-fenced reserve balance per (e, t)
  #   (1/(1+r_s)) s[e,t] - s[e,t-1]*I(t>1) + sum_{i in I_e} C[i,t]*x[i,t] - b[e,t]
  #     = B[e,t] + s0[e]*I(t=1)
  r_res <- integer(); c_res <- integer(); v_res <- numeric()
  rhs_res <- numeric(E * T_yr)
  inv_rs  <- 1 / (1 + r_s)
  
  for (e in seq_len(E)) {
    i_in_e <- which(sys_e_idx == e)
    for (t in seq_len(T_yr)) {
      et_pos <- (e - 1L) * T_yr + t
      row_id <- N + et_pos
      s_col  <- n_x + et_pos
      b_col  <- n_x + n_s + et_pos
      
      # s[e, t] and b[e, t]
      r_res <- c(r_res, row_id, row_id)
      c_res <- c(c_res, s_col, b_col)
      v_res <- c(v_res, inv_rs, -1)
      
      # s[e, t-1] if t > 1
      if (t > 1L) {
        r_res <- c(r_res, row_id)
        c_res <- c(c_res, s_col - 1L)
        v_res <- c(v_res, -1)
      }
      
      # sum_{i in I_e} C[i, t] * x[i, t]
      if (length(i_in_e) > 0L) {
        x_cols <- (i_in_e - 1L) * T_yr + t
        r_res  <- c(r_res, rep(row_id, length(i_in_e)))
        c_res  <- c(c_res, x_cols)
        v_res  <- c(v_res, C_sub[i_in_e, t])
      }
      
      rhs_res[et_pos] <- B_sub[e, t] + if (t == 1L) ent_sub$s0[e] else 0
    }
  }
  
  A <- sparseMatrix(
    i    = c(r_rep, r_res),
    j    = c(c_rep, c_res),
    x    = c(v_rep, v_res),
    dims = c(N + E * T_yr, n_vars)
  )
  
  list(
    L        = L_obj,
    lower    = lb,
    upper    = ub,
    A        = A,
    lhs      = c(lhs_rep, rhs_res),
    rhs      = c(rhs_rep, rhs_res),
    types    = types,
    meta     = list(
      entities = ent_sub,
      systems  = sys_sub,
      C_sub    = C_sub,
      B_sub    = B_sub,
      ct_sub   = ct_sub,
      K0_sub   = K0_sub,
      E = E, N = N, T_yr = T_yr,
      n_x = n_x, n_s = n_s, n_b = n_b,
      r_s = r_s, c_b = c_b, g_st = g_st
    )
  )
}

#' Solve Model 0 (MILP + optional LP relaxation) and run accounting audits
solve_model0 <- function(instance, entity_ids = NULL, solve_lp = TRUE) {
  mod <- build_model0_milp(instance, entity_ids)
  m   <- mod$meta
  
  t0 <- proc.time()[["elapsed"]]
  ctrl <- highs_control(mip_rel_gap = 1e-6)
  sol <- highs_solve(
    L = mod$L, lower = mod$lower, upper = mod$upper,
    A = mod$A, lhs = mod$lhs, rhs = mod$rhs, types = mod$types,
    control = ctrl
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  
  sol_lp <- if (solve_lp) {
    highs_solve(
      L = mod$L, lower = mod$lower, upper = mod$upper,
      A = mod$A, lhs = mod$lhs, rhs = mod$rhs,
      types = rep("C", length(mod$types))
    )
  } else NULL
  
  primal <- sol$primal_solution
  x_mat  <- matrix(round(primal[seq_len(m$n_x)]), nrow = m$N, ncol = m$T_yr, byrow = TRUE)
  s_mat  <- matrix(primal[m$n_x + seq_len(m$n_s)], nrow = m$E, ncol = m$T_yr, byrow = TRUE)
  b_mat  <- matrix(primal[m$n_x + m$n_s + seq_len(m$n_b)], nrow = m$E, ncol = m$T_yr, byrow = TRUE)
  
  rownames(x_mat) <- m$systems$sys_id
  rownames(s_mat) <- m$entities$entity_id
  rownames(b_mat) <- m$entities$entity_id
  
  # Audit 1: Exact post-spending reserve balance residual
  sys_e_idx <- match(m$systems$entity_id, m$entities$entity_id)
  capex_mat <- matrix(0, nrow = m$E, ncol = m$T_yr, dimnames = list(m$entities$entity_id, NULL))
  for (e in seq_len(m$E)) {
    idx <- which(sys_e_idx == e)
    if (length(idx) > 0L) {
      capex_mat[e, ] <- colSums(m$C_sub[idx, seq_len(m$T_yr), drop = FALSE] * x_mat[idx, , drop = FALSE])
    }
  }
  
  s_check <- matrix(0, nrow = m$E, ncol = m$T_yr)
  for (e in seq_len(m$E)) {
    for (t in seq_len(m$T_yr)) {
      s_prev <- if (t == 1L) m$entities$s0[e] else s_mat[e, t - 1L]
      s_check[e, t] <- (1 + m$r_s) * (s_prev + m$B_sub[e, t] - capex_mat[e, t] + b_mat[e, t])
    }
  }
  max_bal_err <- max(abs(s_mat - s_check))
  
  # Audit 2: No-arbitrage check (if b_{e,t} > 1e-6, reserve floor must bind)
  s_floor_mat <- matrix(rep((1 + m$r_s) * m$entities$S_min, each = m$T_yr),
                        nrow = m$E, ncol = m$T_yr, byrow = TRUE)
  b_pos <- b_mat > 1e-6
  no_arb_ok <- if (any(b_pos)) all(abs(s_mat[b_pos] - s_floor_mat[b_pos]) < 1e-5) else TRUE
  
  K0_tot <- sum(m$K0_sub)
  
  list(
    status      = sol$status_message,
    obj_milp    = sol$objective_value,
    obj_lp      = if (solve_lp) sol_lp$objective_value else NA_real_,
    total_milp  = K0_tot + sol$objective_value,
    total_lp    = if (solve_lp) K0_tot + sol_lp$objective_value else NA_real_,
    lp_gap_pct  = if (solve_lp) 100 * (sol$objective_value - sol_lp$objective_value) / (K0_tot + sol$objective_value) else NA_real_,
    solve_ms    = 1000 * elapsed,
    x_mat       = x_mat,
    s_mat       = s_mat,
    b_mat       = b_mat,
    capex_mat   = capex_mat,
    max_bal_err = max_bal_err,
    no_arb_ok   = no_arb_ok,
    meta        = m
  )
}

#' Evaluate the feasible Compliance-Only (Reactive) baseline for one entity
#' Mandatory systems replaced at their deadline t_bar; zero discretionary CapEx.
eval_compliance_baseline <- function(instance, entity_id) {
  e_idx <- match(entity_id, instance$entities$entity_id)
  stopifnot(!is.na(e_idx))
  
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
  
  x_mat <- matrix(0, nrow = N, ncol = T_yr)
  crit  <- which(!is.na(sys_e$t_bar))
  if (length(crit) > 0L) {
    x_mat[cbind(crit, as.integer(sys_e$t_bar[crit]))] <- 1
  }
  
  s_vec    <- numeric(T_yr)
  b_vec    <- numeric(T_yr)
  capex_yr <- numeric(T_yr)
  s_prev   <- ent$s0
  
  for (t in seq_len(T_yr)) {
    spend_t     <- sum(C_e[, t] * x_mat[, t])
    capex_yr[t] <- spend_t
    post_raw    <- s_prev + B_vec[t] - spend_t
    b_vec[t]    <- max(0, ent$S_min - post_raw)
    s_vec[t]    <- (1 + r_s) * (post_raw + b_vec[t])
    s_prev      <- s_vec[t]
  }
  
  obj <- sum(ct_e * x_mat) + sum(g_st * c_b * b_vec)
  
  list(
    entity_id = entity_id,
    obj       = obj,
    n_replaced = sum(x_mat),
    capex_tot  = sum(capex_yr),
    emerg_tot  = sum(b_vec),
    x_mat      = x_mat,
    s_vec      = s_vec,
    b_vec      = b_vec,
    capex_yr   = capex_yr
  )
}