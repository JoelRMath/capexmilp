library(Matrix)
library(highs)
library(dplyr)

#' Detect the trade column name on instance$systems
get_trade_col <- function(sys_df) {
  cand <- intersect(c("trade", "system_type", "system_trade", "category"), names(sys_df))
  if (length(cand) == 0L) {
    stop("Could not locate a trade column in instance$systems (expected 'trade').")
  }
  cand[1L]
}

#' Attach Model 1a/1b procurement parameters to an existing Model 0 instance
#'
#' @param instance Model 0 instance list (entities, systems, B_mat, C_mat, params, coeffs)
#' @param F_base   Named numeric vector of Year-1 mobilization fees by trade (or 3D array [E, M, T])
#' @param d_trade  Named numeric vector of bulk discount fractions in [0, 1) by trade
#' @param Q_base   Named numeric vector of Year-1 regional volume thresholds by trade (or matrix [M, T])
#' @param K_min    Integer scalar or named integer vector of minimum participating campuses per trade
#' @param esc_rate Annual escalation rate for F_base and Q_base (defaults to instance$params$esc or 0.03)
attach_model1_params <- function(instance,
                                 F_base   = c(HVAC = 250e3, Roof = 200e3, Envelope = 175e3, Elevator = 150e3),
                                 d_trade  = c(HVAC = 0.06,  Roof = 0.06,  Envelope = 0.06,  Elevator = 0.06),
                                 Q_base   = c(HVAC = 60e6,  Roof = 35e6,  Envelope = 30e6,  Elevator = 25e6),
                                 K_min    = 3L,
                                 esc_rate = NULL) {
  tr_col <- get_trade_col(instance$systems)
  trades <- unique(as.character(instance$systems[[tr_col]]))
  eids   <- as.character(instance$entities$entity_id)
  E_n    <- length(eids)
  M_n    <- length(trades)
  T_yr   <- as.integer(instance$params$T_years)
  
  if (is.null(esc_rate)) {
    esc_rate <- if (!is.null(instance$params$esc_rate)) {
      instance$params$esc_rate
    } else if (!is.null(instance$params$esc)) {
      instance$params$esc
    } else {
      0.03
    }
  }
  esc_mult <- (1 + esc_rate)^(seq_len(T_yr) - 1L)
  
  # Mobilization fees array: [entity, trade, year]
  if (is.array(F_base) && length(dim(F_base)) == 3L) {
    F_arr <- F_base[eids, trades, seq_len(T_yr), drop = FALSE]
  } else {
    if (length(F_base) == 1L && is.null(names(F_base))) {
      F_base <- setNames(rep(as.numeric(F_base), M_n), trades)
    }
    stopifnot(all(trades %in% names(F_base)))
    F_arr <- array(0, dim = c(E_n, M_n, T_yr), dimnames = list(eids, trades, paste0("t", seq_len(T_yr))))
    for (m_i in seq_len(M_n)) {
      for (t_i in seq_len(T_yr)) {
        F_arr[, m_i, t_i] <- as.numeric(F_base[trades[m_i]]) * esc_mult[t_i]
      }
    }
  }
  
  # Bulk discount vector by trade
  if (length(d_trade) == 1L && is.null(names(d_trade))) {
    d_vec <- setNames(rep(as.numeric(d_trade), M_n), trades)
  } else {
    stopifnot(all(trades %in% names(d_trade)))
    d_vec <- as.numeric(d_trade[trades])
    names(d_vec) <- trades
  }
  stopifnot(all(d_vec >= 0 & d_vec < 1))
  
  # Volume threshold matrix: [trade, year]
  if (is.matrix(Q_base)) {
    Q_mat <- Q_base[trades, seq_len(T_yr), drop = FALSE]
  } else {
    if (length(Q_base) == 1L && is.null(names(Q_base))) {
      Q_base <- setNames(rep(as.numeric(Q_base), M_n), trades)
    }
    stopifnot(all(trades %in% names(Q_base)))
    Q_mat <- outer(as.numeric(Q_base[trades]), esc_mult, "*")
    rownames(Q_mat) <- trades
    colnames(Q_mat) <- paste0("t", seq_len(T_yr))
  }
  
  # Minimum participating campuses by trade
  if (length(K_min) == 1L && is.null(names(K_min))) {
    K_vec <- setNames(rep(as.integer(K_min), M_n), trades)
  } else {
    stopifnot(all(trades %in% names(K_min)))
    K_vec <- as.integer(K_min[trades])
    names(K_vec) <- trades
  }
  
  inst2 <- instance
  inst2$m1_params <- list(
    trade_col = tr_col,
    trades    = trades,
    F_arr     = F_arr,
    d_vec     = d_vec,
    Q_mat     = Q_mat,
    K_min     = K_vec,
    esc_rate  = esc_rate
  )
  inst2
}

#' Evaluate Compliance-Only baseline under Model 1a (includes mandatory mobilization fees)
eval_compliance_baseline_m1a <- function(instance, entity_id) {
  stopifnot(!is.null(instance$m1_params))
  mp     <- instance$m1_params
  e_idx  <- match(entity_id, instance$entities$entity_id)
  stopifnot(!is.na(e_idx))
  
  ent    <- instance$entities[e_idx, , drop = FALSE]
  B_vec  <- as.numeric(instance$B_mat[e_idx, ])
  i_keep <- which(instance$systems$entity_id == entity_id)
  sys_e  <- instance$systems[i_keep, , drop = FALSE]
  C_e    <- instance$C_mat[i_keep, , drop = FALSE]
  ct_e   <- instance$coeffs$c_tilde[i_keep, , drop = FALSE]
  
  N      <- nrow(sys_e)
  T_yr   <- as.integer(instance$params$T_years)
  r_s    <- instance$params$r_s
  c_b    <- instance$params$c_b
  g_st   <- instance$coeffs$gamma_start
  tr_e   <- as.character(sys_e[[mp$trade_col]])
  tr_u   <- unique(tr_e)
  
  x_mat <- matrix(0, nrow = N, ncol = T_yr)
  crit  <- which(!is.na(sys_e$t_bar))
  if (length(crit) > 0L) {
    x_mat[cbind(crit, as.integer(sys_e$t_bar[crit]))] <- 1
  }
  
  y_mat <- matrix(0, nrow = length(tr_u), ncol = T_yr, dimnames = list(tr_u, paste0("t", seq_len(T_yr))))
  F_sub <- matrix(0, nrow = length(tr_u), ncol = T_yr)
  for (p in seq_along(tr_u)) {
    idx_m <- which(tr_e == tr_u[p])
    y_mat[p, ] <- as.numeric(colSums(x_mat[idx_m, , drop = FALSE]) > 0)
    F_sub[p, ] <- as.numeric(mp$F_arr[as.character(entity_id), tr_u[p], seq_len(T_yr)])
  }
  
  s_vec    <- numeric(T_yr)
  b_vec    <- numeric(T_yr)
  capex_yr <- numeric(T_yr)
  mob_yr   <- numeric(T_yr)
  s_prev   <- ent$s0
  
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
    entity_id  = entity_id,
    obj        = obj,
    n_replaced = as.integer(sum(x_mat)),
    n_mob      = as.integer(sum(y_mat)),
    capex_tot  = sum(capex_yr),
    mob_tot    = sum(mob_yr),
    emerg_tot  = sum(b_vec),
    x_mat      = x_mat,
    y_mat      = y_mat,
    s_vec      = s_vec,
    b_vec      = b_vec
  )
}

#' Solve Model 1a (Siloed Campus Mobilization) for one or more entities
solve_model1a <- function(instance,
                          entity_ids     = NULL,
                          lp_only        = FALSE,
                          mip_rel_gap    = 1e-9,
                          mip_abs_gap    = 1e-6,
                          time_limit     = 60,
                          log_to_console = FALSE){
  stopifnot(!is.null(instance$m1_params))
  mp <- instance$m1_params
  
  if (is.null(entity_ids)) {
    entity_ids <- as.character(instance$entities$entity_id)
  } else {
    entity_ids <- as.character(entity_ids)
  }
  
  e_idx  <- match(entity_ids, as.character(instance$entities$entity_id))
  stopifnot(all(!is.na(e_idx)))
  ent    <- instance$entities[e_idx, , drop = FALSE]
  B_sub  <- instance$B_mat[e_idx, , drop = FALSE]
  
  i_keep <- which(as.character(instance$systems$entity_id) %in% entity_ids)
  sys_e  <- instance$systems[i_keep, , drop = FALSE]
  C_e    <- instance$C_mat[i_keep, , drop = FALSE]
  ct_e   <- instance$coeffs$c_tilde[i_keep, , drop = FALSE]
  
  E_n    <- nrow(ent)
  N      <- nrow(sys_e)
  T_yr   <- as.integer(instance$params$T_years)
  r_s    <- instance$params$r_s
  c_b    <- instance$params$c_b
  g_st   <- instance$coeffs$gamma_start
  
  e_of_i <- match(as.character(sys_e$entity_id), entity_ids)
  tr_i   <- as.character(sys_e[[mp$trade_col]])
  
  # Active (entity, trade) pairs
  em_df  <- distinct(tibble(entity_id = as.character(sys_e$entity_id), trade = tr_i)) |>
    mutate(e_local = match(entity_id, entity_ids)) |>
    arrange(e_local, trade)
  P      <- nrow(em_df)
  p_of_i <- match(paste(as.character(sys_e$entity_id), tr_i, sep = "||"),
                  paste(em_df$entity_id, em_df$trade, sep = "||"))
  
  F_pt <- matrix(0, nrow = P, ncol = T_yr)
  for (p in seq_len(P)) {
    F_pt[p, ] <- as.numeric(mp$F_arr[em_df$entity_id[p], em_df$trade[p], seq_len(T_yr)])
  }
  
  # Variable layout: [x (N*T), y (P*T), s (E*T), b (E*T)]
  n_x   <- N * T_yr
  n_y   <- P * T_yr
  n_s   <- E_n * T_yr
  n_b   <- E_n * T_yr
  off_y <- n_x
  off_s <- off_y + n_y
  off_b <- off_s + n_s
  n_var <- off_b + n_b
  
  i_of_xt <- rep(seq_len(N), times = T_yr)
  t_of_xt <- rep(seq_len(T_yr), each = N)
  p_of_pt <- rep(seq_len(P), times = T_yr)
  t_of_pt <- rep(seq_len(T_yr), each = P)
  e_of_et <- rep(seq_len(E_n), times = T_yr)
  t_of_et <- rep(seq_len(T_yr), each = E_n)
  
  # Objective vector
  obj <- numeric(n_var)
  obj[seq_len(n_x)]         <- as.numeric(ct_e[, seq_len(T_yr), drop = FALSE])
  obj[off_y + seq_len(n_y)] <- g_st[t_of_pt] * as.numeric(F_pt)
  obj[off_b + seq_len(n_b)] <- g_st[t_of_et] * c_b
  
  # Bounds and types
  lb <- numeric(n_var)
  ub <- rep(Inf, n_var)
  ub[seq_len(n_x + n_y)]    <- 1
  lb[off_s + seq_len(n_s)]  <- (1 + r_s) * ent$S_min[e_of_et]
  
  vtypes <- if (lp_only) {
    rep("C", n_var)
  } else {
    c(rep("I", n_x + n_y), rep("C", n_s + n_b))
  }
  
  # Sparse constraint assembly
  row_off <- 0L
  ti <- list(); tj <- list(); tx <- list()
  lhs_list <- list(); rhs_list <- list()
  
  add_block <- function(ri, cj, vx, lhs, rhs, n_rows) {
    ti[[length(ti) + 1L]]       <<- row_off + ri
    tj[[length(tj) + 1L]]       <<- cj
    tx[[length(tx) + 1L]]       <<- vx
    lhs_list[[length(lhs_list) + 1L]] <<- lhs
    rhs_list[[length(rhs_list) + 1L]] <<- rhs
    row_off <<- row_off + as.integer(n_rows)
  }
  
  # 1. At-most-once: sum_t x_{i,t} <= 1
  add_block(i_of_xt, seq_len(n_x), rep(1, n_x), rep(-Inf, N), rep(1, N), N)
  
  # 2. Critical deadlines: sum_{t <= t_bar_i} x_{i,t} == 1
  crit_idx <- which(!is.na(sys_e$t_bar))
  if (length(crit_idx) > 0L) {
    ri_c <- unlist(lapply(seq_along(crit_idx), \(k) rep(k, as.integer(sys_e$t_bar[crit_idx[k]]))))
    cj_c <- unlist(lapply(crit_idx, \(ii) (seq_len(as.integer(sys_e$t_bar[ii])) - 1L) * N + ii))
    add_block(ri_c, cj_c, rep(1, length(ri_c)),
              rep(1, length(crit_idx)), rep(1, length(crit_idx)), length(crit_idx))
  }
  
  # 3. Disaggregated mobilization linking: x_{i,t} - y_{p(i),t} <= 0
  add_block(
    c(seq_len(n_x), seq_len(n_x)),
    c(seq_len(n_x), off_y + (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(rep(1, n_x), rep(-1, n_x)),
    rep(-Inf, n_x), rep(0, n_x), n_x
  )
  # 3b. No phantom mobilization: y_{p,t} - sum_{i: p(i)=p} x_{i,t} <= 0
  add_block(
    c(seq_len(n_y), (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(off_y + seq_len(n_y), seq_len(n_x)),
    c(rep(1, n_y), rep(-1, n_x)),
    rep(-Inf, n_y), rep(0, n_y), n_y
  )
  
  # 4. Ring-fenced reserve balance
  r_s_now <- seq_len(n_s)
  c_s_now <- off_s + seq_len(n_s)
  v_s_now <- rep(1, n_s)
  
  if (T_yr >= 2L) {
    t_g2    <- rep(2:T_yr, each = E_n)
    e_g2    <- rep(seq_len(E_n), times = T_yr - 1L)
    r_s_prv <- (t_g2 - 1L) * E_n + e_g2
    c_s_prv <- off_s + (t_g2 - 2L) * E_n + e_g2
    v_s_prv <- rep(-(1 + r_s), length(r_s_prv))
  } else {
    r_s_prv <- integer(0); c_s_prv <- integer(0); v_s_prv <- numeric(0)
  }
  
  r_x_res <- (t_of_xt - 1L) * E_n + e_of_i[i_of_xt]
  v_x_res <- (1 + r_s) * as.numeric(C_e[, seq_len(T_yr), drop = FALSE])
  
  r_y_res <- (t_of_pt - 1L) * E_n + em_df$e_local[p_of_pt]
  v_y_res <- (1 + r_s) * as.numeric(F_pt)
  
  r_b_res <- seq_len(n_b)
  c_b_res <- off_b + seq_len(n_b)
  v_b_res <- rep(-(1 + r_s), n_b)
  
  rhs_res <- (1 + r_s) * as.numeric(B_sub[, seq_len(T_yr), drop = FALSE])
  rhs_res[seq_len(E_n)] <- rhs_res[seq_len(E_n)] + (1 + r_s) * ent$s0
  
  add_block(
    c(r_s_now, r_s_prv, r_x_res, r_y_res, r_b_res),
    c(c_s_now, c_s_prv, seq_len(n_x), off_y + seq_len(n_y), c_b_res),
    c(v_s_now, v_s_prv, v_x_res, v_y_res, v_b_res),
    rhs_res, rhs_res, n_s
  )
  
  A <- sparseMatrix(i = unlist(ti), j = unlist(tj), x = unlist(tx), dims = c(row_off, n_var))
  lhs <- unlist(lhs_list)
  rhs <- unlist(rhs_list)
  
  t0  <- proc.time()[["elapsed"]]
  res <- highs_solve(
    L       = obj,
    lower   = lb,
    upper   = ub,
    A       = A,
    lhs     = lhs,
    rhs     = rhs,
    types   = vtypes,
    control = highs_control(
      mip_rel_gap    = mip_rel_gap,
      mip_abs_gap    = mip_abs_gap,
      time_limit     = time_limit,
      log_to_console = log_to_console
    )
  )
  solve_ms <- 1000 * (proc.time()[["elapsed"]] - t0)
  
  sol   <- res$primal_solution
  x_mat <- matrix(sol[seq_len(n_x)], nrow = N, ncol = T_yr)
  y_mat <- matrix(sol[off_y + seq_len(n_y)], nrow = P, ncol = T_yr)
  s_mat <- matrix(sol[off_s + seq_len(n_s)], nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  b_mat <- matrix(sol[off_b + seq_len(n_b)], nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  
  if (!lp_only) {
    x_mat <- round(x_mat)
    y_mat <- round(y_mat)
  }
  
  # Per-entity CapEx, mobilization, objective, and exact reserve/no-arbitrage audits
  capex_mat <- matrix(0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  mob_mat   <- matrix(0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  ent_obj   <- setNames(numeric(E_n), entity_ids)
  max_res_err <- 0
  
  for (e in seq_len(E_n)) {
    ii <- which(e_of_i == e)
    pp <- which(em_df$e_local == e)
    capex_mat[e, ] <- colSums(C_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE])
    mob_mat[e, ]   <- colSums(F_pt[pp, , drop = FALSE] * y_mat[pp, , drop = FALSE])
    ent_obj[e]     <- sum(ct_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE]) +
      sum(sweep(F_pt[pp, , drop = FALSE], 2, g_st, "*") * y_mat[pp, , drop = FALSE]) +
      sum(g_st * c_b * b_mat[e, ])
    
    s_prev <- ent$s0[e]
    for (t in seq_len(T_yr)) {
      s_chk <- (1 + r_s) * (s_prev + B_sub[e, t] - capex_mat[e, t] - mob_mat[e, t] + b_mat[e, t])
      max_res_err <- max(max_res_err, abs(s_chk - s_mat[e, t]))
      s_prev <- s_mat[e, t]
    }
  }
  
  slack_s   <- sweep(s_mat, 1, (1 + r_s) * ent$S_min, "-")
  no_arb_ok <- all(!(b_mat > 1e-4 & slack_s > 1e-2))
  
  list(
    status      = res$status_message,
    obj_milp    = res$objective_value,
    entity_objs = ent_obj,
    x_mat       = x_mat,
    y_mat       = y_mat,
    em_df       = em_df,
    s_mat       = s_mat,
    b_mat       = b_mat,
    capex_mat   = capex_mat,
    mob_mat     = mob_mat,
    max_res_err = max_res_err,
    no_arb_ok   = no_arb_ok,
    solve_ms    = solve_ms
  )
}

#' Solve Model 1b (Regional Procurement Bundling, RLT Formulation) across the portfolio
solve_model1b <- function(instance,
                          solo_objs        = NULL,
                          enforce_no_harm  = TRUE,
                          all_disc_objs    = NULL,
                          use_entity_floor = !lp_only,
                          use_solo_anchor  = FALSE,
                          z_fix            = NULL,
                          upper_bound      = NULL,
                          start_sol        = NULL,
                          no_harm_tol      = 1e-4,
                          threshold_form   = c("rlt", "naive"),
                          salvage_basis    = c("acquisition", "retail"),
                          lp_only          = FALSE,
                          mip_rel_gap      = 1e-7,
                          mip_abs_gap      = 1e-5,
                          time_limit       = 120,
                          threads          = NULL,
                          mip_heuristic_effort = 0.05,
                          log_to_console   = FALSE) {
  salvage_basis  <- match.arg(salvage_basis)
  threshold_form <- match.arg(threshold_form)
  stopifnot(!is.null(instance$m1_params))
  mp <- instance$m1_params
  
  entity_ids <- as.character(instance$entities$entity_id)
  ent        <- instance$entities
  B_sub      <- instance$B_mat
  sys_e      <- instance$systems
  C_e        <- instance$C_mat
  ct_e       <- instance$coeffs$c_tilde
  
  E_n    <- nrow(ent)
  N      <- nrow(sys_e)
  T_yr   <- as.integer(instance$params$T_years)
  r_s    <- instance$params$r_s
  c_b    <- instance$params$c_b
  g_st   <- instance$coeffs$gamma_start
  trades <- mp$trades
  M_n    <- length(trades)
  
  # Compute solo Model 1a benchmarks automatically if needed for No-Harm or Solo-Anchor
  if ((enforce_no_harm || use_solo_anchor) && is.null(solo_objs)) {
    solo_objs <- setNames(
      vapply(entity_ids, \(id) solve_model1a(instance, entity_ids = id, mip_rel_gap = 1e-9)$obj_milp, numeric(1)),
      entity_ids
    )
  } else if (!is.null(solo_objs)) {
    stopifnot(all(entity_ids %in% names(solo_objs)))
    solo_objs <- solo_objs[entity_ids]
  }
  
  e_of_i <- match(as.character(sys_e$entity_id), entity_ids)
  tr_i   <- as.character(sys_e[[mp$trade_col]])
  m_of_i <- match(tr_i, trades)
  d_of_i <- as.numeric(mp$d_vec[tr_i])
  
  em_df  <- distinct(tibble(entity_id = as.character(sys_e$entity_id), trade = tr_i)) |>
    mutate(
      e_local = match(entity_id, entity_ids),
      m_local = match(trade, trades)
    ) |>
    arrange(e_local, m_local)
  P      <- nrow(em_df)
  p_of_i <- match(paste(as.character(sys_e$entity_id), tr_i, sep = "||"),
                  paste(em_df$entity_id, em_df$trade, sep = "||"))
  
  F_pt <- matrix(0, nrow = P, ncol = T_yr)
  for (p in seq_len(P)) {
    F_pt[p, ] <- as.numeric(mp$F_arr[em_df$entity_id[p], em_df$trade[p], seq_len(T_yr)])
  }
  
  # Variable layout: [x (N*T), w (N*T), y (P*T), u (P*T), z (M*T), s_hat (E*T), b_hat (E*T)]
  n_x   <- N * T_yr
  n_w   <- N * T_yr
  n_y   <- P * T_yr
  n_u   <- P * T_yr
  n_z   <- M_n * T_yr
  n_s   <- E_n * T_yr
  n_b   <- E_n * T_yr
  off_w <- n_x
  off_y <- off_w + n_w
  off_u <- off_y + n_y
  off_z <- off_u + n_u
  off_s <- off_z + n_z
  off_b <- off_s + n_s
  n_var <- off_b + n_b
  
  i_of_xt <- rep(seq_len(N), times = T_yr)
  t_of_xt <- rep(seq_len(T_yr), each = N)
  p_of_pt <- rep(seq_len(P), times = T_yr)
  t_of_pt <- rep(seq_len(T_yr), each = P)
  e_of_et <- rep(seq_len(E_n), times = T_yr)
  t_of_et <- rep(seq_len(T_yr), each = E_n)
  
  C_vec  <- as.numeric(C_e[, seq_len(T_yr), drop = FALSE])
  ct_vec <- as.numeric(ct_e[, seq_len(T_yr), drop = FALSE])
  
  if (salvage_basis == "acquisition" &&
      !is.null(instance$coeffs$V_never) &&
      !is.null(instance$coeffs$dV)) {
    V_new_mat   <- sweep(instance$coeffs$dV[, seq_len(T_yr), drop = FALSE],
                         1, instance$coeffs$V_never, "+")
    g_T         <- instance$coeffs$gamma_end[T_yr]
    disc_pv_vec <- d_of_i[i_of_xt] *
      (g_st[t_of_xt] * C_vec - g_T * as.numeric(V_new_mat))
  } else {
    disc_pv_vec <- g_st[t_of_xt] * d_of_i[i_of_xt] * C_vec
  }
  disc_pv_mat <- matrix(disc_pv_vec, nrow = N, ncol = T_yr)
  
  allow_disc_it <- matrix(1.0, nrow = N, ncol = T_yr)
  if (use_entity_floor && is.null(all_disc_objs) && all(disc_pv_vec >= -1e-12)) {
    if (!is.null(z_fix)) {
      zf_mat <- z_fix[trades, seq_len(T_yr), drop = FALSE]
      allow_disc_mt <- ifelse(!is.na(zf_mat) & zf_mat < 0.5, 0.0, 1.0)
      allow_disc_it <- allow_disc_mt[m_of_i, , drop = FALSE]
    }
    d_eff_mat <- sweep(allow_disc_it, 1, d_of_i, "*")
    inst_ad <- instance
    inst_ad$C_mat[, seq_len(T_yr)]          <- C_e[, seq_len(T_yr), drop = FALSE] * (1 - d_eff_mat)
    inst_ad$coeffs$c_tilde[, seq_len(T_yr)] <- ct_e[, seq_len(T_yr), drop = FALSE] - disc_pv_mat * allow_disc_it
    all_disc_objs <- setNames(
      vapply(entity_ids, \(id) solve_model1a(inst_ad, entity_ids = id, mip_rel_gap = 1e-9)$obj_milp, numeric(1)),
      entity_ids
    )
  } else if (!is.null(all_disc_objs)) {
    stopifnot(all(entity_ids %in% names(all_disc_objs)))
    all_disc_objs <- all_disc_objs[entity_ids]
  }
  
  # Dynamic monetary scaling: $10k units on large portfolios (avoids both huge and tiny coeffs)
  sc     <- if (max(abs(C_vec), na.rm = TRUE) > 1e5) 1e4 else 1.0
  tol_sc <- if (sc > 1) 1e-4 else no_harm_tol
  
  # Objective vector (scaled by 1/sc; s_hat = s/sc and b_hat = b/sc)
  obj <- numeric(n_var)
  obj[seq_len(n_x)]         <- ct_vec / sc
  obj[off_w + seq_len(n_w)] <- -disc_pv_vec / sc
  obj[off_y + seq_len(n_y)] <- g_st[t_of_pt] * as.numeric(F_pt) / sc
  obj[off_b + seq_len(n_b)] <- g_st[t_of_et] * c_b
  
  # Bounds and types (w and u are continuous in [0, 1] via exact RLT)
  lb <- numeric(n_var)
  ub <- rep(Inf, n_var)
  ub[seq_len(n_x + n_w + n_y + n_u + n_z)] <- 1
  if (threshold_form == "naive") {
    ub[off_u + seq_len(n_u)] <- 0
  }
  # Exact dominated-floor precomputation & provable zero-fixing for non-critical variables
  is_crit_xt     <- (!is.na(sys_e$t_bar))[i_of_xt]
  allow_disc_vec <- as.numeric(allow_disc_it)
  net_ad_vec     <- ct_vec - disc_pv_vec * allow_disc_vec
  pi_plus_vec    <- ifelse(is_crit_xt, 0, pmax(0, net_ad_vec))
  ef_x_coeff     <- ifelse(is_crit_xt, net_ad_vec, pmin(0, net_ad_vec))
  ef_valid       <- use_entity_floor && !is.null(all_disc_objs) &&
    all(C_vec >= 0) && all(F_pt >= 0) && all(disc_pv_vec >= -1e-12) && r_s >= 0
  
  prune_xt <- integer(0)
  if (ef_valid) {
    sac_cap_e <- rep(Inf, E_n)
    if (enforce_no_harm && !is.null(solo_objs)) {
      sac_cap_e <- pmin(
        sac_cap_e,
        pmax(0, as.numeric(solo_objs) - as.numeric(all_disc_objs)) + max(1e-2, no_harm_tol)
      )
    }
    if (!is.null(upper_bound)) {
      glob_sac  <- max(0, as.numeric(upper_bound) - sum(as.numeric(all_disc_objs))) + max(1e-2, no_harm_tol)
      sac_cap_e <- pmin(sac_cap_e, glob_sac)
    }
    prune_xt <- which(!is_crit_xt & pi_plus_vec > sac_cap_e[e_of_i[i_of_xt]])
    if (length(prune_xt) > 0L) {
      ub[prune_xt]         <- 0
      ub[off_w + prune_xt] <- 0
    }
  }
  lb[off_s + seq_len(n_s)] <- (1 + r_s) * ent$S_min[e_of_et] / sc
  
  # Optional fixed z entries (0, 1, or NA to leave free)
  if (!is.null(z_fix)) {
    z_vec_fix <- as.numeric(z_fix[trades, seq_len(T_yr), drop = FALSE])
    is_f      <- !is.na(z_vec_fix)
    if (any(is_f)) {
      lb[off_z + which(is_f)] <- z_vec_fix[is_f]
      ub[off_z + which(is_f)] <- z_vec_fix[is_f]
    }
  }
  
  vtypes <- if (lp_only) {
    rep("C", n_var)
  } else {
    c(rep("I", n_x), rep("C", n_w), rep("I", n_y), rep("C", n_u), rep("I", n_z), rep("C", n_s + n_b))
  }
  
  # Sparse constraint assembly
  row_off <- 0L
  ti <- list(); tj <- list(); tx <- list()
  lhs_list <- list(); rhs_list <- list()
  
  add_block <- function(ri, cj, vx, lhs, rhs, n_rows) {
    ti[[length(ti) + 1L]]             <<- row_off + ri
    tj[[length(tj) + 1L]]             <<- cj
    tx[[length(tx) + 1L]]             <<- vx
    lhs_list[[length(lhs_list) + 1L]] <<- lhs
    rhs_list[[length(rhs_list) + 1L]] <<- rhs
    row_off <<- row_off + as.integer(n_rows)
  }
  
  # 1. At-most-once: sum_t x_{i,t} <= 1
  add_block(i_of_xt, seq_len(n_x), rep(1, n_x), rep(-Inf, N), rep(1, N), N)
  
  # 2. Critical deadlines: sum_{t <= t_bar_i} x_{i,t} == 1
  crit_idx <- which(!is.na(sys_e$t_bar))
  if (length(crit_idx) > 0L) {
    ri_c <- unlist(lapply(seq_along(crit_idx), \(k) rep(k, as.integer(sys_e$t_bar[crit_idx[k]]))))
    cj_c <- unlist(lapply(crit_idx, \(ii) (seq_len(as.integer(sys_e$t_bar[ii])) - 1L) * N + ii))
    add_block(ri_c, cj_c, rep(1, length(ri_c)),
              rep(1, length(crit_idx)), rep(1, length(crit_idx)), length(crit_idx))
  }
  
  # 3. Disaggregated mobilization linking: x_{i,t} - y_{p(i),t} <= 0
  add_block(
    c(seq_len(n_x), seq_len(n_x)),
    c(seq_len(n_x), off_y + (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(rep(1, n_x), rep(-1, n_x)),
    rep(-Inf, n_x), rep(0, n_x), n_x
  )
  
  # 3b. No phantom mobilization: y_{p,t} - sum_{i: p(i)=p} x_{i,t} <= 0
  add_block(
    c(seq_len(n_y), (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(off_y + seq_len(n_y), seq_len(n_x)),
    c(rep(1, n_y), rep(-1, n_x)),
    rep(-Inf, n_y), rep(0, n_y), n_y
  )
  
  # 4. Ring-fenced reserve balance (scaled by 1/sc)
  r_s_now <- seq_len(n_s)
  c_s_now <- off_s + seq_len(n_s)
  v_s_now <- rep(1, n_s)
  
  if (T_yr >= 2L) {
    t_g2    <- rep(2:T_yr, each = E_n)
    e_g2    <- rep(seq_len(E_n), times = T_yr - 1L)
    r_s_prv <- (t_g2 - 1L) * E_n + e_g2
    c_s_prv <- off_s + (t_g2 - 2L) * E_n + e_g2
    v_s_prv <- rep(-(1 + r_s), length(r_s_prv))
  } else {
    r_s_prv <- integer(0); c_s_prv <- integer(0); v_s_prv <- numeric(0)
  }
  
  r_x_res <- (t_of_xt - 1L) * E_n + e_of_i[i_of_xt]
  v_x_res <- (1 + r_s) * C_vec / sc
  v_w_res <- -(1 + r_s) * d_of_i[i_of_xt] * C_vec / sc
  
  r_y_res <- (t_of_pt - 1L) * E_n + em_df$e_local[p_of_pt]
  v_y_res <- (1 + r_s) * as.numeric(F_pt) / sc
  
  r_b_res <- seq_len(n_b)
  c_b_res <- off_b + seq_len(n_b)
  v_b_res <- rep(-(1 + r_s), n_b)
  
  rhs_res <- (1 + r_s) * as.numeric(B_sub[, seq_len(T_yr), drop = FALSE]) / sc
  rhs_res[seq_len(E_n)] <- rhs_res[seq_len(E_n)] + (1 + r_s) * ent$s0 / sc
  
  add_block(
    c(r_s_now, r_s_prv, r_x_res, r_x_res, r_y_res, r_b_res),
    c(c_s_now, c_s_prv, seq_len(n_x), off_w + seq_len(n_w), off_y + seq_len(n_y), c_b_res),
    c(v_s_now, v_s_prv, v_x_res, v_w_res, v_y_res, v_b_res),
    rhs_res, rhs_res, n_s
  )
  
  # 5. Exact RLT linearization of w_{i,t} = x_{i,t} z_{m,t} and u_{p,t} = y_{p,t} z_{m,t}
  z_col_of_xt <- off_z + (t_of_xt - 1L) * M_n + m_of_i[i_of_xt]
  u_col_of_xt <- off_u + (t_of_xt - 1L) * P + p_of_i[i_of_xt]
  z_col_of_pt <- off_z + (t_of_pt - 1L) * M_n + em_df$m_local[p_of_pt]
  
  # 5a: w - x <= 0
  add_block(
    c(seq_len(n_w), seq_len(n_w)),
    c(off_w + seq_len(n_w), seq_len(n_x)),
    c(rep(1, n_w), rep(-1, n_w)),
    rep(-Inf, n_w), rep(0, n_w), n_w
  )
  
  if (threshold_form == "rlt") {
    # 5b (RLT): w_{i,t} - u_{p(i),t} <= 0 (dominates w <= z and w <= y)
    add_block(
      c(seq_len(n_w), seq_len(n_w)),
      c(off_w + seq_len(n_w), u_col_of_xt),
      c(rep(1, n_w), rep(-1, n_w)),
      rep(-Inf, n_w), rep(0, n_w), n_w
    )
    # 5u1: u_{p,t} - y_{p,t} <= 0
    add_block(
      c(seq_len(n_u), seq_len(n_u)),
      c(off_u + seq_len(n_u), off_y + seq_len(n_y)),
      c(rep(1, n_u), rep(-1, n_u)),
      rep(-Inf, n_u), rep(0, n_u), n_u
    )
    # 5u2: u_{p,t} - z_{m(p),t} <= 0
    add_block(
      c(seq_len(n_u), seq_len(n_u)),
      c(off_u + seq_len(n_u), z_col_of_pt),
      c(rep(1, n_u), rep(-1, n_u)),
      rep(-Inf, n_u), rep(0, n_u), n_u
    )
    # 5u3 (Sherali-Adams): u_{p,t} - sum_{i: p(i)=p} w_{i,t} <= 0
    add_block(
      c(seq_len(n_u), (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
      c(off_u + seq_len(n_u), off_w + seq_len(n_w)),
      c(rep(1, n_u), rep(-1, n_w)),
      rep(-Inf, n_u), rep(0, n_u), n_u
    )
  } else {
    # 5b (Naive): w - z <= 0
    add_block(
      c(seq_len(n_w), seq_len(n_w)),
      c(off_w + seq_len(n_w), z_col_of_xt),
      c(rep(1, n_w), rep(-1, n_w)),
      rep(-Inf, n_w), rep(0, n_w), n_w
    )
  }
  
  # 5c: w - x - z >= -1 (only needed if any discount credit is <= 0)
  if (any(disc_pv_vec <= 0)) {
    add_block(
      c(seq_len(n_w), seq_len(n_w), seq_len(n_w)),
      c(off_w + seq_len(n_w), seq_len(n_x), z_col_of_xt),
      c(rep(1, n_w), rep(-1, n_w), rep(-1, n_w)),
      rep(-1, n_w), rep(Inf, n_w), n_w
    )
  }
  
  # 6. Regional volume threshold (scaled by 1/sc)
  r_vol_sys <- (t_of_xt - 1L) * M_n + m_of_i[i_of_xt]
  c_vol_sys <- if (threshold_form == "rlt") off_w + seq_len(n_w) else seq_len(n_x)
  add_block(
    c(r_vol_sys, seq_len(n_z)),
    c(c_vol_sys, off_z + seq_len(n_z)),
    c(C_vec / sc, -as.numeric(mp$Q_mat[trades, seq_len(T_yr), drop = FALSE]) / sc),
    rep(0, n_z), rep(Inf, n_z), n_z
  )
  
  # 7. Multi-campus participation threshold (RLT uses u_{p,t}; Naive uses y_{p,t})
  r_part_y <- (t_of_pt - 1L) * M_n + em_df$m_local[p_of_pt]
  c_part_y <- if (threshold_form == "rlt") off_u + seq_len(n_u) else off_y + seq_len(n_y)
  add_block(
    c(r_part_y, seq_len(n_z)),
    c(c_part_y, off_z + seq_len(n_z)),
    c(rep(1, n_y), -rep(as.numeric(mp$K_min[trades]), times = T_yr)),
    rep(0, n_z), rep(Inf, n_z), n_z
  )
  
  # 8a. No-Harm (Individual Rationality) ceiling: J_e^(1b) <= J_e^solo + tol
  if (enforce_no_harm) {
    add_block(
      c(e_of_i[i_of_xt], e_of_i[i_of_xt], em_df$e_local[p_of_pt], e_of_et),
      c(seq_len(n_x), off_w + seq_len(n_w), off_y + seq_len(n_y), off_b + seq_len(n_b)),
      c(ct_vec / sc, -disc_pv_vec / sc, g_st[t_of_pt] * as.numeric(F_pt) / sc, g_st[t_of_et] * c_b),
      rep(-Inf, E_n), as.numeric(solo_objs) / sc + tol_sc, E_n
    )
  }
  
  # 8b. Dominated Entity-Floor cuts: sum ef_x_coeff * x + F * y + c_b * b >= J_e^all_disc
  if (ef_valid) {
    add_block(
      c(e_of_i[i_of_xt], em_df$e_local[p_of_pt], e_of_et),
      c(seq_len(n_x), off_y + seq_len(n_y), off_b + seq_len(n_b)),
      c(ef_x_coeff / sc, g_st[t_of_pt] * as.numeric(F_pt) / sc, g_st[t_of_et] * c_b),
      as.numeric(all_disc_objs) / sc - tol_sc, rep(Inf, E_n), E_n
    )
  }
  
  # 8c. Dominated Solo-Anchor cuts: exact Model 1a floor via b' = b + sum d*C*w
  sa_valid <- use_solo_anchor && !is.null(solo_objs) &&
    all(C_vec >= 0) && all(F_pt >= 0) && all(d_of_i >= 0) && r_s >= 0 && c_b >= 0
  if (sa_valid) {
    keep_sa    <- is_crit_xt | (ct_vec <= 0)
    sa_x_coeff <- ifelse(keep_sa, ct_vec, 0)
    sa_w_coeff <- ifelse(keep_sa, g_st[t_of_xt] * c_b * d_of_i[i_of_xt] * C_vec, 0)
    add_block(
      c(e_of_i[i_of_xt], e_of_i[i_of_xt], em_df$e_local[p_of_pt], e_of_et),
      c(seq_len(n_x), off_w + seq_len(n_w), off_y + seq_len(n_y), off_b + seq_len(n_b)),
      c(sa_x_coeff / sc, sa_w_coeff / sc, g_st[t_of_pt] * as.numeric(F_pt) / sc, g_st[t_of_et] * c_b),
      as.numeric(solo_objs) / sc - tol_sc, rep(Inf, E_n), E_n
    )
  }
  
  A   <- sparseMatrix(i = unlist(ti), j = unlist(tj), x = unlist(tx), dims = c(row_off, n_var))
  lhs <- unlist(lhs_list)
  rhs <- unlist(rhs_list)
  
  n_threads <- if (is.null(threads) || threads < 1L) {
    nc <- parallel::detectCores(logical = TRUE)
    if (is.na(nc) || nc < 1L) 1L else as.integer(nc)
  } else {
    as.integer(threads)
  }
  par_mode <- if (n_threads == 1L) "off" else "on"
  
  t0  <- proc.time()[["elapsed"]]
  start_vec <- NULL
  if (!lp_only && !is.null(start_sol)) {
    z_st <- start_sol$z_mat[trades, seq_len(T_yr), drop = FALSE]
    u_st <- if (threshold_form == "naive") {
      rep(0, n_u)
    } else {
      as.numeric(start_sol$y_mat * z_st[em_df$m_local, , drop = FALSE])
    }
    start_vec <- c(
      as.numeric(start_sol$x_mat),
      as.numeric(start_sol$w_mat),
      as.numeric(start_sol$y_mat),
      u_st,
      as.numeric(z_st),
      as.numeric(start_sol$s_mat[entity_ids, seq_len(T_yr), drop = FALSE]) / sc,
      as.numeric(start_sol$b_mat[entity_ids, seq_len(T_yr), drop = FALSE]) / sc
    )
  }
  res <- highs_solve(
    L       = obj,
    lower   = lb,
    upper   = ub,
    A       = A,
    lhs     = lhs,
    rhs     = rhs,
    types   = vtypes,
    start   = start_vec,
    control = highs_control(
      mip_rel_gap    = mip_rel_gap,
      mip_abs_gap    = mip_abs_gap / sc,
      time_limit     = time_limit,
      threads        = n_threads,
      parallel       = par_mode,
      mip_heuristic_effort = mip_heuristic_effort,
      log_to_console = log_to_console
    )
  )
  solve_ms <- 1000 * (proc.time()[["elapsed"]] - t0)
  
  sol   <- res$primal_solution
  x_mat <- matrix(sol[seq_len(n_x)], nrow = N, ncol = T_yr)
  w_mat <- matrix(sol[off_w + seq_len(n_w)], nrow = N, ncol = T_yr)
  y_mat <- matrix(sol[off_y + seq_len(n_y)], nrow = P, ncol = T_yr)
  z_mat <- matrix(sol[off_z + seq_len(n_z)], nrow = M_n, ncol = T_yr, dimnames = list(trades, paste0("t", seq_len(T_yr))))
  s_mat <- sc * matrix(sol[off_s + seq_len(n_s)], nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  b_mat <- sc * matrix(sol[off_b + seq_len(n_b)], nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  
  # Exact RLT bilinear audit (before rounding w_mat)
  xz_mat      <- x_mat * z_mat[m_of_i, , drop = FALSE]
  max_rlt_err <- if (lp_only) NA_real_ else max(abs(w_mat - xz_mat))
  
  if (!lp_only) {
    x_mat <- round(x_mat)
    w_mat <- round(w_mat)
    y_mat <- round(y_mat)
    z_mat <- round(z_mat)
  }
  
  # Per-entity accounting and strict audits (in exact dollars)
  gross_capex_mat <- matrix(0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  disc_cash_mat   <- matrix(0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  mob_mat         <- matrix(0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  ent_obj         <- setNames(numeric(E_n), entity_ids)
  max_res_err     <- 0
  
  for (e in seq_len(E_n)) {
    ii <- which(e_of_i == e)
    pp <- which(em_df$e_local == e)
    gross_capex_mat[e, ] <- colSums(C_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE])
    disc_cash_mat[e, ]   <- colSums(sweep(C_e[ii, seq_len(T_yr), drop = FALSE], 1, d_of_i[ii], "*") *
                                      w_mat[ii, , drop = FALSE])
    mob_mat[e, ]         <- colSums(F_pt[pp, , drop = FALSE] * y_mat[pp, , drop = FALSE])
    ent_obj[e] <- sum(ct_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE]) -
      sum(disc_pv_mat[ii, , drop = FALSE] * w_mat[ii, , drop = FALSE]) +
      sum(sweep(F_pt[pp, , drop = FALSE], 2, g_st, "*") * y_mat[pp, , drop = FALSE]) +
      sum(g_st * c_b * b_mat[e, ])
    
    s_prev <- ent$s0[e]
    for (t in seq_len(T_yr)) {
      s_chk <- (1 + r_s) * (s_prev + B_sub[e, t] - (gross_capex_mat[e, t] - disc_cash_mat[e, t]) -
                              mob_mat[e, t] + b_mat[e, t])
      max_res_err <- max(max_res_err, abs(s_chk - s_mat[e, t]))
      s_prev <- s_mat[e, t]
    }
  }
  
  slack_s        <- sweep(s_mat, 1, (1 + r_s) * ent$S_min, "-")
  no_arb_ok      <- all(!(b_mat > 1e-4 & slack_s > 1e-2))
  no_harm_ok     <- if (!is.null(solo_objs)) all(ent_obj <= solo_objs + 1e-2) else NA
  mip_gap        <- if (!is.null(res$info$mip_gap)) as.numeric(res$info$mip_gap) else NA_real_
  mip_dual_bound <- if (!is.null(res$info$mip_dual_bound)) sc * as.numeric(res$info$mip_dual_bound) else NA_real_
  
  list(
    status          = res$status_message,
    obj_milp        = sc * res$objective_value,
    entity_objs     = ent_obj,
    solo_objs       = solo_objs,
    x_mat           = x_mat,
    w_mat           = w_mat,
    y_mat           = y_mat,
    z_mat           = z_mat,
    em_df           = em_df,
    s_mat           = s_mat,
    b_mat           = b_mat,
    gross_capex_mat = gross_capex_mat,
    disc_cash_mat   = disc_cash_mat,
    mob_mat         = mob_mat,
    max_rlt_err     = max_rlt_err,
    max_res_err     = max_res_err,
    no_arb_ok       = no_arb_ok,
    no_harm_ok      = no_harm_ok,
    solve_ms        = solve_ms,
    disc_obj_mat    = disc_pv_mat * w_mat,
    all_disc_objs   = all_disc_objs,
    mip_gap         = mip_gap,
    mip_dual_bound  = mip_dual_bound,
    n_pruned_x      = length(prune_xt)
  )
}