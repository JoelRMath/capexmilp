library(Matrix)
library(highs)
library(dplyr)

#' Exact Bertsimas-Sim (2004, Theorem 2) violation probability upper bound B(n, Gamma)
bs_violation_bound <- function(n, gamma) {
  n <- as.integer(n)
  if (is.na(n) || n <= 0L) return(0.0)
  if (gamma >= n - 1e-12)  return(0.0)
  gamma <- max(0.0, as.numeric(gamma))
  nu    <- (gamma + n) / 2.0
  fl    <- floor(nu)
  mu    <- nu - fl
  (1.0 - mu) * dbinom(fl, size = n, prob = 0.5) +
    pbinom(fl, size = n, prob = 0.5, lower.tail = FALSE)
}

#' Invert B(n, Gamma) <= eps to calibrate campus budgets Gamma_e from a target risk level eps
calibrate_gamma_bs <- function(n_vec, eps = 0.05) {
  stopifnot(eps > 0 && eps < 1)
  out <- vapply(as.integer(n_vec), function(n) {
    if (is.na(n) || n <= 0L) return(0.0)
    if (bs_violation_bound(n, 0.0) <= eps) return(0.0)
    if (bs_violation_bound(n, n - 1e-9) > eps) return(as.numeric(n))
    uniroot(
      function(g) bs_violation_bound(n, g) - eps,
      lower = 0.0, upper = n - 1e-9, tol = 1e-9
    )$root
  }, numeric(1))
  names(out) <- names(n_vec)
  out
}

#' Exact primal worst-case overrun Omega(w, Gamma) and closed-form optimal dual (p*, q*)
calc_wc_overrun <- function(weights, gamma) {
  gamma <- max(0.0, as.numeric(gamma))
  pos   <- weights > 1e-15
  if (gamma <= 0.0 || !any(pos)) {
    return(list(omega = 0.0, p = 0.0, q = rep(0.0, length(weights))))
  }
  ws <- sort(weights[pos], decreasing = TRUE)
  m  <- length(ws)
  if (gamma >= m) {
    return(list(omega = sum(ws), p = 0.0, q = pmax(0.0, weights)))
  }
  k    <- as.integer(floor(gamma))
  frac <- gamma - k
  p    <- ws[k + 1L]
  q    <- pmax(0.0, weights - p)
  om   <- (if (k > 0L) sum(ws[seq_len(k)]) else 0.0) + frac * p
  list(omega = om, p = p, q = q)
}

#' Attach Model 2 (Bertsimas-Sim project-overrun robustness) parameters to a Model 1 instance
attach_model2_params <- function(instance,
                                 sigma_trade = 0.20,
                                 Gamma       = 0.0,
                                 eps         = NULL,
                                 n_ref       = NULL) {
  stopifnot(!is.null(instance$m1_params))
  mp     <- instance$m1_params
  trades <- mp$trades
  M_n    <- length(trades)
  eids   <- as.character(instance$entities$entity_id)
  E_n    <- length(eids)
  T_yr   <- as.integer(instance$params$T_years)
  
  if (length(sigma_trade) == 1L && is.null(names(sigma_trade))) {
    sigma_vec <- setNames(rep(as.numeric(sigma_trade), M_n), trades)
  } else {
    stopifnot(all(trades %in% names(sigma_trade)))
    sigma_vec <- as.numeric(sigma_trade[trades])
    names(sigma_vec) <- trades
  }
  stopifnot(all(sigma_vec >= 0))
  
  tr_i      <- as.character(instance$systems[[mp$trade_col]])
  sigma_i   <- as.numeric(sigma_vec[tr_i])
  C_hat_mat <- sweep(instance$C_mat[, seq_len(T_yr), drop = FALSE], 1, sigma_i, "*")
  
  if (!is.null(eps)) {
    if (is.null(n_ref)) {
      tab   <- table(factor(as.character(instance$systems$entity_id), levels = eids))
      n_ref <- setNames(as.integer(tab), eids)
    } else {
      stopifnot(all(eids %in% names(n_ref)))
      n_ref <- setNames(as.integer(n_ref[eids]), eids)
    }
    Gamma_vec <- calibrate_gamma_bs(n_ref, eps = eps)
    cal_mode  <- sprintf("calibrated(eps=%.4f)", eps)
  } else {
    if (length(Gamma) == 1L && is.null(names(Gamma))) {
      Gamma_vec <- setNames(rep(as.numeric(Gamma), E_n), eids)
    } else {
      stopifnot(all(eids %in% names(Gamma)))
      Gamma_vec <- as.numeric(Gamma[eids])
      names(Gamma_vec) <- eids
    }
    stopifnot(all(Gamma_vec >= 0))
    cal_mode <- "explicit"
  }
  
  inst2 <- instance
  inst2$m2_params <- list(
    sigma_vec = sigma_vec,
    C_hat_mat = C_hat_mat,
    Gamma_vec = Gamma_vec,
    eps       = eps,
    n_ref     = n_ref,
    cal_mode  = cal_mode
  )
  inst2
}

#' Build compact per-system Bertsimas-Sim dual index with automatic box collapse
build_bs_sys_index <- function(alive_rob_mat, e_of_i, Gamma_vec, E_n, T_yr) {
  N       <- nrow(alive_rob_mat)
  box_et  <- matrix(FALSE, nrow = E_n, ncol = T_yr)
  dual_et <- matrix(FALSE, nrow = E_n, ncol = T_yr)
  
  q_sys_list  <- list()
  q_term_list <- list()
  q_counter   <- 0L
  
  for (e in seq_len(E_n)) {
    ge <- Gamma_vec[e]
    if (ge <= 1e-12) next
    ii_e <- which(e_of_i == e)
    if (length(ii_e) == 0L) next
    for (tau in seq_len(T_yr)) {
      sub_m  <- alive_rob_mat[ii_e, seq_len(tau), drop = FALSE]
      ii_tau <- ii_e[rowSums(sub_m) > 0L]
      n_act  <- length(ii_tau)
      if (n_act == 0L) next
      if (ge >= n_act - 1e-12) {
        box_et[e, tau] <- TRUE
      } else {
        dual_et[e, tau] <- TRUE
        q_ids <- seq.int(q_counter + 1L, q_counter + n_act)
        q_counter <- q_counter + n_act
        q_sys_list[[length(q_sys_list) + 1L]] <- tibble(
          q_idx = q_ids, i = ii_tau, e = rep(e, n_act), tau = rep(tau, n_act)
        )
        tm_list <- lapply(seq_len(n_act), function(k) {
          i0 <- ii_tau[k]
          ts <- which(alive_rob_mat[i0, seq_len(tau)])
          tibble(
            q_idx  = rep(q_ids[k], length(ts)),
            i      = rep(i0, length(ts)),
            t      = ts,
            tau    = rep(tau, length(ts)),
            xt_idx = (ts - 1L) * N + i0
          )
        })
        q_term_list[[length(q_term_list) + 1L]] <- bind_rows(tm_list)
      }
    }
  }
  
  q_sys_df <- if (length(q_sys_list) > 0L) {
    bind_rows(q_sys_list)
  } else {
    tibble(q_idx = integer(0), i = integer(0), e = integer(0), tau = integer(0))
  }
  q_term_df <- if (length(q_term_list) > 0L) {
    bind_rows(q_term_list)
  } else {
    tibble(q_idx = integer(0), i = integer(0), t = integer(0), tau = integer(0), xt_idx = integer(0))
  }
  
  list(box_et = box_et, dual_et = dual_et, q_sys_df = q_sys_df, q_term_df = q_term_df)
}

#' Build compact per-system Bertsimas-Sim index for optional robust objective
build_bs_obj_index <- function(alive_rob_mat, e_of_i, Gamma_vec, E_n, T_yr) {
  N      <- nrow(alive_rob_mat)
  box_e  <- rep(FALSE, E_n)
  dual_e <- rep(FALSE, E_n)
  q_list <- list()
  t_list <- list()
  q_cnt  <- 0L
  
  for (e in seq_len(E_n)) {
    ge <- Gamma_vec[e]
    if (ge <= 1e-12) next
    ii_e   <- which(e_of_i == e)
    ii_act <- ii_e[rowSums(alive_rob_mat[ii_e, , drop = FALSE]) > 0L]
    n_act  <- length(ii_act)
    if (n_act == 0L) next
    if (ge >= n_act - 1e-12) {
      box_e[e] <- TRUE
    } else {
      dual_e[e] <- TRUE
      q_ids <- seq.int(q_cnt + 1L, q_cnt + n_act)
      q_cnt <- q_cnt + n_act
      q_list[[length(q_list) + 1L]] <- tibble(q_idx = q_ids, i = ii_act, e = rep(e, n_act))
      tm_list <- lapply(seq_len(n_act), function(k) {
        i0 <- ii_act[k]
        ts <- which(alive_rob_mat[i0, ])
        tibble(q_idx = rep(q_ids[k], length(ts)), i = rep(i0, length(ts)),
               t = ts, xt_idx = (ts - 1L) * N + i0)
      })
      t_list[[length(t_list) + 1L]] <- bind_rows(tm_list)
    }
  }
  
  q_df <- if (length(q_list) > 0L) bind_rows(q_list) else tibble(q_idx = integer(0), i = integer(0), e = integer(0))
  t_df <- if (length(t_list) > 0L) bind_rows(t_list) else tibble(q_idx = integer(0), i = integer(0), t = integer(0), xt_idx = integer(0))
  list(box_e = box_e, dual_e = dual_e, q_df = q_df, t_df = t_df)
}

#' Solve Model 2a (Siloed Robust Mobilization, Sparse s_{e,t} + Per-System Bertsimas-Sim)
solve_model2a <- function(instance,
                          entity_ids       = NULL,
                          robust_objective = FALSE,
                          lp_only          = FALSE,
                          mip_rel_gap      = 1e-9,
                          mip_abs_gap      = 1e-6,
                          time_limit       = 60,
                          log_to_console   = FALSE) {
  stopifnot(!is.null(instance$m1_params), !is.null(instance$m2_params))
  mp  <- instance$m1_params
  mp2 <- instance$m2_params
  
  entity_ids <- if (is.null(entity_ids)) as.character(instance$entities$entity_id) else as.character(entity_ids)
  e_idx      <- match(entity_ids, as.character(instance$entities$entity_id))
  stopifnot(all(!is.na(e_idx)))
  ent        <- instance$entities[e_idx, , drop = FALSE]
  B_sub      <- instance$B_mat[e_idx, , drop = FALSE]
  Gamma_vec  <- setNames(as.numeric(mp2$Gamma_vec[entity_ids]), entity_ids)
  
  i_keep  <- which(as.character(instance$systems$entity_id) %in% entity_ids)
  sys_e   <- instance$systems[i_keep, , drop = FALSE]
  C_e     <- instance$C_mat[i_keep, , drop = FALSE]
  C_hat_e <- mp2$C_hat_mat[i_keep, , drop = FALSE]
  ct_e    <- instance$coeffs$c_tilde[i_keep, , drop = FALSE]
  
  E_n     <- nrow(ent)
  N       <- nrow(sys_e)
  T_yr    <- as.integer(instance$params$T_years)
  r_s     <- instance$params$r_s
  R       <- 1.0 + r_s
  c_b     <- instance$params$c_b
  g_st    <- instance$coeffs$gamma_start
  
  e_of_i <- match(as.character(sys_e$entity_id), entity_ids)
  tr_i   <- as.character(sys_e[[mp$trade_col]])
  
  em_df  <- distinct(tibble(entity_id = as.character(sys_e$entity_id), trade = tr_i)) |>
    mutate(e_local = match(entity_id, entity_ids)) |>
    arrange(e_local, trade)
  P      <- nrow(em_df)
  p_of_i <- match(paste(as.character(sys_e$entity_id), tr_i, sep = "||"),
                  paste(em_df$entity_id, em_df$trade, sep = "||"))
  
  F_pt <- matrix(0.0, nrow = P, ncol = T_yr)
  for (p in seq_len(P)) {
    F_pt[p, ] <- as.numeric(mp$F_arr[em_df$entity_id[p], em_df$trade[p], seq_len(T_yr)])
  }
  
  i_of_xt <- rep(seq_len(N), times = T_yr)
  t_of_xt <- rep(seq_len(T_yr), each = N)
  p_of_pt <- rep(seq_len(P), times = T_yr)
  t_of_pt <- rep(seq_len(T_yr), each = P)
  e_of_et <- rep(seq_len(E_n), times = T_yr)
  t_of_et <- rep(seq_len(T_yr), each = E_n)
  
  C_vec     <- as.numeric(C_e[, seq_len(T_yr), drop = FALSE])
  C_hat_vec <- as.numeric(C_hat_e[, seq_len(T_yr), drop = FALSE])
  ct_vec    <- as.numeric(ct_e[, seq_len(T_yr), drop = FALSE])
  
  crit_late     <- which(!is.na(sys_e$t_bar[i_of_xt]) & t_of_xt > as.integer(sys_e$t_bar[i_of_xt]))
  alive_xt      <- rep(TRUE, N * T_yr)
  if (length(crit_late) > 0L) alive_xt[crit_late] <- FALSE
  alive_rob_mat <- matrix(alive_xt & C_hat_vec > 1e-12, nrow = N, ncol = T_yr)
  
  bs_res  <- build_bs_sys_index(alive_rob_mat, e_of_i, Gamma_vec, E_n, T_yr)
  q_sys   <- bs_res$q_sys_df
  q_term  <- bs_res$q_term_df
  box_et  <- bs_res$box_et
  dual_et <- bs_res$dual_et
  
  bs_obj <- if (robust_objective) {
    build_bs_obj_index(alive_rob_mat, e_of_i, Gamma_vec, E_n, T_yr)
  } else {
    list(box_e = rep(FALSE, E_n), dual_e = rep(FALSE, E_n),
         q_df = tibble(q_idx = integer(0), i = integer(0), e = integer(0)),
         t_df = tibble(q_idx = integer(0), i = integer(0), t = integer(0), xt_idx = integer(0)))
  }
  
  # Variable layout: [x, y, s_hat, b_hat, p_tilde, q_tilde, (opt) p_obj, q_obj]
  n_x    <- N * T_yr
  n_y    <- P * T_yr
  n_s    <- E_n * T_yr
  n_b    <- E_n * T_yr
  n_p    <- E_n * T_yr
  n_q    <- nrow(q_sys)
  n_pobj <- if (robust_objective) E_n else 0L
  n_qobj <- nrow(bs_obj$q_df)
  
  off_y    <- n_x
  off_s    <- off_y + n_y
  off_b    <- off_s + n_s
  off_p    <- off_b + n_b
  off_q    <- off_p + n_p
  off_pobj <- off_q + n_q
  off_qobj <- off_pobj + n_pobj
  n_var    <- off_qobj + n_qobj
  
  sc <- if (max(abs(C_vec), na.rm = TRUE) > 1e5) 1e4 else 1.0
  
  obj <- numeric(n_var)
  obj[seq_len(n_x)]         <- ct_vec / sc
  obj[off_y + seq_len(n_y)] <- g_st[t_of_pt] * as.numeric(F_pt) / sc
  obj[off_b + seq_len(n_b)] <- g_st[t_of_et] * c_b
  if (robust_objective) {
    box_x <- which(alive_xt & C_hat_vec > 1e-12 & bs_obj$box_e[e_of_i[i_of_xt]])
    if (length(box_x) > 0L) {
      obj[box_x] <- obj[box_x] + g_st[t_of_xt[box_x]] * C_hat_vec[box_x] / sc
    }
    obj[off_pobj + seq_len(n_pobj)] <- ifelse(bs_obj$dual_e, Gamma_vec, 0.0)
    if (n_qobj > 0L) obj[off_qobj + seq_len(n_qobj)] <- 1.0
  }
  
  lb <- numeric(n_var)
  ub <- rep(Inf, n_var)
  ub[seq_len(n_x + n_y)]   <- 1.0
  lb[off_s + seq_len(n_s)] <- R * ent$S_min[e_of_et] / sc
  if (length(crit_late) > 0L) ub[crit_late] <- 0.0
  inactive_p <- which(!as.logical(dual_et))
  if (length(inactive_p) > 0L) ub[off_p + inactive_p] <- 0.0
  if (robust_objective && any(!bs_obj$dual_e)) {
    ub[off_pobj + which(!bs_obj$dual_e)] <- 0.0
  }
  
  vtypes <- if (lp_only) rep("C", n_var) else c(rep("I", n_x + n_y), rep("C", n_var - n_x - n_y))
  
  row_off <- 0L
  ti <- list(); tj <- list(); tx <- list()
  lhs_list <- list(); rhs_list <- list()
  
  add_block <- function(ri, cj, vx, lhs, rhs, n_rows) {
    if (n_rows <= 0L) return(invisible(NULL))
    ti[[length(ti) + 1L]]             <<- row_off + ri
    tj[[length(tj) + 1L]]             <<- cj
    tx[[length(tx) + 1L]]             <<- vx
    lhs_list[[length(lhs_list) + 1L]] <<- lhs
    rhs_list[[length(rhs_list) + 1L]] <<- rhs
    row_off <<- row_off + as.integer(n_rows)
  }
  
  # 1. At-most-once
  add_block(i_of_xt, seq_len(n_x), rep(1.0, n_x), rep(-Inf, N), rep(1.0, N), N)
  
  # 2. Critical deadlines
  crit_idx <- which(!is.na(sys_e$t_bar))
  if (length(crit_idx) > 0L) {
    ri_c <- unlist(lapply(seq_along(crit_idx), \(k) rep(k, as.integer(sys_e$t_bar[crit_idx[k]]))))
    cj_c <- unlist(lapply(crit_idx, \(ii) (seq_len(as.integer(sys_e$t_bar[ii])) - 1L) * N + ii))
    add_block(ri_c, cj_c, rep(1.0, length(ri_c)),
              rep(1.0, length(crit_idx)), rep(1.0, length(crit_idx)), length(crit_idx))
  }
  
  # 3a & 3b. Mobilization linking
  add_block(
    c(seq_len(n_x), seq_len(n_x)),
    c(seq_len(n_x), off_y + (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(rep(1.0, n_x), rep(-1.0, n_x)),
    rep(-Inf, n_x), rep(0.0, n_x), n_x
  )
  add_block(
    c(seq_len(n_y), (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(off_y + seq_len(n_y), seq_len(n_x)),
    c(rep(1.0, n_y), rep(-1.0, n_x)),
    rep(-Inf, n_y), rep(0.0, n_y), n_y
  )
  
  # 4a. Sparse nominal reserve recursion (identical to Model 1a)
  r_s_now <- seq_len(n_s); c_s_now <- off_s + seq_len(n_s); v_s_now <- rep(1.0, n_s)
  if (T_yr >= 2L) {
    t_g2    <- rep(2:T_yr, each = E_n)
    e_g2    <- rep(seq_len(E_n), times = T_yr - 1L)
    r_s_prv <- (t_g2 - 1L) * E_n + e_g2
    c_s_prv <- off_s + (t_g2 - 2L) * E_n + e_g2
    v_s_prv <- rep(-R, length(r_s_prv))
  } else {
    r_s_prv <- integer(0); c_s_prv <- integer(0); v_s_prv <- numeric(0)
  }
  r_x_res <- (t_of_xt - 1L) * E_n + e_of_i[i_of_xt]
  v_x_res <- R * C_vec / sc
  r_y_res <- (t_of_pt - 1L) * E_n + em_df$e_local[p_of_pt]
  v_y_res <- R * as.numeric(F_pt) / sc
  r_b_res <- seq_len(n_b); c_b_res <- off_b + seq_len(n_b); v_b_res <- rep(-R, n_b)
  
  rhs_res <- R * as.numeric(B_sub[, seq_len(T_yr), drop = FALSE]) / sc
  rhs_res[seq_len(E_n)] <- rhs_res[seq_len(E_n)] + R * ent$s0 / sc
  
  add_block(
    c(r_s_now, r_s_prv, r_x_res, r_y_res, r_b_res),
    c(c_s_now, c_s_prv, seq_len(n_x), off_y + seq_len(n_y), c_b_res),
    c(v_s_now, v_s_prv, v_x_res, v_y_res, v_b_res),
    rhs_res, rhs_res, n_s
  )
  
  # 4b. Sparse unit-scaled robust reserve floor: s_{e,tau} - Gamma_e p_tilde - sum q_tilde >= R * S_min / sc
  act_dual <- which(as.logical(dual_et))
  if (length(act_dual) > 0L) {
    dual_row_map <- integer(n_s)
    dual_row_map[act_dual] <- seq_along(act_dual)
    q_et_idx <- (q_sys$tau - 1L) * E_n + q_sys$e
    add_block(
      c(seq_along(act_dual), seq_along(act_dual), dual_row_map[q_et_idx]),
      c(off_s + act_dual, off_p + act_dual, off_q + q_sys$q_idx),
      c(rep(1.0, length(act_dual)), -Gamma_vec[e_of_et[act_dual]], rep(-1.0, n_q)),
      R * ent$S_min[e_of_et[act_dual]] / sc, rep(Inf, length(act_dual)), length(act_dual)
    )
  }
  act_box <- which(as.logical(box_et))
  if (length(act_box) > 0L) {
    ri_bx <- list(); cj_bx <- list(); vx_bx <- list()
    for (k in seq_along(act_box)) {
      et0 <- act_box[k]; e0 <- e_of_et[et0]; tau0 <- t_of_et[et0]
      ri_bx[[length(ri_bx) + 1L]] <- k
      cj_bx[[length(cj_bx) + 1L]] <- off_s + et0
      vx_bx[[length(vx_bx) + 1L]] <- 1.0
      idx_x <- which(alive_xt & e_of_i[i_of_xt] == e0 & t_of_xt <= tau0 & C_hat_vec > 1e-12)
      if (length(idx_x) > 0L) {
        ri_bx[[length(ri_bx) + 1L]] <- rep(k, length(idx_x))
        cj_bx[[length(cj_bx) + 1L]] <- idx_x
        vx_bx[[length(vx_bx) + 1L]] <- -(R^(tau0 + 1L - t_of_xt[idx_x])) * C_hat_vec[idx_x] / sc
      }
    }
    add_block(
      unlist(ri_bx), unlist(cj_bx), unlist(vx_bx),
      R * ent$S_min[e_of_et[act_box]] / sc, rep(Inf, length(act_box)), length(act_box)
    )
  }
  
  # 5. Per-system BS dual rows: p_tilde + q_tilde - sum_{t<=tau} R^{tau+1-t} (C_hat/sc) x_{i,t} >= 0
  if (n_q > 0L) {
    p_col_q <- off_p + (q_sys$tau - 1L) * E_n + q_sys$e
    wt_tm   <- (R^(q_term$tau + 1L - q_term$t)) * C_hat_vec[q_term$xt_idx] / sc
    add_block(
      c(q_sys$q_idx, q_sys$q_idx, q_term$q_idx),
      c(p_col_q, off_q + q_sys$q_idx, q_term$xt_idx),
      c(rep(1.0, n_q), rep(1.0, n_q), -wt_tm),
      rep(0.0, n_q), rep(Inf, n_q), n_q
    )
  }
  
  # 6. Optional robust objective dual rows
  if (robust_objective && n_qobj > 0L) {
    wt_o <- g_st[bs_obj$t_df$t] * C_hat_vec[bs_obj$t_df$xt_idx] / sc
    add_block(
      c(bs_obj$q_df$q_idx, bs_obj$q_df$q_idx, bs_obj$t_df$q_idx),
      c(off_pobj + bs_obj$q_df$e, off_qobj + bs_obj$q_df$q_idx, bs_obj$t_df$xt_idx),
      c(rep(1.0, n_qobj), rep(1.0, n_qobj), -wt_o),
      rep(0.0, n_qobj), rep(Inf, n_qobj), n_qobj
    )
  }
  
  A   <- sparseMatrix(i = unlist(ti), j = unlist(tj), x = unlist(tx), dims = c(row_off, n_var))
  lhs <- unlist(lhs_list)
  rhs <- unlist(rhs_list)
  
  t0  <- proc.time()[["elapsed"]]
  res <- highs_solve(
    L = obj, lower = lb, upper = ub, A = A, lhs = lhs, rhs = rhs, types = vtypes,
    control = highs_control(
      mip_rel_gap = mip_rel_gap, mip_abs_gap = mip_abs_gap / sc,
      time_limit = time_limit, log_to_console = log_to_console
    )
  )
  solve_ms <- 1000 * (proc.time()[["elapsed"]] - t0)
  
  sol   <- res$primal_solution
  x_mat <- matrix(sol[seq_len(n_x)], nrow = N, ncol = T_yr)
  y_mat <- matrix(sol[off_y + seq_len(n_y)], nrow = P, ncol = T_yr)
  s_mat <- sc * matrix(sol[off_s + seq_len(n_s)], nrow = E_n, ncol = T_yr,
                       dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  b_mat <- sc * matrix(sol[off_b + seq_len(n_b)], nrow = E_n, ncol = T_yr,
                       dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  if (!lp_only) {
    x_mat <- round(x_mat)
    y_mat <- round(y_mat)
  }
  
  capex_mat     <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  mob_mat       <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  wc_overrun_m  <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  rob_slack_mat <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  ent_obj       <- setNames(numeric(E_n), entity_ids)
  ent_obj_nom   <- setNames(numeric(E_n), entity_ids)
  max_rob_viol  <- 0.0
  max_res_err   <- 0.0
  
  for (e in seq_len(E_n)) {
    ii <- which(e_of_i == e)
    pp <- which(em_df$e_local == e)
    capex_mat[e, ] <- colSums(C_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE])
    mob_mat[e, ]   <- colSums(F_pt[pp, , drop = FALSE] * y_mat[pp, , drop = FALSE])
    
    nom_e <- sum(ct_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE]) +
      sum(sweep(F_pt[pp, , drop = FALSE], 2, g_st, "*") * y_mat[pp, , drop = FALSE]) +
      sum(g_st * c_b * b_mat[e, ])
    ent_obj_nom[e] <- nom_e
    if (robust_objective) {
      w_sys_o    <- rowSums(sweep(C_hat_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE], 2, g_st, "*"))
      ent_obj[e] <- nom_e + calc_wc_overrun(w_sys_o, Gamma_vec[e])$omega
    } else {
      ent_obj[e] <- nom_e
    }
    
    s_prev <- ent$s0[e]
    for (tau in seq_len(T_yr)) {
      s_chk       <- R * (s_prev + B_sub[e, tau] - capex_mat[e, tau] - mob_mat[e, tau] + b_mat[e, tau])
      max_res_err <- max(max_res_err, abs(s_chk - s_mat[e, tau]))
      s_prev      <- s_mat[e, tau]
      
      wt_sys <- rowSums(sweep(
        C_hat_e[ii, seq_len(tau), drop = FALSE] * x_mat[ii, seq_len(tau), drop = FALSE],
        2, R^(tau + 1L - seq_len(tau)), "*"
      ))
      om_tau <- calc_wc_overrun(wt_sys, Gamma_vec[e])$omega
      wc_overrun_m[e, tau]  <- om_tau
      slack_tau             <- s_mat[e, tau] - om_tau - R * ent$S_min[e]
      rob_slack_mat[e, tau] <- slack_tau
      max_rob_viol          <- max(max_rob_viol, max(0.0, -slack_tau))
    }
  }
  
  no_arb_ok <- all(!(b_mat > 1e-4 & rob_slack_mat > 1e-2))
  
  list(
    status         = res$status_message,
    obj_milp       = sc * res$objective_value,
    entity_objs    = ent_obj,
    entity_obj_nom = ent_obj_nom,
    Gamma_vec      = Gamma_vec,
    x_mat          = x_mat,
    y_mat          = y_mat,
    em_df          = em_df,
    s_mat          = s_mat,
    b_mat          = b_mat,
    capex_mat      = capex_mat,
    mob_mat        = mob_mat,
    wc_overrun_mat = wc_overrun_m,
    rob_slack_mat  = rob_slack_mat,
    max_res_err    = max_res_err,
    max_rob_viol   = max_rob_viol,
    no_arb_ok      = no_arb_ok,
    solve_ms       = solve_ms,
    n_q_vars       = n_q
  )
}

#' Solve Model 2b (Regional Procurement Bundling + Sparse s_{e,t} Bertsimas-Sim Robustness)
solve_model2b <- function(instance,
                          solo_objs            = NULL,
                          enforce_no_harm      = TRUE,
                          all_disc_objs        = NULL,
                          use_entity_floor     = !lp_only,
                          robust_objective     = FALSE,
                          z_fix                = NULL,
                          upper_bound          = NULL,
                          start_sol            = NULL,
                          no_harm_tol          = 1e-4,
                          threshold_form       = c("rlt", "naive"),
                          salvage_basis        = c("acquisition", "retail"),
                          lp_only              = FALSE,
                          mip_rel_gap          = 1e-4,
                          mip_abs_gap          = 1e-3,
                          time_limit           = 180,
                          threads              = NULL,
                          mip_heuristic_effort = 0.05,
                          log_to_console       = FALSE) {
  salvage_basis  <- match.arg(salvage_basis)
  threshold_form <- match.arg(threshold_form)
  stopifnot(!is.null(instance$m1_params), !is.null(instance$m2_params))
  mp  <- instance$m1_params
  mp2 <- instance$m2_params
  
  entity_ids <- as.character(instance$entities$entity_id)
  ent        <- instance$entities
  B_sub      <- instance$B_mat
  sys_e      <- instance$systems
  C_e        <- instance$C_mat
  C_hat_e    <- mp2$C_hat_mat
  ct_e       <- instance$coeffs$c_tilde
  Gamma_vec  <- setNames(as.numeric(mp2$Gamma_vec[entity_ids]), entity_ids)
  
  E_n     <- nrow(ent)
  N       <- nrow(sys_e)
  T_yr    <- as.integer(instance$params$T_years)
  r_s     <- instance$params$r_s
  R       <- 1.0 + r_s
  c_b     <- instance$params$c_b
  g_st    <- instance$coeffs$gamma_start
  trades  <- mp$trades
  M_n     <- length(trades)
  
  if (enforce_no_harm && is.null(solo_objs)) {
    solo_objs <- setNames(
      vapply(entity_ids, \(id) solve_model2a(instance, entity_ids = id,
                                             robust_objective = robust_objective,
                                             mip_rel_gap = 1e-9)$obj_milp, numeric(1)),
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
    mutate(e_local = match(entity_id, entity_ids), m_local = match(trade, trades)) |>
    arrange(e_local, m_local)
  P      <- nrow(em_df)
  p_of_i <- match(paste(as.character(sys_e$entity_id), tr_i, sep = "||"),
                  paste(em_df$entity_id, em_df$trade, sep = "||"))
  
  F_pt <- matrix(0.0, nrow = P, ncol = T_yr)
  for (p in seq_len(P)) {
    F_pt[p, ] <- as.numeric(mp$F_arr[em_df$entity_id[p], em_df$trade[p], seq_len(T_yr)])
  }
  
  i_of_xt <- rep(seq_len(N), times = T_yr)
  t_of_xt <- rep(seq_len(T_yr), each = N)
  p_of_pt <- rep(seq_len(P), times = T_yr)
  t_of_pt <- rep(seq_len(T_yr), each = P)
  e_of_et <- rep(seq_len(E_n), times = T_yr)
  t_of_et <- rep(seq_len(T_yr), each = E_n)
  
  C_vec     <- as.numeric(C_e[, seq_len(T_yr), drop = FALSE])
  C_hat_vec <- as.numeric(C_hat_e[, seq_len(T_yr), drop = FALSE])
  ct_vec    <- as.numeric(ct_e[, seq_len(T_yr), drop = FALSE])
  
  if (salvage_basis == "acquisition" &&
      !is.null(instance$coeffs$V_never) &&
      !is.null(instance$coeffs$dV)) {
    V_new_mat   <- sweep(instance$coeffs$dV[, seq_len(T_yr), drop = FALSE],
                         1, instance$coeffs$V_never, "+")
    g_T         <- instance$coeffs$gamma_end[T_yr]
    disc_pv_vec <- d_of_i[i_of_xt] * (g_st[t_of_xt] * C_vec - g_T * as.numeric(V_new_mat))
  } else {
    disc_pv_vec <- g_st[t_of_xt] * d_of_i[i_of_xt] * C_vec
  }
  disc_pv_mat <- matrix(disc_pv_vec, nrow = N, ncol = T_yr)
  
  allow_disc_it <- matrix(1.0, nrow = N, ncol = T_yr)
  if (use_entity_floor && is.null(all_disc_objs) && all(disc_pv_vec >= -1e-12)) {
    if (!is.null(z_fix)) {
      zf_mat        <- z_fix[trades, seq_len(T_yr), drop = FALSE]
      allow_disc_mt <- ifelse(!is.na(zf_mat) & zf_mat < 0.5, 0.0, 1.0)
      allow_disc_it <- allow_disc_mt[m_of_i, , drop = FALSE]
    }
    d_eff_mat <- sweep(allow_disc_it, 1, d_of_i, "*")
    inst_ad   <- instance
    inst_ad$C_mat[, seq_len(T_yr)]               <- C_e[, seq_len(T_yr), drop = FALSE] * (1.0 - d_eff_mat)
    inst_ad$m2_params$C_hat_mat[, seq_len(T_yr)] <- C_hat_e[, seq_len(T_yr), drop = FALSE] * (1.0 - d_eff_mat)
    inst_ad$coeffs$c_tilde[, seq_len(T_yr)]      <- ct_e[, seq_len(T_yr), drop = FALSE] - disc_pv_mat * allow_disc_it
    all_disc_objs <- setNames(
      vapply(entity_ids, \(id) solve_model2a(inst_ad, entity_ids = id,
                                             robust_objective = robust_objective,
                                             mip_rel_gap = 1e-9)$obj_milp, numeric(1)),
      entity_ids
    )
  } else if (!is.null(all_disc_objs)) {
    stopifnot(all(entity_ids %in% names(all_disc_objs)))
    all_disc_objs <- all_disc_objs[entity_ids]
  }
  
  is_crit_xt     <- (!is.na(sys_e$t_bar))[i_of_xt]
  allow_disc_vec <- as.numeric(allow_disc_it)
  net_ad_vec     <- ct_vec - disc_pv_vec * allow_disc_vec
  pi_plus_vec    <- ifelse(is_crit_xt, 0.0, pmax(0.0, net_ad_vec))
  ef_x_coeff     <- ifelse(is_crit_xt, net_ad_vec, pmin(0.0, net_ad_vec))
  ef_valid       <- use_entity_floor && !is.null(all_disc_objs) &&
    all(C_vec >= 0) && all(C_hat_vec >= 0) && all(F_pt >= 0) &&
    all(disc_pv_vec >= -1e-12) && r_s >= 0
  
  crit_late <- which(is_crit_xt & t_of_xt > as.integer(sys_e$t_bar[i_of_xt]))
  prune_xt  <- integer(0)
  if (ef_valid) {
    sac_cap_e <- rep(Inf, E_n)
    if (enforce_no_harm && !is.null(solo_objs)) {
      sac_cap_e <- pmin(
        sac_cap_e,
        pmax(0.0, as.numeric(solo_objs) - as.numeric(all_disc_objs)) + max(1e-2, no_harm_tol)
      )
    }
    if (!is.null(upper_bound)) {
      glob_sac  <- max(0.0, as.numeric(upper_bound) - sum(as.numeric(all_disc_objs))) + max(1e-2, no_harm_tol)
      sac_cap_e <- pmin(sac_cap_e, glob_sac)
    }
    prune_xt <- which(!is_crit_xt & pi_plus_vec > sac_cap_e[e_of_i[i_of_xt]])
  }
  
  alive_xt <- rep(TRUE, N * T_yr)
  if (length(crit_late) > 0L) alive_xt[crit_late] <- FALSE
  if (length(prune_xt)  > 0L) alive_xt[prune_xt]  <- FALSE
  alive_rob_mat <- matrix(alive_xt & C_hat_vec > 1e-12, nrow = N, ncol = T_yr)
  
  bs_res  <- build_bs_sys_index(alive_rob_mat, e_of_i, Gamma_vec, E_n, T_yr)
  q_sys   <- bs_res$q_sys_df
  q_term  <- bs_res$q_term_df
  box_et  <- bs_res$box_et
  dual_et <- bs_res$dual_et
  
  bs_obj <- if (robust_objective) {
    build_bs_obj_index(alive_rob_mat, e_of_i, Gamma_vec, E_n, T_yr)
  } else {
    list(box_e = rep(FALSE, E_n), dual_e = rep(FALSE, E_n),
         q_df = tibble(q_idx = integer(0), i = integer(0), e = integer(0)),
         t_df = tibble(q_idx = integer(0), i = integer(0), t = integer(0), xt_idx = integer(0)))
  }
  
  # Variable layout: [x, w, y, u, z, s_hat, b_hat, p_tilde, q_tilde, (opt) p_obj, q_obj]
  n_x    <- N * T_yr
  n_w    <- N * T_yr
  n_y    <- P * T_yr
  n_u    <- P * T_yr
  n_z    <- M_n * T_yr
  n_s    <- E_n * T_yr
  n_b    <- E_n * T_yr
  n_p    <- E_n * T_yr
  n_q    <- nrow(q_sys)
  n_pobj <- if (robust_objective) E_n else 0L
  n_qobj <- nrow(bs_obj$q_df)
  
  off_w    <- n_x
  off_y    <- off_w + n_w
  off_u    <- off_y + n_y
  off_z    <- off_u + n_u
  off_s    <- off_z + n_z
  off_b    <- off_s + n_s
  off_p    <- off_b + n_b
  off_q    <- off_p + n_p
  off_pobj <- off_q + n_q
  off_qobj <- off_pobj + n_pobj
  n_var    <- off_qobj + n_qobj
  
  sc     <- if (max(abs(C_vec), na.rm = TRUE) > 1e5) 1e4 else 1.0
  tol_sc <- if (sc > 1) 1e-4 else no_harm_tol
  
  obj <- numeric(n_var)
  obj[seq_len(n_x)]         <- ct_vec / sc
  obj[off_w + seq_len(n_w)] <- -disc_pv_vec / sc
  obj[off_y + seq_len(n_y)] <- g_st[t_of_pt] * as.numeric(F_pt) / sc
  obj[off_b + seq_len(n_b)] <- g_st[t_of_et] * c_b
  if (robust_objective) {
    box_x <- which(alive_xt & C_hat_vec > 1e-12 & bs_obj$box_e[e_of_i[i_of_xt]])
    if (length(box_x) > 0L) {
      add_o <- g_st[t_of_xt[box_x]] * C_hat_vec[box_x] / sc
      obj[box_x]         <- obj[box_x] + add_o
      obj[off_w + box_x] <- obj[off_w + box_x] - d_of_i[i_of_xt[box_x]] * add_o
    }
    obj[off_pobj + seq_len(n_pobj)] <- ifelse(bs_obj$dual_e, Gamma_vec, 0.0)
    if (n_qobj > 0L) obj[off_qobj + seq_len(n_qobj)] <- 1.0
  }
  
  lb <- numeric(n_var)
  ub <- rep(Inf, n_var)
  ub[seq_len(n_x + n_w + n_y + n_u + n_z)] <- 1.0
  lb[off_s + seq_len(n_s)]                 <- R * ent$S_min[e_of_et] / sc
  if (threshold_form == "naive") ub[off_u + seq_len(n_u)] <- 0.0
  
  dead_xt <- which(!alive_xt)
  if (length(dead_xt) > 0L) {
    ub[dead_xt]         <- 0.0
    ub[off_w + dead_xt] <- 0.0
  }
  inactive_p <- which(!as.logical(dual_et))
  if (length(inactive_p) > 0L) ub[off_p + inactive_p] <- 0.0
  if (robust_objective && any(!bs_obj$dual_e)) {
    ub[off_pobj + which(!bs_obj$dual_e)] <- 0.0
  }
  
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
    c(rep("I", n_x), rep("C", n_w), rep("I", n_y), rep("C", n_u), rep("I", n_z),
      rep("C", n_var - n_x - n_w - n_y - n_u - n_z))
  }
  
  row_off <- 0L
  ti <- list(); tj <- list(); tx <- list()
  lhs_list <- list(); rhs_list <- list()
  
  add_block <- function(ri, cj, vx, lhs, rhs, n_rows) {
    if (n_rows <= 0L) return(invisible(NULL))
    ti[[length(ti) + 1L]]             <<- row_off + ri
    tj[[length(tj) + 1L]]             <<- cj
    tx[[length(tx) + 1L]]             <<- vx
    lhs_list[[length(lhs_list) + 1L]] <<- lhs
    rhs_list[[length(rhs_list) + 1L]] <<- rhs
    row_off <<- row_off + as.integer(n_rows)
  }
  
  # 1. At-most-once
  add_block(i_of_xt, seq_len(n_x), rep(1.0, n_x), rep(-Inf, N), rep(1.0, N), N)
  
  # 2. Critical deadlines
  crit_idx <- which(!is.na(sys_e$t_bar))
  if (length(crit_idx) > 0L) {
    ri_c <- unlist(lapply(seq_along(crit_idx), \(k) rep(k, as.integer(sys_e$t_bar[crit_idx[k]]))))
    cj_c <- unlist(lapply(crit_idx, \(ii) (seq_len(as.integer(sys_e$t_bar[ii])) - 1L) * N + ii))
    add_block(ri_c, cj_c, rep(1.0, length(ri_c)),
              rep(1.0, length(crit_idx)), rep(1.0, length(crit_idx)), length(crit_idx))
  }
  
  # 3a & 3b. Mobilization linking
  add_block(
    c(seq_len(n_x), seq_len(n_x)),
    c(seq_len(n_x), off_y + (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(rep(1.0, n_x), rep(-1.0, n_x)),
    rep(-Inf, n_x), rep(0.0, n_x), n_x
  )
  add_block(
    c(seq_len(n_y), (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
    c(off_y + seq_len(n_y), seq_len(n_x)),
    c(rep(1.0, n_y), rep(-1.0, n_x)),
    rep(-Inf, n_y), rep(0.0, n_y), n_y
  )
  
  # 4a. Sparse nominal reserve recursion (identical to Model 1b)
  r_s_now <- seq_len(n_s); c_s_now <- off_s + seq_len(n_s); v_s_now <- rep(1.0, n_s)
  if (T_yr >= 2L) {
    t_g2    <- rep(2:T_yr, each = E_n)
    e_g2    <- rep(seq_len(E_n), times = T_yr - 1L)
    r_s_prv <- (t_g2 - 1L) * E_n + e_g2
    c_s_prv <- off_s + (t_g2 - 2L) * E_n + e_g2
    v_s_prv <- rep(-R, length(r_s_prv))
  } else {
    r_s_prv <- integer(0); c_s_prv <- integer(0); v_s_prv <- numeric(0)
  }
  r_x_res <- (t_of_xt - 1L) * E_n + e_of_i[i_of_xt]
  v_x_res <- R * C_vec / sc
  v_w_res <- -R * d_of_i[i_of_xt] * C_vec / sc
  r_y_res <- (t_of_pt - 1L) * E_n + em_df$e_local[p_of_pt]
  v_y_res <- R * as.numeric(F_pt) / sc
  r_b_res <- seq_len(n_b); c_b_res <- off_b + seq_len(n_b); v_b_res <- rep(-R, n_b)
  
  rhs_res <- R * as.numeric(B_sub[, seq_len(T_yr), drop = FALSE]) / sc
  rhs_res[seq_len(E_n)] <- rhs_res[seq_len(E_n)] + R * ent$s0 / sc
  
  add_block(
    c(r_s_now, r_s_prv, r_x_res, r_x_res, r_y_res, r_b_res),
    c(c_s_now, c_s_prv, seq_len(n_x), off_w + seq_len(n_w), off_y + seq_len(n_y), c_b_res),
    c(v_s_now, v_s_prv, v_x_res, v_w_res, v_y_res, v_b_res),
    rhs_res, rhs_res, n_s
  )
  
  # 4b. Sparse unit-scaled robust reserve floor
  act_dual <- which(as.logical(dual_et))
  if (length(act_dual) > 0L) {
    dual_row_map <- integer(n_s)
    dual_row_map[act_dual] <- seq_along(act_dual)
    q_et_idx <- (q_sys$tau - 1L) * E_n + q_sys$e
    add_block(
      c(seq_along(act_dual), seq_along(act_dual), dual_row_map[q_et_idx]),
      c(off_s + act_dual, off_p + act_dual, off_q + q_sys$q_idx),
      c(rep(1.0, length(act_dual)), -Gamma_vec[e_of_et[act_dual]], rep(-1.0, n_q)),
      R * ent$S_min[e_of_et[act_dual]] / sc, rep(Inf, length(act_dual)), length(act_dual)
    )
  }
  act_box <- which(as.logical(box_et))
  if (length(act_box) > 0L) {
    ri_bx <- list(); cj_bx <- list(); vx_bx <- list()
    for (k in seq_along(act_box)) {
      et0 <- act_box[k]; e0 <- e_of_et[et0]; tau0 <- t_of_et[et0]
      ri_bx[[length(ri_bx) + 1L]] <- k
      cj_bx[[length(cj_bx) + 1L]] <- off_s + et0
      vx_bx[[length(vx_bx) + 1L]] <- 1.0
      idx_x <- which(alive_xt & e_of_i[i_of_xt] == e0 & t_of_xt <= tau0 & C_hat_vec > 1e-12)
      if (length(idx_x) > 0L) {
        wt_bx <- (R^(tau0 + 1L - t_of_xt[idx_x])) * C_hat_vec[idx_x] / sc
        ri_bx[[length(ri_bx) + 1L]] <- rep(k, length(idx_x))
        cj_bx[[length(cj_bx) + 1L]] <- idx_x
        vx_bx[[length(vx_bx) + 1L]] <- -wt_bx
        ri_bx[[length(ri_bx) + 1L]] <- rep(k, length(idx_x))
        cj_bx[[length(cj_bx) + 1L]] <- off_w + idx_x
        vx_bx[[length(vx_bx) + 1L]] <- d_of_i[i_of_xt[idx_x]] * wt_bx
      }
    }
    add_block(
      unlist(ri_bx), unlist(cj_bx), unlist(vx_bx),
      R * ent$S_min[e_of_et[act_box]] / sc, rep(Inf, length(act_box)), length(act_box)
    )
  }
  
  # 4c. Per-system BS dual rows: p_tilde + q_tilde - sum R^{tau+1-t} (C_hat/sc)(x - d*w) >= 0
  if (n_q > 0L) {
    p_col_q <- off_p + (q_sys$tau - 1L) * E_n + q_sys$e
    wt_tm   <- (R^(q_term$tau + 1L - q_term$t)) * C_hat_vec[q_term$xt_idx] / sc
    d_tm    <- d_of_i[q_term$i]
    add_block(
      c(q_sys$q_idx, q_sys$q_idx, q_term$q_idx, q_term$q_idx),
      c(p_col_q, off_q + q_sys$q_idx, q_term$xt_idx, off_w + q_term$xt_idx),
      c(rep(1.0, n_q), rep(1.0, n_q), -wt_tm, d_tm * wt_tm),
      rep(0.0, n_q), rep(Inf, n_q), n_q
    )
  }
  
  # 4d. Optional robust objective dual rows
  if (robust_objective && n_qobj > 0L) {
    wt_o <- g_st[bs_obj$t_df$t] * C_hat_vec[bs_obj$t_df$xt_idx] / sc
    d_o  <- d_of_i[bs_obj$t_df$i]
    add_block(
      c(bs_obj$q_df$q_idx, bs_obj$q_df$q_idx, bs_obj$t_df$q_idx, bs_obj$t_df$q_idx),
      c(off_pobj + bs_obj$q_df$e, off_qobj + bs_obj$q_df$q_idx, bs_obj$t_df$xt_idx, off_w + bs_obj$t_df$xt_idx),
      c(rep(1.0, n_qobj), rep(1.0, n_qobj), -wt_o, d_o * wt_o),
      rep(0.0, n_qobj), rep(Inf, n_qobj), n_qobj
    )
  }
  
  # 5. Exact RLT linearization of w = x*z and u = y*z
  z_col_of_xt <- off_z + (t_of_xt - 1L) * M_n + m_of_i[i_of_xt]
  u_col_of_xt <- off_u + (t_of_xt - 1L) * P + p_of_i[i_of_xt]
  z_col_of_pt <- off_z + (t_of_pt - 1L) * M_n + em_df$m_local[p_of_pt]
  
  add_block(
    c(seq_len(n_w), seq_len(n_w)),
    c(off_w + seq_len(n_w), seq_len(n_x)),
    c(rep(1.0, n_w), rep(-1.0, n_w)),
    rep(-Inf, n_w), rep(0.0, n_w), n_w
  )
  if (threshold_form == "rlt") {
    add_block(
      c(seq_len(n_w), seq_len(n_w)),
      c(off_w + seq_len(n_w), u_col_of_xt),
      c(rep(1.0, n_w), rep(-1.0, n_w)),
      rep(-Inf, n_w), rep(0.0, n_w), n_w
    )
    add_block(
      c(seq_len(n_u), seq_len(n_u)),
      c(off_u + seq_len(n_u), off_y + seq_len(n_y)),
      c(rep(1.0, n_u), rep(-1.0, n_u)),
      rep(-Inf, n_u), rep(0.0, n_u), n_u
    )
    add_block(
      c(seq_len(n_u), seq_len(n_u)),
      c(off_u + seq_len(n_u), z_col_of_pt),
      c(rep(1.0, n_u), rep(-1.0, n_u)),
      rep(-Inf, n_u), rep(0.0, n_u), n_u
    )
    add_block(
      c(seq_len(n_u), (t_of_xt - 1L) * P + p_of_i[i_of_xt]),
      c(off_u + seq_len(n_u), off_w + seq_len(n_w)),
      c(rep(1.0, n_u), rep(-1.0, n_w)),
      rep(-Inf, n_u), rep(0.0, n_u), n_u
    )
  } else {
    add_block(
      c(seq_len(n_w), seq_len(n_w)),
      c(off_w + seq_len(n_w), z_col_of_xt),
      c(rep(1.0, n_w), rep(-1.0, n_w)),
      rep(-Inf, n_w), rep(0.0, n_w), n_w
    )
  }
  if (any(disc_pv_vec <= 0)) {
    add_block(
      c(seq_len(n_w), seq_len(n_w), seq_len(n_w)),
      c(off_w + seq_len(n_w), seq_len(n_x), z_col_of_xt),
      c(rep(1.0, n_w), rep(-1.0, n_w), rep(-1.0, n_w)),
      rep(-1.0, n_w), rep(Inf, n_w), n_w
    )
  }
  
  # 6. Regional volume threshold
  r_vol_sys <- (t_of_xt - 1L) * M_n + m_of_i[i_of_xt]
  c_vol_sys <- if (threshold_form == "rlt") off_w + seq_len(n_w) else seq_len(n_x)
  add_block(
    c(r_vol_sys, seq_len(n_z)),
    c(c_vol_sys, off_z + seq_len(n_z)),
    c(C_vec / sc, -as.numeric(mp$Q_mat[trades, seq_len(T_yr), drop = FALSE]) / sc),
    rep(0.0, n_z), rep(Inf, n_z), n_z
  )
  
  # 7. Multi-campus participation threshold
  r_part_y <- (t_of_pt - 1L) * M_n + em_df$m_local[p_of_pt]
  c_part_y <- if (threshold_form == "rlt") off_u + seq_len(n_u) else off_y + seq_len(n_y)
  add_block(
    c(r_part_y, seq_len(n_z)),
    c(c_part_y, off_z + seq_len(n_z)),
    c(rep(1.0, n_y), -rep(as.numeric(mp$K_min[trades]), times = T_yr)),
    rep(0.0, n_z), rep(Inf, n_z), n_z
  )
  
  # 8a. No-Harm ceiling
  if (enforce_no_harm) {
    ri_nh <- c(e_of_i[i_of_xt], e_of_i[i_of_xt], em_df$e_local[p_of_pt], e_of_et)
    cj_nh <- c(seq_len(n_x), off_w + seq_len(n_w), off_y + seq_len(n_y), off_b + seq_len(n_b))
    vx_nh <- c(ct_vec / sc, -disc_pv_vec / sc, g_st[t_of_pt] * as.numeric(F_pt) / sc, g_st[t_of_et] * c_b)
    if (robust_objective) {
      box_x <- which(alive_xt & C_hat_vec > 1e-12 & bs_obj$box_e[e_of_i[i_of_xt]])
      if (length(box_x) > 0L) {
        add_o <- g_st[t_of_xt[box_x]] * C_hat_vec[box_x] / sc
        ri_nh <- c(ri_nh, e_of_i[i_of_xt[box_x]], e_of_i[i_of_xt[box_x]])
        cj_nh <- c(cj_nh, box_x, off_w + box_x)
        vx_nh <- c(vx_nh, add_o, -d_of_i[i_of_xt[box_x]] * add_o)
      }
      if (any(bs_obj$dual_e)) {
        de <- which(bs_obj$dual_e)
        ri_nh <- c(ri_nh, de); cj_nh <- c(cj_nh, off_pobj + de); vx_nh <- c(vx_nh, Gamma_vec[de])
      }
      if (n_qobj > 0L) {
        ri_nh <- c(ri_nh, bs_obj$q_df$e); cj_nh <- c(cj_nh, off_qobj + bs_obj$q_df$q_idx); vx_nh <- c(vx_nh, rep(1.0, n_qobj))
      }
    }
    add_block(ri_nh, cj_nh, vx_nh, rep(-Inf, E_n), as.numeric(solo_objs) / sc + tol_sc, E_n)
  }
  
  # 8b. Dominated Entity-Floor cuts
  if (ef_valid) {
    ri_ef <- c(e_of_i[i_of_xt], em_df$e_local[p_of_pt], e_of_et)
    cj_ef <- c(seq_len(n_x), off_y + seq_len(n_y), off_b + seq_len(n_b))
    vx_ef <- c(ef_x_coeff / sc, g_st[t_of_pt] * as.numeric(F_pt) / sc, g_st[t_of_et] * c_b)
    if (robust_objective) {
      box_x <- which(alive_xt & C_hat_vec > 1e-12 & bs_obj$box_e[e_of_i[i_of_xt]])
      if (length(box_x) > 0L) {
        add_o <- g_st[t_of_xt[box_x]] * C_hat_vec[box_x] / sc
        ri_ef <- c(ri_ef, e_of_i[i_of_xt[box_x]], e_of_i[i_of_xt[box_x]])
        cj_ef <- c(cj_ef, box_x, off_w + box_x)
        vx_ef <- c(vx_ef, add_o, -d_of_i[i_of_xt[box_x]] * add_o)
      }
      if (any(bs_obj$dual_e)) {
        de <- which(bs_obj$dual_e)
        ri_ef <- c(ri_ef, de); cj_ef <- c(cj_ef, off_pobj + de); vx_ef <- c(vx_ef, Gamma_vec[de])
      }
      if (n_qobj > 0L) {
        ri_ef <- c(ri_ef, bs_obj$q_df$e); cj_ef <- c(cj_ef, off_qobj + bs_obj$q_df$q_idx); vx_ef <- c(vx_ef, rep(1.0, n_qobj))
      }
    }
    add_block(ri_ef, cj_ef, vx_ef, as.numeric(all_disc_objs) / sc - tol_sc, rep(Inf, E_n), E_n)
  }
  
  A   <- sparseMatrix(i = unlist(ti), j = unlist(tj), x = unlist(tx), dims = c(row_off, n_var))
  lhs <- unlist(lhs_list)
  rhs <- unlist(rhs_list)
  
  # Exact warm-start reconstruction for sparse s_hat and rescaled (p_tilde*, q_tilde*)
  start_vec <- NULL
  if (!lp_only && !is.null(start_sol)) {
    x_st <- as.numeric(start_sol$x_mat)
    w_st <- as.numeric(start_sol$w_mat)
    y_st <- as.numeric(start_sol$y_mat)
    z_st <- start_sol$z_mat[trades, seq_len(T_yr), drop = FALSE]
    u_st <- if (threshold_form == "naive") {
      rep(0.0, n_u)
    } else {
      as.numeric(start_sol$y_mat * z_st[em_df$m_local, , drop = FALSE])
    }
    s_st <- as.numeric(start_sol$s_mat[entity_ids, seq_len(T_yr), drop = FALSE]) / sc
    b_st <- as.numeric(start_sol$b_mat[entity_ids, seq_len(T_yr), drop = FALSE]) / sc
    
    p_st <- numeric(n_p)
    q_st <- numeric(n_q)
    if (n_q > 0L) {
      tm_val <- (R^(q_term$tau + 1L - q_term$t)) * (C_hat_vec[q_term$xt_idx] / sc) *
        (x_st[q_term$xt_idx] - d_of_i[q_term$i] * w_st[q_term$xt_idx])
      alpha_q <- numeric(n_q)
      agg     <- rowsum(tm_val, q_term$q_idx, reorder = FALSE)
      alpha_q[as.integer(rownames(agg))] <- as.numeric(agg)
      
      for (e in seq_len(E_n)) {
        for (tau in seq_len(T_yr)) {
          if (!dual_et[e, tau]) next
          kk <- which(q_sys$e == e & q_sys$tau == tau)
          dc <- calc_wc_overrun(alpha_q[kk], Gamma_vec[e])
          p_st[(tau - 1L) * E_n + e] <- dc$p
          q_st[kk]                   <- dc$q
        }
      }
    }
    pobj_st <- numeric(n_pobj)
    qobj_st <- numeric(n_qobj)
    if (robust_objective && n_qobj > 0L) {
      tm_o <- g_st[bs_obj$t_df$t] * (C_hat_vec[bs_obj$t_df$xt_idx] / sc) *
        (x_st[bs_obj$t_df$xt_idx] - d_of_i[bs_obj$t_df$i] * w_st[bs_obj$t_df$xt_idx])
      alpha_o <- numeric(n_qobj)
      agg_o   <- rowsum(tm_o, bs_obj$t_df$q_idx, reorder = FALSE)
      alpha_o[as.integer(rownames(agg_o))] <- as.numeric(agg_o)
      for (e in which(bs_obj$dual_e)) {
        kk <- which(bs_obj$q_df$e == e)
        dc <- calc_wc_overrun(alpha_o[kk], Gamma_vec[e])
        pobj_st[e]  <- dc$p
        qobj_st[kk] <- dc$q
      }
    }
    start_vec <- c(x_st, w_st, y_st, u_st, as.numeric(z_st), s_st, b_st, p_st, q_st, pobj_st, qobj_st)
  }
  
  n_threads <- if (is.null(threads) || threads < 1L) {
    nc <- parallel::detectCores(logical = TRUE)
    if (is.na(nc) || nc < 1L) 1L else as.integer(nc)
  } else {
    as.integer(threads)
  }
  par_mode <- if (n_threads == 1L) "off" else "on"
  
  t0  <- proc.time()[["elapsed"]]
  res <- highs_solve(
    L = obj, lower = lb, upper = ub, A = A, lhs = lhs, rhs = rhs,
    types = vtypes, start = start_vec,
    control = highs_control(
      mip_rel_gap = mip_rel_gap, mip_abs_gap = mip_abs_gap / sc,
      time_limit = time_limit, threads = n_threads, parallel = par_mode,
      mip_heuristic_effort = mip_heuristic_effort, log_to_console = log_to_console
    )
  )
  solve_ms <- 1000 * (proc.time()[["elapsed"]] - t0)
  
  sol   <- res$primal_solution
  x_mat <- matrix(sol[seq_len(n_x)], nrow = N, ncol = T_yr)
  w_mat <- matrix(sol[off_w + seq_len(n_w)], nrow = N, ncol = T_yr)
  y_mat <- matrix(sol[off_y + seq_len(n_y)], nrow = P, ncol = T_yr)
  z_mat <- matrix(sol[off_z + seq_len(n_z)], nrow = M_n, ncol = T_yr,
                  dimnames = list(trades, paste0("t", seq_len(T_yr))))
  s_mat <- sc * matrix(sol[off_s + seq_len(n_s)], nrow = E_n, ncol = T_yr,
                       dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  b_mat <- sc * matrix(sol[off_b + seq_len(n_b)], nrow = E_n, ncol = T_yr,
                       dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  
  xz_mat      <- x_mat * z_mat[m_of_i, , drop = FALSE]
  max_rlt_err <- if (lp_only) NA_real_ else max(abs(w_mat - xz_mat))
  
  if (!lp_only) {
    x_mat <- round(x_mat)
    w_mat <- round(w_mat)
    y_mat <- round(y_mat)
    z_mat <- round(z_mat)
  }
  
  gross_capex_mat <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  disc_cash_mat   <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  mob_mat         <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  wc_overrun_m    <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  rob_slack_mat   <- matrix(0.0, nrow = E_n, ncol = T_yr, dimnames = list(entity_ids, paste0("t", seq_len(T_yr))))
  ent_obj         <- setNames(numeric(E_n), entity_ids)
  ent_obj_nom     <- setNames(numeric(E_n), entity_ids)
  max_rob_viol    <- 0.0
  max_res_err     <- 0.0
  
  for (e in seq_len(E_n)) {
    ii <- which(e_of_i == e)
    pp <- which(em_df$e_local == e)
    gross_capex_mat[e, ] <- colSums(C_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE])
    disc_cash_mat[e, ]   <- colSums(sweep(C_e[ii, seq_len(T_yr), drop = FALSE], 1, d_of_i[ii], "*") *
                                      w_mat[ii, , drop = FALSE])
    mob_mat[e, ]         <- colSums(F_pt[pp, , drop = FALSE] * y_mat[pp, , drop = FALSE])
    
    nom_e <- sum(ct_e[ii, seq_len(T_yr), drop = FALSE] * x_mat[ii, , drop = FALSE]) -
      sum(disc_pv_mat[ii, , drop = FALSE] * w_mat[ii, , drop = FALSE]) +
      sum(sweep(F_pt[pp, , drop = FALSE], 2, g_st, "*") * y_mat[pp, , drop = FALSE]) +
      sum(g_st * c_b * b_mat[e, ])
    ent_obj_nom[e] <- nom_e
    if (robust_objective) {
      net_hat_e  <- C_hat_e[ii, seq_len(T_yr), drop = FALSE] *
        (x_mat[ii, , drop = FALSE] - sweep(w_mat[ii, , drop = FALSE], 1, d_of_i[ii], "*"))
      ent_obj[e] <- nom_e + calc_wc_overrun(rowSums(sweep(net_hat_e, 2, g_st, "*")), Gamma_vec[e])$omega
    } else {
      ent_obj[e] <- nom_e
    }
    
    s_prev <- ent$s0[e]
    for (tau in seq_len(T_yr)) {
      net_spend_tau <- gross_capex_mat[e, tau] - disc_cash_mat[e, tau]
      s_chk         <- R * (s_prev + B_sub[e, tau] - net_spend_tau - mob_mat[e, tau] + b_mat[e, tau])
      max_res_err   <- max(max_res_err, abs(s_chk - s_mat[e, tau]))
      s_prev        <- s_mat[e, tau]
      
      net_hat_tau <- C_hat_e[ii, seq_len(tau), drop = FALSE] *
        (x_mat[ii, seq_len(tau), drop = FALSE] -
           sweep(w_mat[ii, seq_len(tau), drop = FALSE], 1, d_of_i[ii], "*"))
      wt_sys <- rowSums(sweep(net_hat_tau, 2, R^(tau + 1L - seq_len(tau)), "*"))
      om_tau <- calc_wc_overrun(wt_sys, Gamma_vec[e])$omega
      wc_overrun_m[e, tau]  <- om_tau
      slack_tau             <- s_mat[e, tau] - om_tau - R * ent$S_min[e]
      rob_slack_mat[e, tau] <- slack_tau
      max_rob_viol          <- max(max_rob_viol, max(0.0, -slack_tau))
    }
  }
  
  no_arb_ok      <- all(!(b_mat > 1e-4 & rob_slack_mat > 1e-2))
  no_harm_ok     <- if (!is.null(solo_objs)) all(ent_obj <= solo_objs + 1e-2) else NA
  mip_gap        <- if (!is.null(res$info$mip_gap)) as.numeric(res$info$mip_gap) else NA_real_
  mip_dual_bound <- if (!is.null(res$info$mip_dual_bound)) sc * as.numeric(res$info$mip_dual_bound) else NA_real_
  
  list(
    status          = res$status_message,
    obj_milp        = sc * res$objective_value,
    entity_objs     = ent_obj,
    entity_obj_nom  = ent_obj_nom,
    solo_objs       = solo_objs,
    Gamma_vec       = Gamma_vec,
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
    wc_overrun_mat  = wc_overrun_m,
    rob_slack_mat   = rob_slack_mat,
    max_rlt_err     = max_rlt_err,
    max_res_err     = max_res_err,
    max_rob_viol    = max_rob_viol,
    no_arb_ok       = no_arb_ok,
    no_harm_ok      = no_harm_ok,
    solve_ms        = solve_ms,
    all_disc_objs   = all_disc_objs,
    mip_gap         = mip_gap,
    mip_dual_bound  = mip_dual_bound,
    n_pruned_x      = length(prune_xt),
    n_q_vars        = n_q,
    n_box_cells     = sum(box_et)
  )
}