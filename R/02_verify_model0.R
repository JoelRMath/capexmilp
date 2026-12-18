source("R/model0_core.R")

assert_near <- function(actual, expected, tol = 1e-8, label = "") {
  err <- max(abs(actual - expected))
  if (err > tol) {
    stop(sprintf("FAIL [%s]: max abs diff = %.3e (tol = %.1e)", label, err, tol))
  }
  cat(sprintf("PASS [%s] (max err = %.2e)\n", label, err))
}

cat("==========================================================\n")
cat("Progressive Analytical Verification of Model 0\n")
cat("==========================================================\n\n")

# ------------------------------------------------------------------
# TEST 1: Single system — truncation-bias check & NPV tipping point
# ------------------------------------------------------------------
# Case 1A: Zero OpEx, r_d = esc = 0.05, a0 = L = 20, C0 = 100, T = 3
# Analytical identity: c_tilde[1, t] == C0 * (T - t + 1) / L = (15, 10, 5)
params_1 <- list(T_years = 3L, r_d = 0.05, r_s = 0.02, c_b = 0.20)
ent_1    <- tibble(entity_id = "E1", s0 = 500, S_min = 50)
sys_1    <- tibble(sys_id = "S1", entity_id = "E1", life_yr = 20, a0 = 20, t_bar = NA_integer_)
C_1      <- matrix(100 * (1.05)^(0:3), nrow = 1)
B_1      <- matrix(c(50, 50, 50), nrow = 1)

inst_1a <- make_model0_instance(ent_1, sys_1, C_1, B_1,
                                c_op_fun = \(i, t, a) rep(0, length(t)),
                                params = params_1)
assert_near(as.numeric(inst_1a$coeffs$c_tilde), c(15, 10, 5), label = "Test 1A: Zero truncation bias identity")

res_1a <- solve_model0(inst_1a)
assert_near(as.numeric(res_1a$x_mat), c(0, 0, 0), label = "Test 1A: Zero-OpEx system not replaced")
assert_near(res_1a$max_bal_err, 0, label = "Test 1A: Reserve balance exact")

# Case 1B: Escalating repair bill ($25/yr if age >= 20, $0 if new) -> strictly NPV-positive in Year 1
# Avoided OpEx in Year 1 = 25*(1/1.05 + 1/1.05^2 + 1/1.05^3) = 68.0812 > 15 -> replace in Year 1
inst_1b <- make_model0_instance(ent_1, sys_1, C_1, B_1,
                                c_op_fun = \(i, t, a) ifelse(a >= 20, 25, 0),
                                params = params_1)
res_1b <- solve_model0(inst_1b)
expected_ct_1b <- 15 - 25 * sum(1.05^(-(1:3)))
assert_near(inst_1b$coeffs$c_tilde[1, 1], expected_ct_1b, label = "Test 1B: Hand-checked c_tilde[1,1]")
assert_near(as.numeric(res_1b$x_mat), c(1, 0, 0), label = "Test 1B: Immediate Year-1 replacement")
assert_near(as.numeric(res_1b$b_mat), c(0, 0, 0), label = "Test 1B: Zero emergency calls")

# ------------------------------------------------------------------
# TEST 2: 2 systems under capital rationing — prioritize urgent asset
# ------------------------------------------------------------------
# Both cost $100; starting headroom = s0 + B1 - S_min = 70 + 50 - 20 = 100 (fits 1 in Yr 1).
# Yr 2 headroom after Yr 1 spend = 1.02*20 + 100 - 20 = 100.4 (fits 2nd in Yr 2).
# Sys A has $35/yr old repair cost; Sys B has $20/yr -> Sys A must go Year 1, Sys B Year 2.
ent_2 <- tibble(entity_id = "E1", s0 = 70, S_min = 20)
sys_2 <- tibble(
  sys_id    = c("A_urgent", "B_moderate"),
  entity_id = c("E1", "E1"),
  life_yr   = c(20, 20),
  a0        = c(20, 20),
  t_bar     = c(NA_integer_, NA_integer_)
)
C_2 <- rbind(rep(100, 4), rep(100, 4))
B_2 <- matrix(c(50, 100, 50), nrow = 1)
op_2 <- function(i, t, a) {
  rate <- if (i == 1L) 35 else 20
  ifelse(a >= 20, rate, 0)
}
inst_2 <- make_model0_instance(ent_2, sys_2, C_2, B_2, c_op_fun = op_2, params = params_1)
res_2  <- solve_model0(inst_2)
assert_near(res_2$x_mat["A_urgent", ],   c(1, 0, 0), label = "Test 2: Urgent system scheduled Yr 1")
assert_near(res_2$x_mat["B_moderate", ], c(0, 1, 0), label = "Test 2: Moderate system deferred to Yr 2")
assert_near(as.numeric(res_2$b_mat),     c(0, 0, 0), label = "Test 2: Rationing avoids emergency call")

# ------------------------------------------------------------------
# TEST 3: Mandatory deadline (t_bar = 2), post-spending interest & no-arbitrage
# ------------------------------------------------------------------
# s0 = 30, S_min = 20, B = (30, 30, 30), C = 100 flat, r_s = 0.02, c_op = 0, t_bar = 2.
# Hand solution: wait until Yr 2 -> s1 = 1.02*(30 + 30) = 61.2,
# Yr 2 shortfall = 100 - (61.2 + 30 - 20) = 28.8 -> b2 = 28.8, s2 = 1.02*20 = 20.4.
ent_3 <- tibble(entity_id = "E_tight", s0 = 30, S_min = 20)
sys_3 <- tibble(sys_id = "Crit1", entity_id = "E_tight", life_yr = 20, a0 = 20, t_bar = 2L)
C_3   <- matrix(rep(100, 4), nrow = 1)
B_3   <- matrix(c(30, 30, 30), nrow = 1)

inst_3 <- make_model0_instance(ent_3, sys_3, C_3, B_3,
                               c_op_fun = \(i, t, a) rep(0, length(t)),
                               params = params_1)
res_3 <- solve_model0(inst_3)
assert_near(as.numeric(res_3$x_mat), c(0, 1, 0),          label = "Test 3: Mandatory system replaced at t_bar = 2")
assert_near(as.numeric(res_3$s_mat), c(61.2, 20.4, 51.408), label = "Test 3: Exact post-spending reserve trajectory")
assert_near(as.numeric(res_3$b_mat), c(0, 28.8, 0),       label = "Test 3: Exact minimum emergency call b2 = 28.8")
stopifnot(res_3$no_arb_ok)
cat("PASS [Test 3: No-arbitrage complementarity verified]\n")

# ------------------------------------------------------------------
# TEST 4: 2 Entities — strict ring-fencing & exact decoupling
# ------------------------------------------------------------------
# Entity A has $500 idle cash; Entity B is identical to Test 3 (needs $28.8 call in Yr 2).
ent_4 <- tibble(entity_id = c("E_rich", "E_tight"), s0 = c(500, 30), S_min = c(50, 20))
sys_4 <- tibble(
  sys_id    = c("Rich_old", "Rich_new", "Tight_crit"),
  entity_id = c("E_rich",   "E_rich",   "E_tight"),
  life_yr   = c(20, 20, 20),
  a0        = c(20, 2,  20),
  t_bar     = c(NA_integer_, NA_integer_, 2L)
)
C_4 <- rbind(rep(100, 4), rep(100, 4), rep(100, 4))
B_4 <- rbind(c(50, 50, 50), c(30, 30, 30))
op_4 <- function(i, t, a) {
  if (i == 1L) ifelse(a >= 20, 25, 0) else rep(0, length(t))
}
inst_4 <- make_model0_instance(ent_4, sys_4, C_4, B_4, c_op_fun = op_4, params = params_1)

res_4_joint <- solve_model0(inst_4)
res_4_rich  <- solve_model0(inst_4, entity_ids = "E_rich")
res_4_tight <- solve_model0(inst_4, entity_ids = "E_tight")

assert_near(res_4_joint$b_mat["E_tight", ], c(0, 28.8, 0),
            label = "Test 4: Ring-fencing prevents rich entity bailing out tight entity")
assert_near(res_4_joint$obj_milp, res_4_rich$obj_milp + res_4_tight$obj_milp,
            label = "Test 4: Joint objective == sum of independent entity objectives")
assert_near(res_4_joint$x_mat, rbind(res_4_rich$x_mat, res_4_tight$x_mat),
            label = "Test 4: Joint x* matches stacked solo solutions identically")

# ------------------------------------------------------------------
# TEST 5: Knapsack packing beats BOTH greedy NPV and greedy PI
# ------------------------------------------------------------------
# T = 1, Budget = 100, c_b = 0.50 (prohibitive).
# Sys 1: C = 60, NPV savings = 21 (PI = 0.35 — wins BOTH greedy rankings)
# Sys 2: C = 50, NPV savings = 16 (PI = 0.32)
# Sys 3: C = 50, NPV savings = 16 (PI = 0.32)
# Greedy -> {1} (savings = 21). MILP -> {2, 3} (savings = 32). LP -> (1, 0.8, 0) (savings = 33.8).
params_5 <- list(T_years = 1L, r_d = 0.05, r_s = 0.00, c_b = 0.50)
ent_5    <- tibble(entity_id = "E1", s0 = 100, S_min = 0)
sys_5    <- tibble(sys_id = c("K1", "K2", "K3"), entity_id = "E1",
                   life_yr = c(20, 20, 20), a0 = c(20, 20, 20), t_bar = NA_integer_)
C_5      <- cbind(c(60, 50, 50), c(60, 50, 50))
B_5      <- matrix(0, nrow = 1, ncol = 1)
op_5     <- function(i, t, a) {
  old_bill <- c(28.05, 21.80, 21.80)[i]
  ifelse(a >= 20, old_bill, 0)
}
inst_5 <- make_model0_instance(ent_5, sys_5, C_5, B_5, c_op_fun = op_5, params = params_5)
res_5  <- solve_model0(inst_5)

assert_near(as.numeric(inst_5$coeffs$c_tilde), c(-21, -16, -16), label = "Test 5: Exact knapsack NPV weights")
assert_near(as.numeric(res_5$x_mat),           c(0, 1, 1),       label = "Test 5: MILP beats greedy NPV & greedy PI")
assert_near(res_5$obj_milp,                    -32.0,            label = "Test 5: Exact MILP optimum (-32.0)")
assert_near(res_5$obj_lp,                      -33.8,            label = "Test 5: Exact LP relaxation optimum (-33.8)")

cat("\nALL 5 VERIFICATION SUITES PASSED.\n")