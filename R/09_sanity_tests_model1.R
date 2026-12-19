library(dplyr)

source("R/model0_core.R")
source("R/model1_core.R")

#' Build a minimal, exact Model 0 instance for analytical unit tests
make_toy_instance <- function(entities, systems, B_mat, C_mat, c_tilde,
                              r_d = 0.05, r_s = 0.02, c_b = 0.15) {
  T_yr <- ncol(c_tilde)
  g_st <- (1 + r_d)^(-(seq_len(T_yr) - 1L))
  g_en <- (1 + r_d)^(-seq_len(T_yr))
  
  list(
    entities = entities,
    systems  = systems,
    B_mat    = B_mat,
    C_mat    = C_mat,
    params   = list(T_years = T_yr, r_d = r_d, r_s = r_s, c_b = c_b, esc_rate = 0),
    coeffs   = list(
      c_tilde     = c_tilde,
      gamma_start = g_st,
      gamma_end   = g_en
    )
  )
}

cat("=================================================================\n")
cat("Model 1a & 1b Sanity Test Suite (Diff vs. Model 0)\n")
cat("=================================================================\n\n")

# ------------------------------------------------------------------
# TEST 1: Exact Zero-Friction Reduction (Model 1a -> 0; Model 1b -> 1a)
# ------------------------------------------------------------------
ent1 <- tibble(entity_id = c("E1", "E2"), s0 = c(800, 1500), S_min = c(100, 100))
sys1 <- tibble(
  sys_id = paste0("S", 1:4),
  entity_id = c("E1", "E1", "E2", "E2"),
  trade     = c("HVAC", "Roof", "HVAC", "Roof"),
  a0        = c(15, 20, 14, 18),
  life_yr   = c(20, 25, 20, 25),
  t_bar     = c(1L, NA_integer_, NA_integer_, NA_integer_)
)
B1 <- matrix(c(200, 200, 200,
               400, 400, 400), nrow = 2, byrow = TRUE)
C1 <- matrix(c(1000, 1030, 1060,
               500,  515,  530,
               700,  721,  742,
               600,  618,  636), nrow = 4, byrow = TRUE)
ct1 <- matrix(c( 50,   60,   70,   # Mandatory deadline at t=1 (triggers emergency call on E1)
                 -80,  -90,  -70,
                 -120, -100,  -90,
                 -40,  -60,  -50), nrow = 4, byrow = TRUE)

inst1 <- make_toy_instance(ent1, sys1, B1, C1, ct1)

# 1a: F = 0 must match Model 0 identically
inst1_f0 <- attach_model1_params(inst1, F_base = 0, d_trade = 0, Q_base = 1e9, K_min = 2L, esc_rate = 0)
m0_e1 <- solve_model0(inst1, entity_ids = "E1")
m0_e2 <- solve_model0(inst1, entity_ids = "E2")
m1a_e1 <- solve_model1a(inst1_f0, entity_ids = "E1")
m1a_e2 <- solve_model1a(inst1_f0, entity_ids = "E2")

stopifnot(
  abs(m1a_e1$obj_milp - m0_e1$obj_milp) < 1e-6,
  abs(m1a_e2$obj_milp - m0_e2$obj_milp) < 1e-6,
  max(abs(m1a_e1$x_mat - m0_e1$x_mat)) == 0,
  max(abs(m1a_e2$x_mat - m0_e2$x_mat)) == 0,
  m1a_e1$no_arb_ok && m1a_e2$no_arb_ok
)

# 1b: Positive F with d = 0 -> Model 1b objective must equal sum of Model 1a solo objectives
inst1_d0 <- attach_model1_params(inst1, F_base = c(HVAC = 20, Roof = 15),
                                 d_trade = 0, Q_base = 1000, K_min = 2L, esc_rate = 0)
solo1_d0 <- c(E1 = solve_model1a(inst1_d0, "E1")$obj_milp,
              E2 = solve_model1a(inst1_d0, "E2")$obj_milp)
m1b_d0   <- solve_model1b(inst1_d0, solo_objs = solo1_d0)
stopifnot(abs(m1b_d0$obj_milp - sum(solo1_d0)) < 1e-5, m1b_d0$no_harm_ok, m1b_d0$max_res_err < 1e-5)

# 1c: Positive d with unattainable Q -> z = 0, w = 0, exact match to Model 1a
inst1_qhi <- attach_model1_params(inst1, F_base = c(HVAC = 20, Roof = 15),
                                  d_trade = 0.10, Q_base = 1e9, K_min = 2L, esc_rate = 0)
m1b_qhi <- solve_model1b(inst1_qhi, solo_objs = solo1_d0)
stopifnot(
  abs(m1b_qhi$obj_milp - sum(solo1_d0)) < 1e-5,
  all(m1b_qhi$z_mat == 0),
  all(m1b_qhi$w_mat == 0)
)
cat("[PASS] Test 1: Exact zero-friction reduction (Model 1a -> 0; Model 1b -> 1a).\n")

# ------------------------------------------------------------------
# TEST 2: Model 1a Temporal Batching & Mobilization Cash-Flow Coupling
# ------------------------------------------------------------------
ent2 <- tibble(entity_id = "E1", s0 = 5000, S_min = 0)
sys2 <- tibble(
  sys_id = c("H1", "H2"), entity_id = c("E1", "E1"),
  trade = c("HVAC", "HVAC"), a0 = c(18, 17), life_yr = c(20, 20), t_bar = c(NA_integer_, NA_integer_)
)
B2  <- matrix(c(0, 0), nrow = 1)
C2  <- matrix(c(1000, 1000, 1000, 1000), nrow = 2, byrow = TRUE)
ct2 <- matrix(c(-100,  -90,   # H1 prefers Year 1 by $10
                -90, -100),  # H2 prefers Year 2 by $10
              nrow = 2, byrow = TRUE)
inst2 <- make_toy_instance(ent2, sys2, B2, C2, ct2, r_d = 0.05, r_s = 0.02, c_b = 0.15)

# 2a: Model 0 splits across Year 1 and Year 2 (obj = -200)
m0_2 <- solve_model0(inst2, "E1")
stopifnot(abs(m0_2$obj_milp - (-200)) < 1e-6, all(colSums(m0_2$x_mat) == c(1, 1)))

# 2b: Model 1a with F = 25 batches both into Year 2 (discounted F = 25/1.05 = 23.8095 < 25)
inst2_f <- attach_model1_params(inst2, F_base = c(HVAC = 25), d_trade = 0, Q_base = 1e9, K_min = 2L, esc_rate = 0)
m1a_2   <- solve_model1a(inst2_f, "E1")
exp_obj_2b <- -190 + 25 / 1.05
stopifnot(
  abs(m1a_2$obj_milp - exp_obj_2b) < 1e-6,
  sum(m1a_2$y_mat) == 1,
  all(colSums(m1a_2$x_mat) == c(0, 2)),
  m1a_2$max_res_err < 1e-6
)

# 2c: Mobilization fee pushes tight cash balance into an exact emergency call b_1 = F
ent2c <- tibble(entity_id = "E1", s0 = 1000, S_min = 0)
sys2c <- tibble(sys_id = "H1", entity_id = "E1", trade = "HVAC", a0 = 18, life_yr = 20, t_bar = NA_integer_)
B2c   <- matrix(c(0, 0), nrow = 1)
C2c   <- matrix(c(1000, 1000), nrow = 1)
ct2c  <- matrix(c(-300, -100), nrow = 1)
inst2c <- make_toy_instance(ent2c, sys2c, B2c, C2c, ct2c, r_d = 0.05, r_s = 0.02, c_b = 0.15) |>
  attach_model1_params(F_base = c(HVAC = 50), d_trade = 0, Q_base = 1e9, K_min = 2L, esc_rate = 0)

m1a_2c <- solve_model1a(inst2c, "E1")
exp_obj_2c <- -300 + 50 + 0.15 * 50  # -242.50
stopifnot(
  abs(m1a_2c$b_mat[1, 1] - 50) < 1e-6,
  abs(m1a_2c$obj_milp - exp_obj_2c) < 1e-6,
  m1a_2c$max_res_err < 1e-6,
  m1a_2c$no_arb_ok
)
cat("[PASS] Test 2: Model 1a temporal batching (2->1 visit) & mobilization cash-flow emergency call.\n")

# ------------------------------------------------------------------
# TEST 3: Model 1b Volume Threshold Q, K_min Participation & RLT Exactness
# ------------------------------------------------------------------
ent3 <- tibble(entity_id = c("A", "B"), s0 = c(5000, 5000), S_min = c(0, 0))
sys3 <- tibble(
  sys_id = c("HA", "HB"), entity_id = c("A", "B"),
  trade = c("HVAC", "HVAC"), a0 = c(18, 18), life_yr = c(20, 20), t_bar = c(NA_integer_, NA_integer_)
)
B3  <- matrix(0, nrow = 2, ncol = 2)
C3  <- matrix(1000, nrow = 2, ncol = 2)
ct3 <- matrix(c(-100,  -80,   # A prefers Year 1
                -80, -100),  # B prefers Year 2
              nrow = 2, byrow = TRUE)
inst3 <- make_toy_instance(ent3, sys3, B3, C3, ct3)

# 3a: Q = 2500 exceeds combined volume (2000) -> no bundle
inst3a <- attach_model1_params(inst3, F_base = 0, d_trade = 0.06, Q_base = 2500, K_min = 2L, esc_rate = 0)
m1b_3a <- solve_model1b(inst3a)
stopifnot(all(m1b_3a$z_mat == 0), all(m1b_3a$w_mat == 0), abs(m1b_3a$obj_milp - (-200)) < 1e-6)

# 3b: Single mega-campus exceeds Q alone, but K_min = 2 blocks discount
sys3b <- tibble(
  sys_id = c("HA1", "HA2", "HB1"), entity_id = c("A", "A", "B"),
  trade = c("HVAC", "HVAC", "HVAC"), a0 = c(18, 18, 5), life_yr = c(20, 20, 20),
  t_bar = rep(NA_integer_, 3)
)
C3b  <- matrix(c(1500, 1500, 1500, 1500, 1000, 1000), nrow = 3, byrow = TRUE)
ct3b <- matrix(c(-400, -100, -400, -100, +500, +500), nrow = 3, byrow = TRUE)
inst3b <- make_toy_instance(ent3, sys3b, B3, C3b, ct3b) |>
  attach_model1_params(F_base = 0, d_trade = 0.06, Q_base = 2500, K_min = 2L, esc_rate = 0)
m1b_3b <- solve_model1b(inst3b)
stopifnot(
  all(m1b_3b$z_mat == 0),
  all(m1b_3b$w_mat == 0),
  abs(m1b_3b$obj_milp - (-800)) < 1e-6
)

# 3d: Anti-phantom mobilization check even with small F > 0 and No-Harm OFF
inst3d <- make_toy_instance(ent3, sys3b, B3, C3b, ct3b) |>
  attach_model1_params(F_base = 10, d_trade = 0.10, Q_base = 2500, K_min = 2L, esc_rate = 0)
m1b_3d <- solve_model1b(inst3d, enforce_no_harm = FALSE)
stopifnot(all(m1b_3d$z_mat == 0), all(m1b_3d$w_mat == 0), sum(m1b_3d$y_mat) == 1)

# 3c: Active cross-campus bundling (Q = 1800, K_min = 2, d = 6% -> both align in Year 1)
inst3c <- attach_model1_params(inst3, F_base = 0, d_trade = 0.06, Q_base = 1800, K_min = 2L, esc_rate = 0)
m1b_3c <- solve_model1b(inst3c)
# In Year 1: A gets -100 - 60 = -160; B gets -80 - 60 = -140; total = -300 (dividend = +100)
stopifnot(
  m1b_3c$z_mat["HVAC", 1] == 1,
  m1b_3c$z_mat["HVAC", 2] == 0,
  m1b_3c$max_rlt_err < 1e-9,
  abs(m1b_3c$entity_objs["A"] - (-160)) < 1e-6,
  abs(m1b_3c$entity_objs["B"] - (-140)) < 1e-6,
  abs(m1b_3c$obj_milp - (-300)) < 1e-6,
  m1b_3c$no_harm_ok,
  m1b_3c$max_res_err < 1e-6
)
cat("[PASS] Test 3: Model 1b volume Q, participation K_min, cross-campus alignment & RLT exactness.\n")

# ------------------------------------------------------------------
# TEST 4: No-Harm Safeguard & Exact Price of Fairness
# ------------------------------------------------------------------
ent4 <- tibble(entity_id = c("BigA", "SmallB"), s0 = c(5000, 5000), S_min = c(0, 0))
sys4 <- tibble(
  sys_id = c("HA", "HB"), entity_id = c("BigA", "SmallB"),
  trade = c("HVAC", "HVAC"), a0 = c(18, 18), life_yr = c(20, 20), t_bar = c(NA_integer_, NA_integer_)
)
B4  <- matrix(0, nrow = 2, ncol = 2)
C4  <- matrix(c(1000, 1000,
                200,  200), nrow = 2, byrow = TRUE)
ct4 <- matrix(c(-200, -100,   # BigA solo: Yr 1 (-200); Yr-1 10% disc = $100
                -50, -100),  # SmallB solo: Yr 2 (-100); Yr-1 10% disc = $20 < $50 timing loss!
              nrow = 2, byrow = TRUE)
inst4 <- make_toy_instance(ent4, sys4, B4, C4, ct4) |>
  attach_model1_params(F_base = 0, d_trade = 0.10, Q_base = 1100, K_min = 2L, esc_rate = 0)

solo4 <- c(BigA = solve_model1a(inst4, "BigA")$obj_milp,
           SmallB = solve_model1a(inst4, "SmallB")$obj_milp)
stopifnot(abs(solo4["BigA"] - (-200)) < 1e-6, abs(solo4["SmallB"] - (-100)) < 1e-6)

# Without No-Harm: coerces SmallB to Yr 1 (obj = -370, SmallB harmed by $30)
m1b_4_unfair <- solve_model1b(inst4, solo_objs = solo4, enforce_no_harm = FALSE)
stopifnot(
  m1b_4_unfair$z_mat["HVAC", 1] == 1,
  abs(m1b_4_unfair$obj_milp - (-370)) < 1e-6,
  abs(m1b_4_unfair$entity_objs["SmallB"] - (-70)) < 1e-6,
  !m1b_4_unfair$no_harm_ok
)

# With No-Harm: blocks coercive bundle (obj = -300, Price of Fairness = $70)
m1b_4_fair <- solve_model1b(inst4, solo_objs = solo4, enforce_no_harm = TRUE)
price_of_fairness <- m1b_4_fair$obj_milp - m1b_4_unfair$obj_milp
stopifnot(
  all(m1b_4_fair$z_mat == 0),
  abs(m1b_4_fair$obj_milp - (-300)) < 1e-6,
  m1b_4_fair$no_harm_ok,
  abs(price_of_fairness - 70) < 1e-5
)
cat(sprintf("[PASS] Test 4: No-Harm safeguard verified (blocked $30 harm to SmallB; Price of Fairness = $%.2f).\n",
            price_of_fairness))

# ------------------------------------------------------------------
# TEST 5: Strict Ring-Fencing & Discount Cash-Flow Credit Under Bundling
# ------------------------------------------------------------------
ent5 <- tibble(entity_id = c("RichA", "PoorB"), s0 = c(5000, 700), S_min = c(0, 0))
sys5 <- tibble(
  sys_id = c("HA", "HB"), entity_id = c("RichA", "PoorB"),
  trade = c("HVAC", "HVAC"), a0 = c(18, 18), life_yr = c(20, 20), t_bar = c(NA_integer_, NA_integer_)
)
B5  <- matrix(0, nrow = 2, ncol = 2)
C5  <- matrix(1000, nrow = 2, ncol = 2)
ct5 <- matrix(c(-400, -100, -400, -100), nrow = 2, byrow = TRUE)
inst5 <- make_toy_instance(ent5, sys5, B5, C5, ct5, r_d = 0.05, r_s = 0.02, c_b = 0.15) |>
  attach_model1_params(F_base = 0, d_trade = 0.10, Q_base = 1800, K_min = 2L, esc_rate = 0)

solo5_B <- solve_model1a(inst5, "PoorB")
m1b_5   <- solve_model1b(inst5)

# Solo PoorB: spends 1000 with s0=700 -> b=300, obj = -400 + 0.15*300 = -355
# Bundled PoorB: spends 900 with s0=700 -> b=200 (RichA cash never leaks!), obj = -400 - 100 + 0.15*200 = -470
stopifnot(
  abs(solo5_B$b_mat[1, 1] - 300) < 1e-6,
  abs(m1b_5$b_mat["PoorB", 1] - 200) < 1e-6,
  abs(m1b_5$b_mat["RichA", 1] - 0) < 1e-6,
  abs(m1b_5$s_mat["RichA", 1] - 1.02 * (5000 - 900)) < 1e-6,
  abs(m1b_5$entity_objs["PoorB"] - (-470)) < 1e-6,
  m1b_5$max_res_err < 1e-6,
  m1b_5$no_arb_ok
)
cat("[PASS] Test 5: Strict ring-fencing verified (PoorB call dropped $300 -> $200 via own discount; $0 leakage from RichA).\n")

# ------------------------------------------------------------------
# TEST 6: RLT vs. Naive Volume Threshold LP Relaxation Tightness
# ------------------------------------------------------------------
ent6 <- tibble(entity_id = c("E1", "E2", "E3"), s0 = c(5000, 5000, 5000), S_min = c(0, 0, 0))
sys6 <- tibble(
  sys_id = c("S1", "S2", "S3"), entity_id = c("E1", "E2", "E3"),
  trade = c("HVAC", "HVAC", "HVAC"), a0 = c(18, 18, 18), life_yr = c(20, 20, 20),
  t_bar = rep(NA_integer_, 3)
)
B6  <- matrix(0, nrow = 3, ncol = 2)
C6  <- matrix(c(1000, 1000, 1000, 1000, 1000, 1000), nrow = 3, byrow = TRUE)
ct6 <- matrix(c(-100, -90,
                -90, -100,
                40,  40), nrow = 3, byrow = TRUE)  # S3 is mildly NPV-negative unless bundled
inst6 <- make_toy_instance(ent6, sys6, B6, C6, ct6) |>
  attach_model1_params(F_base = 10, d_trade = 0.08, Q_base = 2500, K_min = 3L, esc_rate = 0)

solo6 <- setNames(vapply(ent6$entity_id, \(id) solve_model1a(inst6, id)$obj_milp, numeric(1)), ent6$entity_id)

mip_rlt   <- solve_model1b(inst6, solo_objs = solo6, enforce_no_harm = FALSE, threshold_form = "rlt",   lp_only = FALSE)
mip_naive <- solve_model1b(inst6, solo_objs = solo6, enforce_no_harm = FALSE, threshold_form = "naive", lp_only = FALSE)
lp_rlt    <- solve_model1b(inst6, solo_objs = solo6, enforce_no_harm = FALSE, threshold_form = "rlt",   lp_only = TRUE)
lp_naive  <- solve_model1b(inst6, solo_objs = solo6, enforce_no_harm = FALSE, threshold_form = "naive", lp_only = TRUE)

stopifnot(
  abs(mip_rlt$obj_milp - mip_naive$obj_milp) < 1e-6,
  lp_rlt$obj_milp >= lp_naive$obj_milp - 1e-6,
  mip_rlt$max_rlt_err < 1e-9
)
cat(sprintf("[PASS] Test 6: RLT relaxation verified (LP_RLT = %.2f >= LP_naive = %.2f; exact MIP match = %.2f).\n",
            lp_rlt$obj_milp, lp_naive$obj_milp, mip_rlt$obj_milp))

cat("\nALL 6 MODEL 1 SANITY TESTS PASSED.\n")