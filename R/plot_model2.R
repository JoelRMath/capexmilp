library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(scales)

# Locate the existing figures directory (alongside fig_m1_01_progression.png)
existing_fig <- list.files(".", pattern = "^fig_m1_01_progression\\.png$", recursive = TRUE, full.names = TRUE)
fig_dir <- if (length(existing_fig) > 0L) dirname(existing_fig[1]) else "figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
cat("Writing Model 2 figures to:", fig_dir, "\n")

res_m1    <- readRDS("data/processed/model1_va_results.rds")
cert_m2   <- readRDS("data/processed/model2_eps05_certified.rds")
stress_m2 <- readRDS("data/processed/model2_stress_test.rds")

inst   <- cert_m2$inst2_05
m1b    <- res_m1$m1b_fair
m2b    <- cert_m2$m2b_05_opt
eids   <- as.character(inst$entities$entity_id)
labels <- res_m1$campus_m1$label[match(eids, res_m1$campus_m1$entity_id)]
trades <- inst$m1_params$trades
T_yr   <- as.integer(inst$params$T_years)
tr_i   <- as.character(inst$systems[[inst$m1_params$trade_col]])
C_mat  <- inst$C_mat[, seq_len(T_yr), drop = FALSE]

theme_capex <- theme_minimal(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12.5, color = "#1f2937"),
    plot.subtitle    = element_text(size = 9.5, color = "#4b5563", margin = margin(b = 8)),
    strip.text       = element_text(face = "bold", size = 10.5, color = "#1f2937"),
    strip.background = element_rect(fill = "#f3f4f6", color = NA),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.title     = element_blank()
  )

# -------------------------------------------------------------------------
# Figure M2-1: Procurement Wave Shift (Model 1b 7 Waves vs Model 2b 6 Waves)
# -------------------------------------------------------------------------
build_trade_yr <- function(sol, model_lbl) {
  rows <- list()
  for (m in trades) {
    ii <- which(tr_i == m)
    for (t in seq_len(T_yr)) {
      spend_M <- sum(C_mat[ii, t] * sol$x_mat[ii, t]) / 1e6
      z_on    <- as.integer(sol$z_mat[m, t]) == 1L
      rows[[length(rows) + 1L]] <- tibble(
        trade   = m,
        year    = factor(paste0("Yr ", t), levels = paste0("Yr ", seq_len(T_yr))),
        model   = model_lbl,
        spend_M = spend_M,
        status  = if (z_on) paste0(model_lbl, " (Active Wave)") else paste0(model_lbl, " (Unbundled)")
      )
    }
  }
  bind_rows(rows)
}

wave_df <- bind_rows(
  build_trade_yr(m1b, "Model 1b"),
  build_trade_yr(m2b, "Model 2b")
) |>
  mutate(
    trade  = factor(trade, levels = c("HVAC", "Envelope", "Roof", "Elevator")),
    model  = factor(model, levels = c("Model 1b", "Model 2b")),
    status = factor(status, levels = c(
      "Model 1b (Active Wave)", "Model 1b (Unbundled)",
      "Model 2b (Active Wave)", "Model 2b (Unbundled)"
    ))
  )

q_df <- expand_grid(trade = trades, t = seq_len(T_yr)) |>
  mutate(
    Q_M   = mapply(\(m, t) inst$m1_params$Q_mat[m, t] / 1e6, trade, t),
    trade = factor(trade, levels = c("HVAC", "Envelope", "Roof", "Elevator")),
    year  = factor(paste0("Yr ", t), levels = paste0("Yr ", seq_len(T_yr)))
  )

p_waves <- ggplot(wave_df, aes(x = year, y = spend_M, fill = status, group = model)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, color = "white", linewidth = 0.2) +
  geom_line(data = q_df, aes(x = year, y = Q_M, group = 1),
            inherit.aes = FALSE, linetype = "dashed", color = "#b91c1c", linewidth = 0.7) +
  geom_point(data = q_df, aes(x = year, y = Q_M),
             inherit.aes = FALSE, color = "#b91c1c", size = 1.6) +
  facet_wrap(~ trade, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c(
    "Model 1b (Active Wave)" = "#3b82f6",
    "Model 1b (Unbundled)"   = "#cbd5e1",
    "Model 2b (Active Wave)" = "#0f766e",
    "Model 2b (Unbundled)"   = "#99f6e4"
  )) +
  scale_y_continuous(labels = label_dollar(suffix = "M")) +
  labs(
    title    = "How Cost Robustness Reshapes Regional Procurement Waves",
    subtitle = "Model 1b (7 nominal waves) vs. Model 2b (6 certified robust waves); dashed red line = escalated volume threshold Q[m,t]",
    x = NULL, y = "Annual Gross CapEx ($M)"
  ) +
  theme_capex

ggsave(file.path(fig_dir, "fig_m2_01_waves_shift.png"), p_waves, width = 9.5, height = 5.8, dpi = 300, bg = "white")

# -------------------------------------------------------------------------
# Figure M2-2: Out-of-Sample Stress Test Across Five Shock Regimes
# -------------------------------------------------------------------------
short_labels <- c(
  "1. BS-Extreme (Rademacher +/-20%)"     = "1. BS-Extreme\n(Rademacher +/-20%)",
  "2. BS-Symmetric (Uniform +/-20%)"      = "2. BS-Symmetric\n(Uniform +/-20%)",
  "3. Correlated Trade (rho=0.5, +/-20%)" = "3. Trade-Correlated\n(rho=0.5, +/-20%)",
  "4. Right-Skewed Indep ([-5%, +35%])"   = "4. Right-Skewed\n([-5%, +35%] Indep.)",
  "5. Systemic Crisis (rho=0.6, Skewed)"  = "5. Systemic Crisis\n(rho=0.6, Skewed)"
)

st_long <- stress_m2$stress_summary |>
  mutate(regime_lbl = factor(short_labels[regime], levels = unname(short_labels))) |>
  select(regime_lbl, model, port_breach_pct, cvar95_short_M) |>
  pivot_longer(
    cols      = c(port_breach_pct, cvar95_short_M),
    names_to  = "metric",
    values_to = "val"
  ) |>
  mutate(
    metric = factor(
      metric,
      levels = c("port_breach_pct", "cvar95_short_M"),
      labels = c("Portfolio Breach Probability (%)", "Tail Unplanned Borrowing: CVaR95 ($M)")
    ),
    lbl = ifelse(
      grepl("Probability", metric),
      sprintf("%.1f%%", val),
      sprintf("$%.1fM", val)
    )
  )

p_stress <- ggplot(st_long, aes(x = regime_lbl, y = val, fill = model)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66) +
  geom_text(
    aes(label = lbl),
    position = position_dodge(width = 0.72),
    vjust = -0.35, size = 2.8, fontface = "bold", color = "#1f2937"
  ) +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c(
    "Model 1b (Nominal)" = "#dc2626",
    "Model 2b (Robust)"  = "#0f766e"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    title    = "Out-of-Sample Stress Test: Nominal Model 1b vs. Certified Robust Model 2b",
    subtitle = "10,000 paired Monte Carlo scenarios per regime; myopic emergency recourse on reserve floor breaches",
    x = NULL, y = NULL
  ) +
  theme_capex +
  theme(axis.text.x = element_text(size = 8.2))

ggsave(file.path(fig_dir, "fig_m2_02_stress_regimes.png"), p_stress, width = 10.5, height = 4.9, dpi = 300, bg = "white")

# -------------------------------------------------------------------------
# Figure M2-3: Campus-Level Price of Robustness vs. Crisis Tail-Risk Avoided
# -------------------------------------------------------------------------
r5 <- stress_m2$campus_by_regime[["5. Systemic Crisis (rho=0.6, Skewed)"]]
por_df <- tibble(
  entity_id = eids,
  label     = labels,
  PoR_M     = (m2b$entity_objs[eids] - m1b$entity_objs[eids]) / 1e6
) |>
  left_join(r5 |> select(entity_id, m1b_p95_M, m2b_p95_M, m1b_breach, m2b_breach), by = "entity_id") |>
  mutate(tail_saved_M = m1b_p95_M - m2b_p95_M) |>
  filter(m1b_p95_M >= 2.0 | abs(PoR_M) >= 0.25) |>
  arrange(tail_saved_M) |>
  mutate(label = factor(label, levels = label))

fmt_dollar_m <- function(x) {
  ifelse(
    x < -0.005,
    sprintf("-$%.2fM", abs(x)),
    ifelse(abs(x) < 0.1 & abs(x) >= 0.005, sprintf("$%.2fM", abs(x)), sprintf("$%.1fM", abs(x)))
  )
}

por_long <- por_df |>
  select(label, PoR_M, tail_saved_M) |>
  pivot_longer(cols = c(PoR_M, tail_saved_M), names_to = "series", values_to = "val_M") |>
  mutate(
    series = factor(
      series,
      levels = c("tail_saved_M", "PoR_M"),
      labels = c("Systemic Crisis P95 Shortfall Eliminated ($M)", "PV Price of Robustness Paid ($M)")
    ),
    lbl = fmt_dollar_m(val_M)
  )

p_campus <- ggplot(por_long, aes(x = val_M, y = label, fill = series)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(
    aes(label = lbl),
    position = position_dodge(width = 0.72),
    hjust = -0.12, size = 2.9, color = "#1f2937"
  ) +
  scale_fill_manual(values = c(
    "Systemic Crisis P95 Shortfall Eliminated ($M)" = "#0f766e",
    "PV Price of Robustness Paid ($M)"              = "#d97706"
  )) +
  scale_x_continuous(labels = label_dollar(suffix = "M"), expand = expansion(mult = c(0.02, 0.16))) +
  labs(
    title    = "Insurance Paid vs. Tail Risk Eliminated Across the 10 Most Exposed Campuses",
    subtitle = "PV Price of Robustness (Model 2b - Model 1b) vs. Regime 5 Systemic Crisis P95 shortfall avoided",
    x = "Millions of Dollars ($M)", y = NULL
  ) +
  theme_capex +
  theme(plot.title.position = "plot")

ggsave(file.path(fig_dir, "fig_m2_03_campus_por_risk.png"), p_campus, width = 9.5, height = 5.4, dpi = 300, bg = "white")
cat("Generated all 3 Model 2 figures successfully.\n")