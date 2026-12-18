library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

res_m0 <- readRDS("data/processed/model0_va_results.rds")
bench  <- readRDS("data/processed/model0_heuristics_benchmark.rds")

inst <- res_m0$instance
sc   <- bench$policy_scorecard
bc   <- bench$bench_campus

dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)

theme_or <- theme_minimal(base_size = 11) +
  theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title            = element_text(face = "bold", color = "#102a43", size = 13),
    plot.subtitle         = element_text(color = "#486581", size = 10, margin = margin(b = 10)),
    plot.caption          = element_text(color = "#627d98", size = 8.5, hjust = 0),
    panel.grid.minor      = element_blank(),
    legend.position       = "top",
    legend.title          = element_blank()
  )

# ------------------------------------------------------------------
# FIGURE 4: Value-Bridge Waterfall (Wrapped Caption, Plain Labels)
# ------------------------------------------------------------------
s_wf   <- sum(bc$wf_save_M)
s_sg   <- sum(bc$sg_save_M)
s_sgb  <- sum(bc$sgb_save_M)
s_milp <- sum(bc$milp_save_M)

step_levels <- c(
  "Compliance-Only\n(Baseline)",
  "+ Age-Driven\n(Worst-First)",
  "+ ROI Screen\n(Smart Greedy)",
  "+ Immediate Bridge\n(SG + Bridge)",
  "Model 0 (MILP)\n(100% Optimal)"
)

wf_rects <- tibble(
  x_id = c(1, 2, 3, 4, 5, 5),
  ymin = c(0,    0,    s_wf, s_sg,  0,     s_sgb),
  ymax = c(0.6,  s_wf, s_sg, s_sgb, s_sgb, s_milp),
  kind = c("anchor", "heur", "heur", "bridge", "base_total", "milp_crown")
)

wf_labels <- tibble(
  x_id    = 1:5,
  y_top   = c(0.6, s_wf, s_sg, s_sgb, s_milp),
  top_lbl = c(
    "$0.0M\n(0%)",
    sprintf("+$%.1fM\n(%.0f%%)", s_wf, 100 * s_wf / s_milp),
    sprintf("+$%.1fM\n(%.0f%%)", s_sg - s_wf, 100 * s_sg / s_milp),
    sprintf("+$%.1fM\n(%.0f%%)", s_sgb - s_sg, 100 * s_sgb / s_milp),
    sprintf("$%.1fM\n(100%%)", s_milp)
  )
)

connectors <- tibble(
  x    = c(1.32, 2.32, 3.32, 4.32),
  xend = c(1.68, 2.68, 3.68, 4.68),
  y    = c(0, s_wf, s_sg, s_sgb)
)

p_fig4_bridge <- ggplot() +
  geom_segment(
    data = connectors,
    aes(x = x, xend = xend, y = y, yend = y),
    linetype = "dashed", color = "#829ab1", linewidth = 0.55
  ) +
  geom_rect(
    data = wf_rects,
    aes(xmin = x_id - 0.32, xmax = x_id + 0.32, ymin = ymin, ymax = ymax, fill = kind)
  ) +
  geom_text(
    data = wf_labels,
    aes(x = x_id, y = y_top + 1.4, label = top_lbl),
    vjust = 0, size = 3.25, fontface = "bold", color = "#102a43", lineheight = 0.95
  ) +
  annotate(
    "text",
    x = 5, y = (s_sgb + s_milp) / 2,
    label = sprintf("+$%.1fM", s_milp - s_sgb),
    size = 3.05, fontface = "bold", color = "white"
  ) +
  annotate(
    "text",
    x = 5, y = s_sgb / 2,
    label = "Heuristic\nbase\n($58.9M)",
    size = 2.9, color = "#d9e2ec", lineheight = 1.05
  ) +
  scale_fill_manual(
    values = c(
      "anchor"     = "#bcccdc",
      "heur"       = "#82b8ee",
      "bridge"     = "#e69f54",
      "base_total" = "#102a43",
      "milp_crown" = "#2780e3"
    ),
    guide = "none"
  ) +
  scale_x_continuous(breaks = 1:5, labels = step_levels) +
  scale_y_continuous(
    labels = label_dollar(suffix = "M"),
    limits = c(0, 77),
    breaks = seq(0, 70, by = 10)
  ) +
  labs(
    title    = "Decomposing the $65.8M Value Bridge: From Reactive Compliance to Exact MILP",
    subtitle = "Incremental 5-year savings added as scheduling rules progress from reactive compliance to multi-year optimization",
    x        = NULL,
    y        = "Net Discounted Lifecycle Savings ($ Millions)",
    caption  = "Evaluated across all 24 VA Northeast campuses (320 buildings, 1,108 systems).\nEvery strategy faces each campus's own ring-fenced reserves, mandatory deadlines, and accounting rules."
  ) +
  theme_or +
  theme(panel.grid.major.x = element_blank())

# ------------------------------------------------------------------
# FIGURE 5: Diverging Cost Trade-Off Relative to Compliance-Only
# ------------------------------------------------------------------
compute_portfolio_cost_breakdown <- function(inst, sols, policy_label, is_milp = FALSE) {
  eids    <- inst$entities$entity_id
  T_yr    <- as.integer(inst$params$T_years)
  c_b     <- inst$params$c_b
  g_start <- inst$coeffs$gamma_start
  g_T     <- inst$coeffs$gamma_end[T_yr]
  
  opex_tot    <- 0
  net_cap_tot <- 0
  emerg_tot   <- 0
  check_tot   <- 0
  
  for (id in eids) {
    sol    <- sols[[id]]
    i_keep <- which(inst$systems$entity_id == id)
    x_mat  <- sol$x_mat
    b_vec  <- if (is_milp) as.numeric(sol$b_mat[1, ]) else as.numeric(sol$b_vec)
    obj    <- if (is_milp) sol$obj_milp else sol$obj
    
    V_init_e <- inst$C_mat[i_keep, 1L] *
      pmax(0, 1 - inst$systems$a0[i_keep] / inst$systems$life_yr[i_keep])
    
    opex_e <- sum(inst$coeffs$O_never[i_keep] -
                    rowSums(inst$coeffs$dO[i_keep, , drop = FALSE] * x_mat))
    
    capex_pv_e <- sum(sweep(inst$C_mat[i_keep, seq_len(T_yr), drop = FALSE],
                            2, g_start, "*") * x_mat)
    salv_pv_e  <- g_T * sum(inst$coeffs$V_never[i_keep] +
                              rowSums(inst$coeffs$dV[i_keep, , drop = FALSE] * x_mat))
    net_cap_e  <- sum(V_init_e) + capex_pv_e - salv_pv_e
    emerg_e    <- sum(g_start * c_b * b_vec)
    
    opex_tot    <- opex_tot + opex_e
    net_cap_tot <- net_cap_tot + net_cap_e
    emerg_tot   <- emerg_tot + emerg_e
    check_tot   <- check_tot + sum(inst$coeffs$K0[i_keep]) + obj
  }
  
  total_cost <- opex_tot + net_cap_tot + emerg_tot
  stopifnot(abs(total_cost - check_tot) < 1e-4)
  
  tibble(
    Policy      = policy_label,
    OpEx_M      = opex_tot / 1e6,
    NetCap_M    = net_cap_tot / 1e6,
    EmergPen_M  = emerg_tot / 1e6,
    TotalCost_M = total_cost / 1e6
  )
}

policy_levels <- c(
  "Compliance-Only",
  "Worst-First\n(Age >= 90%)",
  "Smart Greedy\n(Year-by-Year)",
  "Smart Greedy\n+ Bridge",
  "Model 0\n(Exact MILP)"
)

cost_tbl <- bind_rows(
  compute_portfolio_cost_breakdown(inst, res_m0$comp_sols, policy_levels[1]),
  compute_portfolio_cost_breakdown(inst, bench$wf_sols,    policy_levels[2]),
  compute_portfolio_cost_breakdown(inst, bench$sg_sols,    policy_levels[3]),
  compute_portfolio_cost_breakdown(inst, bench$sgb_sols,   policy_levels[4]),
  compute_portfolio_cost_breakdown(inst, res_m0$milp_sols, policy_levels[5], is_milp = TRUE)
)

base_row <- cost_tbl[1, ]

# Express proactive strategies as savings (+) vs added cost (-) relative to Compliance-Only
tradeoff_tbl <- cost_tbl[-1, ] |>
  mutate(
    Policy         = factor(Policy, levels = policy_levels[-1]),
    RepairSave_M   = base_row$OpEx_M - OpEx_M,          # positive (+)
    AddedNetCap_M  = -(NetCap_M - base_row$NetCap_M),   # negative (-)
    AddedEmerg_M   = -(EmergPen_M - base_row$EmergPen_M), # negative (-)
    NetSavings_M   = base_row$TotalCost_M - TotalCost_M, # exact net (+)
    NegBottom_M    = AddedNetCap_M + AddedEmerg_M
  )

tradeoff_neg <- tradeoff_tbl |>
  select(Policy, AddedNetCap_M, AddedEmerg_M) |>
  pivot_longer(-Policy, names_to = "component", values_to = "val_M") |>
  mutate(
    component = factor(
      component,
      levels = c("AddedNetCap_M", "AddedEmerg_M"),
      labels = c("Added Net Capital Cost (Depr. & Carry)", "Added Emergency Call Penalties")
    )
  )

tradeoff_pos <- tradeoff_tbl |>
  transmute(
    Policy,
    component = factor(
      "Avoided Reactive Maintenance (OpEx Savings)",
      levels = c(
        "Avoided Reactive Maintenance (OpEx Savings)",
        "Added Net Capital Cost (Depr. & Carry)",
        "Added Emergency Call Penalties"
      )
    ),
    val_M = RepairSave_M
  )

p_fig5_tradeoff <- ggplot() +
  # Positive bars: avoided reactive repairs
  geom_col(
    data = tradeoff_pos,
    aes(x = Policy, y = val_M, fill = component),
    width = 0.56
  ) +
  # Negative stacked bars: added net capital (near 0) + added emergency penalties (bottom)
  geom_col(
    data = tradeoff_neg,
    aes(x = Policy, y = val_M, fill = component),
    width = 0.56, position = position_stack(reverse = TRUE)
  ) +
  geom_hline(yintercept = 0, color = "#102a43", linewidth = 0.75) +
  # Top label: gross avoided repair savings
  geom_text(
    data = tradeoff_tbl,
    aes(x = Policy, y = RepairSave_M + 8, label = sprintf("+$%.0fM", RepairSave_M)),
    vjust = 0, size = 3.2, fontface = "bold", color = "#1f7a4c"
  ) +
  # Inside blue bar: added net capital cost
  geom_text(
    data = tradeoff_tbl,
    aes(x = Policy, y = AddedNetCap_M / 2, label = sprintf("-$%.0fM", abs(AddedNetCap_M))),
    size = 3.1, fontface = "bold", color = "white"
  ) +
  # Below bottom of negative stack: added emergency call penalty
  geom_text(
    data = tradeoff_tbl,
    aes(x = Policy, y = NegBottom_M - 8, label = sprintf("-$%.1fM pen.", abs(AddedEmerg_M))),
    vjust = 1, size = 3.0, fontface = "bold", color = "#c0392b"
  ) +
  # Net savings badge (white pill with navy border) positioned at exact net height
  geom_label(
    data = tradeoff_tbl,
    aes(
      x     = Policy,
      y     = NetSavings_M,
      label = sprintf("Net: +$%.1fM", NetSavings_M),
      fill  = NULL
    ),
    fill = "white", color = "#102a43", fontface = "bold", size = 3.05,
    linewidth = 0.45, label.padding = unit(0.24, "lines")
  ) +
  scale_fill_manual(
    values = c(
      "Avoided Reactive Maintenance (OpEx Savings)" = "#2d936c",
      "Added Net Capital Cost (Depr. & Carry)"      = "#2780e3",
      "Added Emergency Call Penalties"              = "#d9534f"
    ),
    breaks = c(
      "Avoided Reactive Maintenance (OpEx Savings)",
      "Added Net Capital Cost (Depr. & Carry)",
      "Added Emergency Call Penalties"
    )
  ) +
  scale_y_continuous(
    labels = \(x) ifelse(x > 0, sprintf("+$%dM", x), ifelse(x < 0, sprintf("-$%dM", abs(x)), "$0M")),
    limits = c(-215, 275),
    breaks = seq(-200, 250, by = 50)
  ) +
  labs(
    title    = "How Each Strategy Earns Its Savings Relative to Compliance-Only ($3,130M)",
    subtitle = "Avoided repair bills (+) offset by added net capital consumption and emergency call penalties (-); white badges mark net 5-year savings",
    x        = NULL,
    y        = "5-Year Discounted Cost Impact vs. Compliance-Only ($ Millions)",
    caption  = "Smart Greedy + Bridge chases $235M in repair savings but incurs $19.6M in extra borrowing penalties;\nModel 0 captures $217M in repair savings while holding added penalties to $8.0M for the highest net gain (+$65.8M)."
  ) +
  theme_or +
  theme(panel.grid.major.x = element_blank())

# ------------------------------------------------------------------
# FIGURE 6: Value Left on the Table (Cleaned Plain-English Wording)
# ------------------------------------------------------------------
regret_df <- bc |>
  mutate(
    wf_regret_M   = milp_save_M - wf_save_M,
    sg_regret_M   = milp_save_M - sg_save_M,
    sgb_regret_M  = milp_save_M - sgb_save_M,
    best_gr_reg_M = pmin(sg_regret_M, sgb_regret_M),
    max_reg_M     = pmax(wf_regret_M, sg_regret_M, sgb_regret_M)
  ) |>
  filter(pmax(sg_regret_M, sgb_regret_M) >= 0.10) |>
  arrange(desc(sg_regret_M), desc(sgb_regret_M)) |>
  mutate(
    label   = factor(label, levels = rev(label)),
    tag_lbl = sprintf("SG: -$%.1fM | SGB: -$%.1fM", sg_regret_M, sgb_regret_M)
  )

regret_pts <- regret_df |>
  mutate(milp_regret_M = 0) |>
  select(label, milp_regret_M, sg_regret_M, sgb_regret_M, wf_regret_M) |>
  pivot_longer(ends_with("_regret_M"), names_to = "policy", values_to = "regret_M") |>
  mutate(
    policy = factor(
      policy,
      levels = c("milp_regret_M", "sg_regret_M", "sgb_regret_M", "wf_regret_M"),
      labels = c("Model 0 (Optimal = $0)", "Smart Greedy", "Smart Greedy + Bridge", "Worst-First")
    )
  )

max_reg_x <- max(regret_df$max_reg_M)
label_x   <- ceiling(max_reg_x) + 0.35

p_fig6_regret <- ggplot() +
  geom_vline(xintercept = 0, color = "#102a43", linewidth = 0.85) +
  geom_segment(
    data = regret_df,
    aes(x = 0, xend = max_reg_M, y = label, yend = label),
    color = "#d9e2ec", linewidth = 1.6
  ) +
  geom_segment(
    data = regret_df,
    aes(x = 0, xend = best_gr_reg_M, y = label, yend = label),
    color = "#2780e3", linewidth = 2.4
  ) +
  geom_point(
    data = regret_pts,
    aes(x = regret_M, y = label, color = policy, shape = policy),
    size = 3.4, stroke = 1.0
  ) +
  geom_text(
    data = regret_df,
    aes(x = label_x, y = label, label = tag_lbl),
    hjust = 0, size = 2.9, fontface = "bold", color = "#334e68"
  ) +
  scale_color_manual(values = c(
    "Model 0 (Optimal = $0)" = "#102a43",
    "Smart Greedy"           = "#62b0e8",
    "Smart Greedy + Bridge"  = "#e69f54",
    "Worst-First"            = "#d9534f"
  )) +
  scale_shape_manual(values = c(
    "Model 0 (Optimal = $0)" = 17,
    "Smart Greedy"           = 16,
    "Smart Greedy + Bridge"  = 18,
    "Worst-First"            = 15
  )) +
  scale_x_continuous(
    labels = label_dollar(suffix = "M"),
    breaks = seq(0, ceiling(max_reg_x), by = 1),
    limits = c(-0.25, label_x + 2.8)
  ) +
  labs(
    title    = "Value Left on the Table: Forfeited 5-Year Savings Relative to Model 0",
    subtitle = "Campuses where single-year rules forfeit >= $0.1M; bold blue bar marks the remaining gap vs. the best single-year rule",
    x        = "Forfeited 5-Year Lifecycle Savings vs. Model 0 Optimal ($ Millions)",
    y        = NULL,
    caption  = "Closer to $0 is better. Orange diamonds to the right of light-blue circles (Bedford, James J. Peters) reflect premature Year-1 borrowing\nfor projects that Year 2's reserve deposit would have funded penalty-free."
  ) +
  theme_or +
  theme(panel.grid.major.y = element_blank())

# Display and export high-res PNGs
print(p_fig4_bridge)
print(p_fig5_tradeoff)
print(p_fig6_regret)

ggsave("docs/figures/fig_m0_04_value_bridge.png",   p_fig4_bridge,   width = 9.5, height = 5.1, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m0_05_cost_tradeoff.png",  p_fig5_tradeoff, width = 9.6, height = 5.6, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m0_06_regret_plot.png",    p_fig6_regret,   width = 10.2, height = 5.4, dpi = 300, bg = "white")

cat("\nSaved 3 revised benchmark figures to docs/figures/\n")