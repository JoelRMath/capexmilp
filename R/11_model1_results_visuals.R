library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

res_m1       <- readRDS("data/processed/model1_va_results.rds")
m1_scorecard <- res_m1$m1_scorecard
ty_compare   <- res_m1$ty_compare
campus_m1    <- res_m1$campus_m1

dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)

theme_or <- theme_minimal(base_size = 11) +
  theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title            = element_text(face = "bold", color = "#102a43", size = 13),
    plot.subtitle         = element_text(color = "#486581", size = 10, margin = margin(b = 10)),
    plot.caption          = element_text(color = "#627d98", size = 8.5, hjust = 0, lineheight = 1.2),
    panel.grid.minor      = element_blank(),
    panel.grid.major.y    = element_line(color = "#e6edf3"),
    legend.position       = "top",
    legend.title          = element_blank(),
    strip.text            = element_text(face = "bold", color = "#102a43", size = 10.5)
  )

# ------------------------------------------------------------------
# FIGURE 1: 3-Column Cumulative Savings Progression (Stacked)
# ------------------------------------------------------------------
s_m0 <- m1_scorecard$Savings_vs_Comp_M[2]
s_1a <- m1_scorecard$Savings_vs_Comp_M[3]
s_1b <- m1_scorecard$Savings_vs_Comp_M[4]
s_un <- m1_scorecard$Savings_vs_Comp_M[5]
d_1a <- s_1a - s_m0
d_1b <- s_1b - s_1a
pof  <- s_un - s_1b

v_m0 <- m1_scorecard$Visits[2];     f_m0 <- m1_scorecard$Mob_Fees_M[2]
v_1a <- m1_scorecard$Visits[3];     f_1a <- m1_scorecard$Mob_Fees_M[3]
disc_1b <- m1_scorecard$Discount_M[4]
em_1a   <- m1_scorecard$Emerg_M[3]; em_1b <- m1_scorecard$Emerg_M[4]

stage_lvls <- c(
  sprintf("Model 0 Plan\n(%d visits | $%.1fM fees)", v_m0, f_m0),
  sprintf("Model 1a: Siloed Batching\n(%d visits | $%.1fM fees)", v_1a, f_1a),
  sprintf("Model 1b: Regional Bundling\n(%d waves | $%.1fM disc.)", sum(ty_compare$z_on), disc_1b)
)

prog_bars <- tibble(
  stage = factor(rep(stage_lvls, times = c(1, 2, 3)), levels = stage_lvls),
  comp  = factor(
    c("Model 0 Baseline",
      "Model 0 Baseline", "Model 1a Batching",
      "Model 0 Baseline", "Model 1a Batching", "Model 1b Coordination"),
    levels = c("Model 0 Baseline", "Model 1a Batching", "Model 1b Coordination")
  ),
  val_M = c(s_m0, s_m0, d_1a, s_m0, d_1a, d_1b)
) |>
  group_by(stage) |>
  mutate(
    ymax = cumsum(val_M),
    ymin = ymax - val_M,
    ymid = (ymin + ymax) / 2,
    seg_lbl = case_when(
      stage == stage_lvls[2] & comp == "Model 1a Batching"     ~ sprintf("+$%.1fM", d_1a),
      stage == stage_lvls[3] & comp == "Model 1b Coordination" ~ sprintf("+$%.1fM", d_1b),
      TRUE ~ ""
    )
  ) |>
  ungroup()

prog_tots <- tibble(
  stage = factor(stage_lvls, levels = stage_lvls),
  tot_M = c(s_m0, s_1a, s_1b),
  lbl   = c(
    sprintf("+$%.1fM\n(%.2f%% red.)", s_m0, m1_scorecard$Cost_Red_Pct[2]),
    sprintf("+$%.1fM\n(%.2f%% red.)", s_1a, m1_scorecard$Cost_Red_Pct[3]),
    sprintf("+$%.1fM\n(%.2f%% red.)", s_1b, m1_scorecard$Cost_Red_Pct[4])
  )
)

p_m1_01 <- ggplot(prog_bars, aes(x = stage, y = val_M, fill = comp)) +
  geom_col(width = 0.56, position = position_stack(reverse = TRUE)) +
  geom_text(
    aes(y = ymid, label = seg_lbl),
    color = "white", fontface = "bold", size = 3.5
  ) +
  geom_text(
    data = prog_tots,
    aes(x = stage, y = tot_M + 2.0, label = lbl),
    inherit.aes = FALSE, vjust = 0, size = 3.5, fontface = "bold",
    color = "#102a43", lineheight = 1.08
  ) +
  annotate(
    "label",
    x = 0.62, y = 84, hjust = 0, vjust = 1,
    label = sprintf(
      "Certified Global Optimum (0.01%% gap)\nPrice of Fairness: $%.2fM  |  Harmed: 0 / 24\nEmergency calls cut by $%.0fM vs. Model 1a",
      pof, em_1a - em_1b
    ),
    size = 3.1, color = "#102a43", fill = "#f4f9f9",
    label.size = 0.4, label.padding = unit(0.45, "lines")
  ) +
  scale_fill_manual(values = c(
    "Model 0 Baseline"      = "#73b3f0",
    "Model 1a Batching"     = "#2780e3",
    "Model 1b Coordination" = "#1e8e5a"
  )) +
  scale_y_continuous(
    limits = c(0, 88),
    breaks = seq(0, 75, by = 25),
    labels = label_dollar(prefix = "+$", suffix = "M"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title    = "Portfolio Lifecycle Savings: Model 0 to Certified Model 1b",
    subtitle = "Cumulative discounted savings vs. Compliance-Only (all stages evaluated with mobilization fees)",
    x        = NULL,
    y        = "Net Lifecycle Savings ($ Millions)",
    caption  = sprintf(
      "Model 1a adds +$%.1fM by compressing visits (138 -> 52); Model 1b adds +$%.1fM via 7 regional waves ($%.1fM bulk discounts).",
      d_1a, d_1b, disc_1b
    )
  ) +
  theme_or +
  theme(
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 9.5, color = "#102a43", face = "bold")
  )

# ------------------------------------------------------------------
# FIGURE 2: Model 1a Mobilization Compression (Left-Pointing Arrows)
# ------------------------------------------------------------------
m1a_vis_df <- campus_m1 |>
  filter(m0_visits > 0) |>
  arrange(m0_visits, batch_gain_k) |>
  mutate(
    label   = factor(label, levels = label),
    gain_tx = ifelse(
      batch_gain_k >= 1000,
      sprintf("+$%.2fM", batch_gain_k / 1e3),
      sprintf("+$%.0fk", batch_gain_k)
    ),
    # Spatial left-to-right order matches dots: blue (1a) <- red (0)
    tag_lbl = sprintf("%d \u2190 %d  (%s)", m1a_visits, m0_visits, gain_tx),
    x_arr   = m1a_visits + 0.24
  )

m1a_pts <- m1a_vis_df |>
  select(label, m0_visits, m1a_visits) |>
  pivot_longer(c(m0_visits, m1a_visits), names_to = "model", values_to = "visits") |>
  mutate(
    model = factor(
      model,
      levels = c("m1a_visits", "m0_visits"),
      labels = c("Model 1a (Siloed Batching)", "Model 0 Plan (Unbatched)")
    )
  )

p_m1_02 <- ggplot() +
  geom_segment(
    data = m1a_vis_df,
    aes(x = m0_visits, xend = x_arr, y = label, yend = label),
    color = "#829ab1", linewidth = 1.25,
    arrow = arrow(length = unit(0.16, "cm"), type = "closed")
  ) +
  geom_point(
    data = m1a_pts,
    aes(x = visits, y = label, color = model),
    size = 3.2
  ) +
  geom_text(
    data = m1a_vis_df,
    aes(x = pmax(m0_visits, m1a_visits) + 0.45, y = label, label = tag_lbl),
    hjust = 0, size = 2.9, fontface = "bold", color = "#185aab"
  ) +
  scale_color_manual(values = c(
    "Model 1a (Siloed Batching)" = "#185aab",
    "Model 0 Plan (Unbatched)"   = "#d9534f"
  )) +
  scale_x_continuous(
    breaks = seq(0, 14, by = 2),
    limits = c(0, 17.5),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title    = "Model 1a Impact: Contractor Mobilization Compression",
    subtitle = "Arrows track 5-year trade-year site visits from Model 0 (red) down to Model 1a (blue)",
    x        = "Five-Year Contractor Mobilizations (Trade-Year Visits)",
    y        = NULL,
    caption  = sprintf(
      "22 active campuses shown (Togus Annex and Syracuse have 0 visits). Visits drop 62%% (%d -> %d), cutting fees $%.1fM -> $%.1fM.",
      v_m0, v_1a, f_m0, f_1a
    )
  ) +
  theme_or +
  theme(panel.grid.major.y = element_blank())

# ------------------------------------------------------------------
# FIGURE 3: Model 1b Regional Wave Formation (Trade x Year Facets)
# ------------------------------------------------------------------
trade_levels <- c("HVAC", "Envelope", "Roof", "Elevator")

ty_long <- bind_rows(
  ty_compare |>
    transmute(
      trade, year,
      model      = "Model 1a",
      spend_M    = m1a_spend_M,
      camp       = m1a_camp,
      z_on       = 0L,
      disc_M     = 0,
      bar_status = "Model 1a (Siloed)"
    ),
  ty_compare |>
    transmute(
      trade, year,
      model      = "Model 1b",
      spend_M    = m1b_spend_M,
      camp       = m1b_camp,
      z_on       = z_on,
      disc_M     = disc_cash_M,
      bar_status = ifelse(z_on == 1L, "Model 1b (Active Wave, 6% Disc.)", "Model 1b (Unbundled)")
    )
) |>
  mutate(
    trade      = factor(trade, levels = trade_levels),
    model      = factor(model, levels = c("Model 1a", "Model 1b")),
    bar_status = factor(bar_status, levels = c(
      "Model 1a (Siloed)",
      "Model 1b (Unbundled)",
      "Model 1b (Active Wave, 6% Disc.)"
    )),
    bar_lbl = case_when(
      z_on == 1L     ~ sprintf("%dc\n-$%.1fM", camp, disc_M),
      spend_M >= 1.0 ~ sprintf("%dc", camp),
      TRUE           ~ ""
    ),
    lbl_col = ifelse(z_on == 1L, "#146c43", "#486581"),
    lbl_wt  = ifelse(z_on == 1L, "bold", "plain")
  )

ty_thresh <- ty_compare |>
  mutate(trade = factor(trade, levels = trade_levels))

p_m1_03 <- ggplot(ty_long, aes(x = year, y = spend_M, fill = bar_status, group = model)) +
  geom_col(position = position_dodge(width = 0.74), width = 0.68) +
  geom_segment(
    data = ty_thresh,
    aes(x = year - 0.42, xend = year + 0.42, y = Q_M, yend = Q_M,
        linetype = "Threshold Q (+3%/yr, K_min = 3)"),
    color = "#c05621", linewidth = 0.85, inherit.aes = FALSE
  ) +
  geom_label(
    data = filter(ty_long, bar_lbl != ""),
    aes(label = bar_lbl, color = lbl_col, fontface = lbl_wt),
    position = position_dodge(width = 0.74),
    vjust = -0.15, size = 2.65, lineheight = 0.95,
    fill = alpha("white", 0.82), label.size = 0, label.padding = unit(0.06, "lines"),
    show.legend = FALSE
  ) +
  facet_wrap(~ trade, scales = "free_y", ncol = 2) +
  scale_color_identity() +
  scale_fill_manual(values = c(
    "Model 1a (Siloed)"                = "#9fb3c8",
    "Model 1b (Unbundled)"             = "#d9e2ec",
    "Model 1b (Active Wave, 6% Disc.)" = "#1e8e5a"
  )) +
  scale_linetype_manual(values = c("Threshold Q (+3%/yr, K_min = 3)" = "dashed")) +
  scale_x_continuous(breaks = 1:5, labels = paste("Yr", 1:5)) +
  scale_y_continuous(
    labels = label_dollar(suffix = "M"),
    expand = expansion(mult = c(0, 0.30))
  ) +
  labs(
    title    = "How Model 1b Synchronizes Spending into 7 Regional Bulk Waves",
    subtitle = "Model 1a (left) vs. Model 1b (right) trade spend; labels show campus count (c) and bulk discount",
    x        = NULL,
    y        = "Annual Nominal Trade CapEx ($ Millions)",
    caption  = paste0(
      "Only HVAC Yr 1 qualifies organically in Model 1a; Model 1b shifts timing to trigger 6 additional waves ($60.0M total discounts).\n",
      "Dashed volume thresholds Q escalate at 3%/yr with CapEx inflation; pale bars show retail-priced Model 1b work outside active waves."
    )
  ) +
  theme_or +
  theme(
    panel.grid.major.x = element_blank(),
    legend.box = "horizontal"
  )

# ------------------------------------------------------------------
# FIGURE 4: Campus-Level Gains & No-Harm Audit
# ------------------------------------------------------------------
div_tot <- campus_m1 |>
  mutate(
    batch_gain_M = batch_gain_k / 1e3,
    total_gain_M = batch_gain_M + bundle_gain_M,
    tag_text = case_when(
      total_gain_M < 1e-4                   ~ "$0.00M",
      n_shifted_yr > 0L & n_added_sys > 0L  ~ sprintf("+$%.2fM (%d shft, +%d sys)", total_gain_M, n_shifted_yr, n_added_sys),
      n_shifted_yr > 0L                     ~ sprintf("+$%.2fM (%d shft)", total_gain_M, n_shifted_yr),
      n_added_sys > 0L                      ~ sprintf("+$%.2fM (+%d sys)", total_gain_M, n_added_sys),
      TRUE                                  ~ sprintf("+$%.2fM", total_gain_M)
    ),
    tag_col = ifelse(total_gain_M < 1e-4, "#627d98", "#102a43")
  ) |>
  arrange(total_gain_M, bundle_gain_M) |>
  mutate(label = factor(label, levels = label))

div_long <- div_tot |>
  select(label, batch_gain_M, bundle_gain_M) |>
  pivot_longer(c(batch_gain_M, bundle_gain_M), names_to = "source", values_to = "gain_M") |>
  mutate(
    source = factor(
      source,
      levels = c("batch_gain_M", "bundle_gain_M"),
      labels = c("Model 1a: Siloed Batching", "Model 1b: Regional Coordination Dividend")
    )
  )

p_m1_04 <- ggplot(div_long, aes(x = gain_M, y = label, fill = source)) +
  geom_col(width = 0.72, position = position_stack(reverse = TRUE)) +
  geom_text(
    data = div_tot,
    aes(x = total_gain_M + 0.12, y = label, label = tag_text, color = tag_col),
    inherit.aes = FALSE, hjust = 0, size = 2.85, fontface = "bold"
  ) +
  scale_color_identity() +
  scale_fill_manual(values = c(
    "Model 1a: Siloed Batching"                = "#2780e3",
    "Model 1b: Regional Coordination Dividend" = "#1e8e5a"
  )) +
  scale_x_continuous(
    breaks = seq(0, 10, by = 2),
    limits = c(0, 10.6),
    labels = label_dollar(prefix = "+$", suffix = "M"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title    = "Campus-Level Lifecycle Gains & No-Harm Audit",
    subtitle = "Total savings vs. Model 0 decomposed into batching (1a) and regional coordination (1b)",
    x        = "Discounted Lifecycle Savings vs. Model 0 Plan ($ Millions)",
    y        = NULL,
    caption  = sprintf(
      "Combined gain over Model 0: +$%.1fM (+$%.1fM batching + $%.1fM coordination). All 24 campuses >= solo optimum (0 harmed).",
      d_1a + d_1b, d_1a, d_1b
    )
  ) +
  theme_or +
  theme(panel.grid.major.y = element_blank())

ggsave("docs/figures/fig_m1_01_progression.png",      p_m1_01, width = 9.0,  height = 5.2, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m1_02_m1a_batching.png",     p_m1_02, width = 9.6,  height = 6.8, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m1_03_waves.png",            p_m1_03, width = 10.2, height = 6.8, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m1_04_campus_dividends.png", p_m1_04, width = 10.0, height = 7.4, dpi = 300, bg = "white")

cat("Saved 4 updated Model 1a/1b figures to docs/figures/\n")