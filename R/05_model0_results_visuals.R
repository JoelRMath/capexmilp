library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

source("R/model0_core.R")
source("R/03_calibrate_va_frpp.R")

# Clean, disambiguated campus labels for tables & charts
clean_entity_label <- function(entity_id, entity_name, n_bldg) {
  short <- entity_name |>
    sub("^VA Western New York HCS[,\\-]?\\s*VAMC\\s*", "", x = _, ignore.case = TRUE) |>
    sub("^VA Boston Health ?Care System\\s*", "Boston ", x = _, ignore.case = TRUE) |>
    sub("^Boston HS,\\s*", "Boston ", x = _, ignore.case = TRUE) |>
    sub("^VA Hudson Valley HCS\\-VAMC\\s*", "Hudson Valley ", x = _, ignore.case = TRUE) |>
    sub("^VA Hudson Valley Health ?Care System$", "Hudson Valley Castle Pt", x = _, ignore.case = TRUE) |>
    sub(",?\\s*NY Div(\\.|ision)?$", "", x = _, ignore.case = TRUE) |>
    sub("\\s*Division$", "", x = _, ignore.case = TRUE) |>
    sub("\\s*Extended Care Center$", " ECC", x = _, ignore.case = TRUE) |>
    sub("\\s*VA Connecticut Healthcare System$", "", x = _, ignore.case = TRUE) |>
    sub("\\s*VA Medical Center$", "", x = _, ignore.case = TRUE) |>
    sub("\\s*VAMC$", "", x = _, ignore.case = TRUE) |>
    sub("^White River Junction$", "White River Jct", x = _) |>
    sub("^Samuel S\\. Stratton$", "Stratton (Albany)", x = _) |>
    trimws()
  
  # Cleanly disambiguate the two Togus installation IDs
  short <- case_when(
    entity_id == "1402000" ~ "Togus Main",
    entity_id == "1402VB0" ~ "Togus Annex",
    TRUE                   ~ short
  )
  
  sprintf("%s (%db)", short, n_bldg)
}

# ------------------------------------------------------------------
# 1. Solve Model 0 Independently for All 24 VA Northeast Entities
# ------------------------------------------------------------------
inst <- calibrate_va_frpp()
eids <- inst$entities$entity_id

milp_sols <- setNames(
  lapply(eids, \(id) solve_model0(inst, entity_ids = id)),
  eids
)
comp_sols <- setNames(
  lapply(eids, \(id) eval_compliance_baseline(inst, entity_id = id)),
  eids
)

# Master 24-site summary table
campus_summary <- inst$entities |>
  mutate(
    label        = clean_entity_label(entity_id, entity_name, n_bldg),
    n_npv_pos    = sapply(entity_id, \(id) sum(apply(milp_sols[[id]]$meta$ct_sub, 1, min) < 0)),
    n_replaced   = sapply(entity_id, \(id) as.integer(sum(milp_sols[[id]]$x_mat))),
    capex_M      = sapply(entity_id, \(id) sum(milp_sols[[id]]$capex_mat)) / 1e6,
    emerg_call_M = sapply(entity_id, \(id) sum(milp_sols[[id]]$b_mat)) / 1e6,
    reserve_M    = sapply(entity_id, \(id) {
      sum(pmax(0, as.numeric(milp_sols[[id]]$capex_mat) - as.numeric(milp_sols[[id]]$b_mat)))
    }) / 1e6,
    net_save_M   = sapply(entity_id, \(id) -milp_sols[[id]]$obj_milp) / 1e6,
    lp_gap_pct   = sapply(entity_id, \(id) milp_sols[[id]]$lp_gap_pct),
    solve_ms     = sapply(entity_id, \(id) milp_sols[[id]]$solve_ms),
    comp_obj_M   = sapply(entity_id, \(id) comp_sols[[id]]$obj) / 1e6,
    milp_obj_M   = sapply(entity_id, \(id) milp_sols[[id]]$obj_milp) / 1e6,
    net_save_M   = comp_obj_M - milp_obj_M,
    no_arb_ok    = sapply(entity_id, \(id) milp_sols[[id]]$no_arb_ok)
  ) |>
  arrange(desc(net_save_M), desc(capex_M))

# Extract system-level replacement decisions across all 24 sites
decisions_df <- bind_rows(lapply(eids, function(id) {
  sol <- milp_sols[[id]]
  m   <- sol$meta
  idx <- which(sol$x_mat == 1, arr.ind = TRUE)
  if (nrow(idx) == 0L) return(NULL)
  tibble(
    entity_id = id,
    sys_id    = m$systems$sys_id[idx[, 1]],
    trade     = m$systems$trade[idx[, 1]],
    is_crit   = !is.na(m$systems$t_bar[idx[, 1]]),
    year      = as.integer(idx[, 2]),
    capex_M   = m$C_sub[cbind(idx[, 1], idx[, 2])] / 1e6
  )
}))

# Portfolio headline KPIs
kpi_tbl <- campus_summary |>
  summarise(
    entities         = n(),
    buildings        = sum(n_bldg),
    systems          = sum(n_sys),
    replaced         = sum(n_replaced),
    pct_replaced     = round(100 * sum(n_replaced) / sum(n_sys), 1),
    crit_fulfilled   = sum(n_crit),
    total_capex_M    = round(sum(capex_M), 1),
    reserve_funded_M = round(sum(reserve_M), 1),
    emerg_calls_M    = round(sum(emerg_call_M), 1),
    net_savings_M    = round(sum(net_save_M), 1),
    max_lp_gap_pct   = round(max(lp_gap_pct), 3),
    total_solve_ms   = round(sum(solve_ms), 1),
    all_checks_pass  = all(no_arb_ok) && all(lp_gap_pct >= -1e-9)
  )

cat("\n=== Model 0 Portfolio KPI Scorecard (24 Entities, 320 Buildings) ===\n")
print(kpi_tbl, width = Inf)

cat("\n=== Model 0: 24-Site Summary Table (Sorted by Net Lifecycle Savings) ===\n")
campus_summary |>
  transmute(
    Campus          = label,
    Sys             = n_sys,
    `NPV+`          = n_npv_pos,
    Crit            = n_crit,
    Replaced        = n_replaced,
    `CapEx ($M)`    = round(capex_M, 1),
    `Emerg ($M)`    = round(emerg_call_M, 1),
    `Savings ($M)`  = round(net_save_M, 2),
    `LP Gap (%)`    = round(lp_gap_pct, 3),
    `Time (ms)`     = round(solve_ms, 1)
  ) |>
  print(n = 24, width = Inf)

# Save solved results for Quarto report & future heuristic benchmark
saveRDS(
  list(
    instance       = inst,
    milp_sols      = milp_sols,
    comp_sols      = comp_sols,
    campus_summary = campus_summary,
    decisions_df   = decisions_df,
    kpi_tbl        = kpi_tbl
  ),
  file = "data/processed/model0_va_results.rds"
)

# ------------------------------------------------------------------
# 2. Standalone Model 0 Visuals
# ------------------------------------------------------------------
dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)

theme_or <- theme_minimal(base_size = 11) +
  theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title            = element_text(face = "bold", color = "#102a43", size = 13),
    plot.subtitle         = element_text(color = "#486581", size = 10, margin = margin(b = 10)),
    plot.caption          = element_text(color = "#627d98", size = 8.5, hjust = 0),
    panel.grid.minor      = element_blank(),
    panel.grid.major.y    = element_line(color = "#e6edf3"),
    legend.position       = "top",
    legend.title          = element_blank(),
    strip.text            = element_text(face = "bold", color = "#102a43", size = 10.5)
  )

# --- FIGURE 1: 24-Campus Capital Plan, Funding Mix & Net Savings ---
fig1_bars <- campus_summary |>
  mutate(label = reorder(label, capex_M)) |>
  pivot_longer(c(reserve_M, emerg_call_M), names_to = "source", values_to = "spend_M") |>
  mutate(
    source = factor(
      source,
      levels = c("reserve_M", "emerg_call_M"),
      labels = c("Reserve-Funded CapEx", "Emergency Capital Call")
    )
  )

fig1_annot <- campus_summary |>
  mutate(
    label    = reorder(label, capex_M),
    tag_text = ifelse(
      n_replaced == 0,
      "$0 (0 sys)",
      sprintf("+$%.1fM (%d sys)", net_save_M, n_replaced)
    ),
    tag_col  = ifelse(n_replaced == 0, "#627d98", "#185aab")
  )

p_fig1_sites <- ggplot(fig1_bars, aes(x = spend_M, y = label, fill = source)) +
  geom_col(width = 0.72, position = position_stack(reverse = TRUE)) +
  geom_text(
    data = fig1_annot,
    aes(x = capex_M + 4, y = label, label = tag_text, color = tag_col),
    inherit.aes = FALSE, hjust = 0, size = 2.95, fontface = "bold"
  ) +
  scale_color_identity() +
  scale_fill_manual(values = c(
    "Reserve-Funded CapEx"   = "#2780e3",
    "Emergency Capital Call" = "#d9534f"
  )) +
  scale_x_continuous(
    breaks = seq(0, 400, by = 100),
    limits = c(0, 470),
    labels = label_dollar(suffix = "M"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title    = "Model 0 Five-Year Capital Plan Across All 24 VA Northeast Campuses",
    subtitle = "Stacked bars show funding mix; labels show net lifecycle impact vs. compliance-only baseline",
    x        = "5-Year Capital Replacement Spending ($ Millions)",
    y        = NULL,
    caption  = sprintf(
      "Portfolio total: $%.1fM CapEx ($%.1fM reserves, $%.1fM emergency calls) | %d of %d systems replaced | +$%.1fM net lifecycle savings.",
      kpi_tbl$total_capex_M, kpi_tbl$reserve_funded_M, kpi_tbl$emerg_calls_M,
      kpi_tbl$replaced, kpi_tbl$systems, kpi_tbl$net_savings_M
    )
  ) +
  theme_or +
  theme(panel.grid.major.y = element_blank())

# --- FIGURE 2: 5-Year Portfolio Spending Cadence by Building Trade ---
trade_yr <- decisions_df |>
  mutate(trade = factor(trade, levels = c("HVAC", "Roof", "Envelope", "Elevator"))) |>
  group_by(year, trade) |>
  summarise(capex_M = sum(capex_M), n_sys = n(), .groups = "drop")

yr_totals <- decisions_df |>
  group_by(year) |>
  summarise(
    total_M = sum(capex_M),
    n_sys   = n(),
    n_crit  = sum(is_crit),
    .groups = "drop"
  ) |>
  mutate(lbl = sprintf("$%.0fM\n(%d sys)", total_M, n_sys))

p_fig2_cadence <- ggplot(trade_yr, aes(x = year, y = capex_M, fill = trade)) +
  geom_col(width = 0.62) +
  geom_text(
    data = yr_totals,
    aes(x = year, y = total_M, label = lbl),
    inherit.aes = FALSE, vjust = -0.25, size = 3.3, fontface = "bold", color = "#102a43"
  ) +
  scale_fill_manual(values = c(
    "HVAC"     = "#185aab",
    "Roof"     = "#2780e3",
    "Envelope" = "#73b3f0",
    "Elevator" = "#f0ad4e"
  )) +
  scale_x_continuous(breaks = 1:inst$params$T_years, labels = paste("Year", 1:inst$params$T_years)) +
  scale_y_continuous(
    labels = label_dollar(suffix = "M"),
    expand = expansion(mult = c(0, 0.16))
  ) +
  labs(
    title    = "Five-Year Portfolio Capital Cadence by Building System Trade",
    subtitle = "Annual replacement spending across all 24 ring-fenced entities; labels show yearly CapEx and system count",
    x        = NULL,
    y        = "Annual Capital Replacement Spending ($ Millions)",
    caption  = "Year 1 clears high-risk backlog and mandatory Year-1 deadlines; Years 2-5 pace remaining replacements against annual reserve deposits."
  ) +
  theme_or +
  theme(panel.grid.major.x = element_blank())

# --- FIGURE 3: Inside the Optimizer — Two-Campus Reserve Storyboard ---
extract_cashflow <- function(sol, panel_title) {
  m     <- sol$meta
  ent   <- m$entities[1, ]
  capex <- as.numeric(sol$capex_mat[1, ]) / 1e6
  emerg <- as.numeric(sol$b_mat[1, ]) / 1e6
  tibble(
    campus        = panel_title,
    year          = seq_len(m$T_yr),
    reserve_capex = pmax(0, capex - emerg),
    emerg_call    = emerg,
    reserve_end   = as.numeric(sol$s_mat[1, ]) / 1e6,
    floor_end     = (1 + m$r_s) * ent$S_min / 1e6
  )
}

panel_levels <- c(
  "ENRM Bedford (28 bldgs): Smooth Floor-Hugging",
  "Boston Jamaica Plain (9 bldgs): Save-Then-Replace"
)

cf_both <- bind_rows(
  extract_cashflow(milp_sols[["1518000"]], panel_levels[1]),
  extract_cashflow(milp_sols[["1523000"]], panel_levels[2])
) |>
  mutate(campus = factor(campus, levels = panel_levels))

cf_bars <- cf_both |>
  pivot_longer(c(reserve_capex, emerg_call), names_to = "source", values_to = "spend_M") |>
  mutate(
    source = factor(
      source,
      levels = c("reserve_capex", "emerg_call"),
      labels = c("Reserve-Funded CapEx", "Emergency Capital Call")
    )
  )

p_fig3_storyboard <- ggplot() +
  geom_col(
    data = cf_bars,
    aes(x = year, y = spend_M, fill = source),
    width = 0.56, alpha = 0.92, position = position_stack(reverse = TRUE)
  ) +
  geom_hline(
    data = cf_both |> distinct(campus, floor_end),
    aes(yintercept = floor_end),
    linetype = "dashed", color = "#627d98", linewidth = 0.75
  ) +
  geom_line(
    data = cf_both,
    aes(x = year, y = reserve_end, color = "Year-End Reserve Balance"),
    linewidth = 1.15
  ) +
  geom_point(
    data = cf_both,
    aes(x = year, y = reserve_end, color = "Year-End Reserve Balance"),
    size = 2.7
  ) +
  facet_wrap(~ campus, scales = "free_y") +
  scale_fill_manual(values = c(
    "Reserve-Funded CapEx"   = "#2780e3",
    "Emergency Capital Call" = "#d9534f"
  )) +
  scale_color_manual(values = c("Year-End Reserve Balance" = "#102a43")) +
  scale_x_continuous(breaks = 1:inst$params$T_years, labels = paste("Yr", 1:inst$params$T_years)) +
  scale_y_continuous(labels = label_dollar(suffix = "M")) +
  labs(
    title    = "How Model 0 Adapts Reserve Pacing to Different Campus Profiles",
    subtitle = "Bars = annual CapEx; solid line = year-end reserve balance; dashed line = mandatory reserve floor",
    x        = NULL,
    y        = "$ Millions",
    caption  = "Bedford funds 23 systems steadily with $0 emergency calls; Jamaica Plain pauses CapEx in Years 2-3 to accumulate cash for a $47.9M Year-4 roof."
  ) +
  theme_or +
  theme(panel.grid.major.x = element_blank())

ggsave("docs/figures/fig_m0_01_sites.png",      p_fig1_sites,      width = 10.0, height = 7.4, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m0_02_cadence.png",    p_fig2_cadence,    width = 8.8,  height = 5.0, dpi = 300, bg = "white")
ggsave("docs/figures/fig_m0_03_storyboard.png", p_fig3_storyboard, width = 9.8,  height = 4.8, dpi = 300, bg = "white")

cat("\nSaved 3 standalone Model 0 figures to docs/figures/ and cached results to data/processed/model0_va_results.rds\n")