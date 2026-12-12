library(readxl)
library(dplyr)

raw_path <- "data/raw/frpp_public_dataset_fy25_final.xlsx"
frpp <- read_xlsx(raw_path, guess_max = 100000)

parse_num <- function(x) {
  if (is.numeric(x)) return(x)
  suppressWarnings(as.numeric(gsub("[$,[:space:]]", "", as.character(x))))
}

bldg <- frpp |>
  filter(
    `Legal Interest Indicator` == "Owned",
    `Real Property Type` == "Building",
    `Asset Status` %in% c("Current Mission Need", "Critical Mission Need (Buildings)")
  ) |>
  mutate(
    sqft = parse_num(`Square Feet (Buildings)`),
    prv  = parse_num(`Replacement Value`),
    rn   = parse_num(`Repair Needs`),
    ci   = parse_num(`Condition Index`),
    m_op = parse_num(`Owned and Otherwise Managed Annual Maintenance Cost`),
    age  = parse_num(`Age of Property`),
    lat  = parse_num(`Latitude`),
    lon  = parse_num(`Longitude`),
    op_ratio = m_op / prv
  )

# 1. Why did GSA drop out of complete_bldg?
cat("--- GSA completeness ---\n")
bldg |>
  filter(grepl("GENERAL SERVICES", `Reporting Agency`, ignore.case = TRUE)) |>
  summarise(
    n_total = n(),
    n_sqft_5k = sum(!is.na(sqft) & sqft >= 5000),
    pct_prv   = round(100 * mean(!is.na(prv) & prv > 0), 1),
    pct_ci    = round(100 * mean(!is.na(ci)), 1),
    pct_mop   = round(100 * mean(!is.na(m_op) & m_op > 0), 1),
    pct_lat   = round(100 * mean(!is.na(lat) & !is.na(lon)), 1)
  ) |>
  print()

# 2. Check which agencies report REAL maintenance variation vs flat 3% PRV rule
complete_bldg <- bldg |>
  filter(
    !is.na(sqft), sqft >= 5000,
    !is.na(prv),  prv > 0,
    !is.na(ci),   ci >= 0, ci <= 100,
    !is.na(m_op), m_op > 0,
    !is.na(age),  age >= 0,
    !is.na(lat),  !is.na(lon)
  )

cat("\n--- Maintenance/PRV realism by agency (complete_bldg, CI in [0,100]) ---\n")
complete_bldg |>
  group_by(`Reporting Agency`) |>
  filter(n() >= 100) |>
  summarise(
    n = n(),
    pct_exactly_3pct = round(100 * mean(abs(op_ratio - 0.03) < 1e-4), 1),
    med_op_pct = round(100 * median(op_ratio), 2),
    iqr_op_pct = round(100 * IQR(op_ratio), 2),
    med_ci = round(median(ci), 1),
    pct_ci_lt_80 = round(100 * mean(ci < 80), 1),
    .groups = "drop"
  ) |>
  arrange(pct_exactly_3pct, desc(n)) |>
  print(n = 15, width = Inf)

# 3. Deep dive on the 250-building INDEPENDENT GOVERNMENT OFFICES slice
cat("\n--- INDEPENDENT GOVERNMENT OFFICES breakdown ---\n")
igo <- complete_bldg |> filter(`Reporting Agency` == "INDEPENDENT GOVERNMENT OFFICES")
igo |> count(`Reporting Bureau`, `Real Property Use`, sort = TRUE) |> print(n = 20)
igo |>
  summarise(
    n = n(),
    n_critical = sum(`Asset Status` == "Critical Mission Need (Buildings)"),
    sqft_med = median(sqft), sqft_sum_M = sum(sqft) / 1e6,
    prv_sum_M = sum(prv) / 1e6, rn_sum_M = sum(rn, na.rm = TRUE) / 1e6,
    age_q = paste(quantile(age, c(0.1, 0.5, 0.9)), collapse = " / "),
    ci_q  = paste(round(quantile(ci, c(0.1, 0.5, 0.9)), 1), collapse = " / "),
    lat_span_km = round((max(lat) - min(lat)) * 111, 2),
    lon_span_km = round((max(lon) - min(lon)) * 111 * cos(mean(lat) * pi / 180), 2)
  ) |>
  print(width = Inf)

# 4. Also inspect regional (State) clusters of 200-350 buildings for top non-flat agencies
cat("\n--- Top Agency x State clusters (100 to 400 buildings) ---\n")
complete_bldg |>
  count(`Reporting Agency`, `State Name`, sort = TRUE) |>
  filter(n >= 100, n <= 400) |>
  print(n = 20)