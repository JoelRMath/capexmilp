library(readxl)
library(dplyr)

frpp <- read_xlsx("data/raw/frpp_public_dataset_fy25_final.xlsx", guess_max = 100000)
parse_num <- function(x) suppressWarnings(as.numeric(gsub("[$,[:space:]]", "", as.character(x))))

clean <- frpp |>
  filter(
    `Legal Interest Indicator` == "Owned",
    `Real Property Type` == "Building",
    `Asset Status` %in% c("Current Mission Need", "Critical Mission Need (Buildings)")
  ) |>
  mutate(
    sqft = parse_num(`Square Feet (Buildings)`), prv = parse_num(`Replacement Value`),
    rn   = parse_num(`Repair Needs`), ci = parse_num(`Condition Index`),
    m_op = parse_num(`Owned and Otherwise Managed Annual Maintenance Cost`),
    age  = parse_num(`Age of Property`), ht = parse_num(`Asset Height`),
    lat  = parse_num(`Latitude`), lon = parse_num(`Longitude`),
    op_ratio = m_op / prv
  ) |>
  filter(sqft >= 5000, prv > 0, ci >= 0, ci <= 100, m_op > 0, age >= 0, !is.na(lat), !is.na(lon))

# 1. Check Presidio op_ratio uniqueness (formula vs actual spend)
clean |>
  filter(`Reporting Agency` == "INDEPENDENT GOVERNMENT OFFICES") |>
  summarise(n = n(), unique_ratios_4dp = n_distinct(round(op_ratio, 4)),
            min_r = min(op_ratio), max_r = max(op_ratio), pct_ht = mean(!is.na(ht))) |>
  print()

# 2. Check VA Northeast (NY + New England) vs VA California + NV/AZ
va <- clean |> filter(`Reporting Agency` == "VETERANS AFFAIRS")
ne_states <- c("NEW YORK", "MASSACHUSETTS", "CONNECTICUT", "VERMONT",
               "NEW HAMPSHIRE", "MAINE", "RHODE ISLAND")
sw_states <- c("CALIFORNIA", "NEVADA", "ARIZONA")

for (nm in c("VA_Northeast", "VA_CA_NV_AZ")) {
  st <- if (nm == "VA_Northeast") ne_states else sw_states
  sub <- va |> filter(`State Name` %in% st)
  cat("\n---", nm, "---\n")
  sub |> summarise(
    n_bldg = n(),
    n_installations = n_distinct(`Installation Id`),
    n_critical = sum(`Asset Status` == "Critical Mission Need (Buildings)"),
    prv_sum_B = round(sum(prv) / 1e9, 2),
    rn_sum_M  = round(sum(rn, na.rm = TRUE) / 1e6, 1),
    pct_ci_lt_80 = round(100 * mean(ci < 80), 1),
    pct_ht = round(100 * mean(!is.na(ht) & ht > 0), 1)
  ) |> print()
  sub |> count(`Real Property Use`, sort = TRUE) |> head(6) |> print()
}