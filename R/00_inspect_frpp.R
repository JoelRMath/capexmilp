library(readxl)
library(dplyr)

raw_path <- "data/raw/frpp_public_dataset_fy25_final.xlsx"
frpp <- read_xlsx(raw_path, guess_max = 100000)

# Safe numeric parser: strips $, commas, and whitespace; leaves redaction text as NA
parse_num <- function(x) {
  if (is.numeric(x)) return(x)
  x_clean <- gsub("[$,[:space:]]", "", as.character(x))
  suppressWarnings(as.numeric(x_clean))
}

# 1. Exact filter for federally owned, mission-active buildings
bldg <- frpp |>
  filter(
    `Legal Interest Indicator` == "Owned",
    `Real Property Type` == "Building",
    `Asset Status` %in% c("Current Mission Need", "Critical Mission Need (Buildings)")
  )

cat("Active federally owned buildings:", nrow(bldg), "\n\n")

# 2. Audit raw string formatting & numeric completeness
key_cols <- c(
  "Square Feet (Buildings)", "Age of Property", "Year of Construction",
  "Latitude", "Longitude", "Replacement Value", "Repair Needs",
  "Condition Index", "Owned and Otherwise Managed Annual Maintenance Cost",
  "Estimated Future Capital Expenditures", "Historical Capital Expenditures",
  "Asset Height", "Asset Height Range", "Historical Status"
)

audit <- tibble(
  column = key_cols,
  sample_vals = sapply(bldg[key_cols], \(x) {
    u <- unique(na.omit(as.character(x)))
    paste(head(u, 3), collapse = " | ")
  }),
  pct_non_na_raw = round(100 * sapply(bldg[key_cols], \(x) mean(!is.na(x))), 1),
  pct_valid_num  = round(100 * sapply(bldg[key_cols], \(x) mean(!is.na(parse_num(x)))), 1),
  pct_gt_zero    = round(100 * sapply(bldg[key_cols], \(x) {
    v <- parse_num(x)
    if (all(is.na(v))) NA_real_ else mean(!is.na(v) & v > 0)
  }), 1)
)
print(audit, n = Inf, width = Inf)

# 3. Complete-case pool (>= 5,000 sq ft)
complete_bldg <- bldg |>
  mutate(
    sqft = parse_num(`Square Feet (Buildings)`),
    prv  = parse_num(`Replacement Value`),
    rn   = parse_num(`Repair Needs`),
    ci   = parse_num(`Condition Index`),
    m_op = parse_num(`Owned and Otherwise Managed Annual Maintenance Cost`),
    age  = parse_num(`Age of Property`),
    lat  = parse_num(`Latitude`),
    lon  = parse_num(`Longitude`)
  ) |>
  filter(
    !is.na(sqft), sqft >= 5000,
    !is.na(prv),  prv > 0,
    !is.na(ci),
    !is.na(m_op), m_op > 0,
    !is.na(age),  age >= 0,
    !is.na(lat),  !is.na(lon)
  )

cat("\nComplete active owned buildings (>= 5,000 sq ft):", nrow(complete_bldg), "\n\n")

# 4. Agency, Property Use, and CBSA candidate slices
complete_bldg |>
  count(`Reporting Agency`, sort = TRUE) |>
  print(n = 15)

complete_bldg |>
  count(`Reporting Agency`, `Real Property Use`, sort = TRUE) |>
  print(n = 15)

complete_bldg |>
  filter(!is.na(`Core-based Statistical Area`)) |>
  count(`Reporting Agency`, `Core-based Statistical Area`, sort = TRUE) |>
  print(n = 20)

# 5. Verify Condition Index identity safely
ci_check <- complete_bldg |>
  filter(!is.na(rn), prv > 0) |>
  mutate(ci_calc = 100 * (1 - rn / prv))

if (nrow(ci_check) > 1) {
  ci_check |>
    summarise(
      n = n(),
      ci_min = min(ci), ci_med = median(ci), ci_max = max(ci),
      corr_ci_calc = cor(ci, ci_calc, use = "complete.obs"),
      med_abs_diff = median(abs(ci - ci_calc), na.rm = TRUE)
    ) |>
    print()
} else {
  cat("Insufficient non-NA Repair Needs rows for Condition Index check.\n")
}