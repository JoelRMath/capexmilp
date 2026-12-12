library(readxl)
library(dplyr)

# --- Configuration ---
RAW_PATH <- "data/raw/frpp_public_dataset_fy25_final.xlsx"
REGION   <- "VA_Northeast"   # Switch to "VA_CA_NV_AZ" if preferred
OUT_PATH <- sprintf("data/processed/frpp_%s.rds", tolower(REGION))

region_states <- list(
  VA_Northeast = c("NEW YORK", "MASSACHUSETTS", "CONNECTICUT", "VERMONT",
                   "NEW HAMPSHIRE", "MAINE", "RHODE ISLAND"),
  VA_CA_NV_AZ  = c("CALIFORNIA", "NEVADA", "ARIZONA")
)

parse_num <- function(x) {
  if (is.numeric(x)) return(x)
  suppressWarnings(as.numeric(gsub("[$,[:space:]]", "", as.character(x))))
}

# --- One-time ETL from 148 MB Excel source ---
frpp <- read_xlsx(RAW_PATH, guess_max = 100000)

va_slice <- frpp |>
  filter(
    `Reporting Agency` == "VETERANS AFFAIRS",
    `Legal Interest Indicator` == "Owned",
    `Real Property Type` == "Building",
    `Asset Status` %in% c("Current Mission Need", "Critical Mission Need (Buildings)"),
    `State Name` %in% region_states[[REGION]]
  ) |>
  transmute(
    rpuid            = as.character(`Real Property Unique Identifier`),
    installation_id  = as.character(`Installation Id`),
    installation     = as.character(`Installation Name`),
    state            = as.character(`State Name`),
    city             = as.character(`City Name`),
    lat              = parse_num(`Latitude`),
    lon              = parse_num(`Longitude`),
    property_use     = as.character(`Real Property Use`),
    historical       = as.character(`Historical Status`),
    year_built       = parse_num(`Year of Construction`),
    age              = parse_num(`Age of Property`),
    sqft             = parse_num(`Square Feet (Buildings)`),
    height_ft        = parse_num(`Asset Height`),
    height_range     = as.character(`Asset Height Range`),
    prv              = parse_num(`Replacement Value`),
    repair_needs     = parse_num(`Repair Needs`),
    ci               = parse_num(`Condition Index`),
    annual_maint     = parse_num(`Owned and Otherwise Managed Annual Maintenance Cost`),
    annual_ops       = parse_num(`Owned and Otherwise Managed Annual Operations Cost`),
    est_future_capex = parse_num(`Estimated Future Capital Expenditures`),
    hist_capex       = parse_num(`Historical Capital Expenditures`)
  ) |>
  filter(
    !is.na(sqft), sqft >= 5000,
    !is.na(prv),  prv > 0,
    !is.na(ci),   ci >= 0, ci <= 100,
    !is.na(annual_maint), annual_maint > 0,
    !is.na(age),  age >= 0,
    !is.na(lat),  !is.na(lon)
  ) |>
  distinct(rpuid, .keep_all = TRUE)

dir.create(dirname(OUT_PATH), recursive = TRUE, showWarnings = FALSE)
saveRDS(va_slice, OUT_PATH)

# --- Quick verification ---
cat(sprintf("Saved %d buildings across %d installations -> %s (%.1f KB)\n",
            nrow(va_slice), n_distinct(va_slice$installation_id),
            OUT_PATH, file.size(OUT_PATH) / 1024))

va_slice |> count(height_range, sort = TRUE) |> print(n = 10)
va_slice |> count(installation_id, installation, state, sort = TRUE) |> print(n = 30)