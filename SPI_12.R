# =============================================================================
# Script  : SPI_12.R
# Purpose : Compute the 12-Month Standardised Precipitation Index (SPI-12)
#           from a daily observed rainfall record, plot the time series with
#           drought severity threshold lines, and report drought frequency
#           and duration statistics.
#
# Dataset : Observed daily rainfall, Rajshahi, Bangladesh (1964–2013)
#           Input file is the tidy CSV produced by observed_data_cleaning.py
#           Columns expected: Date (DD/MM/YYYY), Rain (mm/day)
#
# SPI background:
#   The SPI (McKee et al., 1993) standardises a rolling precipitation
#   accumulation by fitting a gamma distribution to the historical record
#   for each calendar month, then transforming to a standard normal.
#   SPI-12 uses a 12-month accumulation window — it captures long-term
#   precipitation deficits and is the standard index for monitoring
#   hydrological drought, groundwater depletion, and multi-year dry periods.
#   Because it averages over a full annual cycle, SPI-12 dampens seasonal
#   variability and responds most slowly to short rainfall episodes.
#
#   Drought categories (negative SPI):
#     Moderate    :  -0.8 to -1.2   (onset threshold for most analyses)
#     Severe      :  -1.3 to -1.5
#     Extreme     :  -1.6 to -1.9
#     Exceptional :  <= -2.0
#
# Outputs:
#   - SPI time series plot with drought threshold lines
#   - CSV file with monthly precipitation and SPI-3, SPI-6, SPI-12 values
#   - Printed drought frequency table and cycle statistics
#
# Dependencies: dplyr, lubridate, SPEI
# Install once with:
#   install.packages(c("dplyr", "lubridate", "SPEI"))
# =============================================================================

library(dplyr)      # data manipulation
library(lubridate)  # date parsing helpers (year(), month())
library(SPEI)       # spi() function


# =============================================================================
# SECTION 1 — USER CONFIGURATION
# =============================================================================

# Path to the cleaned daily rainfall CSV
input_file  <- "Cleaned Data.csv"

# Where to save the monthly SPI output table
output_file <- "SPI_observed_SPI12.csv"

# Drought onset threshold
DROUGHT_THRESHOLD <- -0.8


# =============================================================================
# SECTION 2 — LOAD AND PREPARE DAILY RAINFALL
# =============================================================================

cat("Loading daily rainfall data from:", input_file, "\n")
rain_raw        <- read.csv(input_file, stringsAsFactors = FALSE)
names(rain_raw) <- c("Date", "Rain")

rain_raw$Date <- as.Date(rain_raw$Date, format = "%d/%m/%Y")

n_before  <- nrow(rain_raw)
rain_raw  <- rain_raw[!is.na(rain_raw$Date), ]
n_removed <- n_before - nrow(rain_raw)
if (n_removed > 0) cat("  Removed", n_removed, "rows with unparseable dates.\n")

cat("  Date range:", format(min(rain_raw$Date)), "to", format(max(rain_raw$Date)), "\n")
cat("  Total daily records:", nrow(rain_raw), "\n")


# =============================================================================
# SECTION 3 — AGGREGATE DAILY DATA TO MONTHLY TOTALS
#
# Monthly totals are required by spi(). Each month's total is the sum of all
# daily values recorded within that Year-Month group.
# na.rm = TRUE ensures partial months (with a few missing days) still produce
# a usable total rather than propagating as NA.
# =============================================================================

rain_monthly <- rain_raw %>%
  mutate(
    Year  = year(Date),
    Month = month(Date)
  ) %>%
  group_by(Year, Month) %>%
  summarise(
    P = sum(Rain, na.rm = TRUE),   # monthly total (mm)
    .groups = "drop"
  )

rain_monthly$Date <- as.Date(
  paste(rain_monthly$Year, rain_monthly$Month, "01", sep = "-")
)

cat("\nMonthly aggregation complete.\n")
cat("  Months in record:", nrow(rain_monthly), "\n")
cat("  Mean monthly total:", round(mean(rain_monthly$P), 1), "mm\n")

start_year <- min(rain_monthly$Year)
monthly_ts <- ts(rain_monthly$P,
                 start     = c(start_year, 1),
                 frequency = 12)


# =============================================================================
# SECTION 4 — COMPUTE SPI AT THREE SCALES
#
# All three scales are computed so the output CSV holds a complete multi-scale
# SPI table suitable for comparison across scripts.
#   SPI-3  → short-term / agricultural drought
#   SPI-6  → medium-term drought
#   SPI-12 → long-term / hydrological drought (main scale for this script)
#
# Important: SPI-12 has an 11-month warm-up period — the first 11 rows of
# the SPI_12 column in the output will be NA. This is expected behaviour and
# not an error.
# =============================================================================

cat("\nFitting SPI distributions...\n")

spi_3  <- spi(monthly_ts, scale = 3)
spi_6  <- spi(monthly_ts, scale = 6)
spi_12 <- spi(monthly_ts, scale = 12)

cat("  SPI-3, SPI-6, SPI-12 computed.\n")
cat("  Note: SPI-12 has an 11-month warm-up period (first 11 values will be NA).\n")


# =============================================================================
# SECTION 5 — ASSEMBLE THE RESULTS DATA FRAME
# =============================================================================

spi_df <- rain_monthly %>%
  mutate(
    SPI_3  = as.numeric(spi_3$fitted),
    SPI_6  = as.numeric(spi_6$fitted),
    SPI_12 = as.numeric(spi_12$fitted)
  )

cat("\nSample of the SPI data frame (first 15 rows — note NA warm-up in SPI_12):\n")
print(head(spi_df, 15))


# =============================================================================
# SECTION 6 — PLOT SPI-12 WITH DROUGHT THRESHOLD LINES
#
# SPI-12 produces smoother, longer-duration drought signals than SPI-3 or
# SPI-6 because the 12-month window averages over the full annual cycle.
# Multi-year droughts are clearly visible as prolonged negative excursions.
# =============================================================================

plot(
  spi_df$Date, spi_df$SPI_12,
  type = "l", col = "darkblue", lwd = 1.5,
  xlab = "Year",
  ylab = "SPI-12",
  main = "12-Month Standardised Precipitation Index (SPI-12) — Observed Data\nRajshahi Station, Bangladesh (1964–2013)",
  ylim = c(min(spi_df$SPI_12, na.rm = TRUE) - 0.2,
           max(spi_df$SPI_12, na.rm = TRUE) + 0.2)
)

abline(h =  0.0, col = "black",   lty = 1, lwd = 0.8)   # long-term median
abline(h = -0.8, col = "gray50",  lty = 3, lwd = 1.5)   # moderate onset
abline(h = -1.3, col = "#FFC107", lty = 2, lwd = 2.0)   # severe
abline(h = -1.6, col = "#FF6F00", lty = 2, lwd = 2.0)   # extreme
abline(h = -2.0, col = "#D32F2F", lty = 2, lwd = 2.0)   # exceptional

legend(
  "topright",
  legend = c("SPI-12",
             "Moderate onset (-0.8)",
             "Severe (-1.3)",
             "Extreme (-1.6)",
             "Exceptional (-2.0)"),
  col  = c("darkblue", "gray50", "#FFC107", "#FF6F00", "#D32F2F"),
  lty  = c(1, 3, 2, 2, 2),
  lwd  = c(1.5, 1.5, 2.0, 2.0, 2.0),
  bg   = "white",
  cex  = 0.8
)


# =============================================================================
# SECTION 7 — SAVE THE MONTHLY SPI TABLE TO CSV
# =============================================================================

write.csv(spi_df, output_file, row.names = FALSE)
cat("\nMonthly SPI table saved to:", output_file, "\n")


# =============================================================================
# SECTION 8 — DROUGHT FREQUENCY ANALYSIS
#
# A. Month counts by severity category
#    SPI-12 values are classified into mutually exclusive severity bands.
#    The 11-month NA warm-up period is excluded automatically via na.rm = TRUE.
#
# B. Drought event cycle analysis (Run Theory)
#    Consecutive months with SPI-12 <= DROUGHT_THRESHOLD form a drought event.
#    Because SPI-12 smooths over 12 months, drought events tend to be longer
#    in duration but fewer in total number compared with SPI-3 or SPI-6.
#    NA values (warm-up period) are pre-classified as non-drought to prevent
#    them from creating a spurious "event" boundary at the start of the series.
# =============================================================================

cat("\n", strrep("=", 55), "\n", sep = "")
cat("DROUGHT ANALYSIS RESULTS — SPI-12\n")
cat(strrep("=", 55), "\n", sep = "")

# ── A. Month counts by severity ───────────────────────────────────
drought_counts_12 <- spi_df %>%
  summarise(
    Moderate_Months      = sum(SPI_12 <= -0.8 & SPI_12 > -1.3, na.rm = TRUE),
    Severe_Months        = sum(SPI_12 <= -1.3 & SPI_12 > -1.6, na.rm = TRUE),
    Extreme_Months       = sum(SPI_12 <= -1.6 & SPI_12 > -2.0, na.rm = TRUE),
    Exceptional_Months   = sum(SPI_12 <= -2.0,                  na.rm = TRUE),
    Total_Drought_Months = sum(SPI_12 <= -0.8,                  na.rm = TRUE)
  )

cat("\nA. Drought month counts by severity (SPI-12 <=", DROUGHT_THRESHOLD, "threshold):\n")
print(drought_counts_12)

total_valid <- sum(!is.na(spi_df$SPI_12))
pct_drought <- round(drought_counts_12$Total_Drought_Months / total_valid * 100, 1)
cat("   →", drought_counts_12$Total_Drought_Months, "drought months out of",
    total_valid, "valid months (", pct_drought, "%)\n")

# ── B. Drought event cycle analysis (Run Theory) ─────────────────
is_drought_12  <- !is.na(spi_df$SPI_12) & (spi_df$SPI_12 <= DROUGHT_THRESHOLD)
drought_runs_12 <- rle(is_drought_12)

durations_12 <- drought_runs_12$lengths[drought_runs_12$values == TRUE]

if (length(durations_12) == 0) {
  cat("\nB. No complete drought events found at the", DROUGHT_THRESHOLD, "threshold.\n")
} else {
  cycle_metrics_12 <- data.frame(
    Total_Events           = length(durations_12),
    Mean_Duration_Months   = round(mean(durations_12, na.rm = TRUE), 1),
    Median_Duration_Months = median(durations_12, na.rm = TRUE),
    Max_Duration_Months    = max(durations_12, na.rm = TRUE),
    Min_Duration_Months    = min(durations_12, na.rm = TRUE)
  )
  cat("\nB. Drought event cycle analysis (SPI-12, threshold =", DROUGHT_THRESHOLD, "):\n")
  print(cycle_metrics_12)

  cat("\nDuration distribution (months per event):\n")
  print(table(durations_12))
}

cat("\nScript complete.\n")
