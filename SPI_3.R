# =============================================================================
# Script  : SPI_3.R
# Purpose : Compute the 3-Month Standardised Precipitation Index (SPI-3)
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
#   SPI-3 uses a 3-month accumulation window — it is sensitive to
#   short-to-medium-term moisture deficits such as agricultural drought.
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
# Only these values should need changing between runs or machines.
# =============================================================================

# Path to the cleaned daily rainfall CSV
input_file  <- "Cleaned Data.csv"

# Where to save the monthly SPI output table
output_file <- "SPI_observed_SPI3.csv"

# Drought onset threshold (SPI value below which a month is considered in drought)
DROUGHT_THRESHOLD <- -0.8


# =============================================================================
# SECTION 2 — LOAD AND PREPARE DAILY RAINFALL
# =============================================================================

cat("Loading daily rainfall data from:", input_file, "\n")
rain_raw        <- read.csv(input_file, stringsAsFactors = FALSE)
names(rain_raw) <- c("Date", "Rain")

# Parse the date column — the station file uses DD/MM/YYYY format
rain_raw$Date <- as.Date(rain_raw$Date, format = "%d/%m/%Y")

# Remove any rows where the date could not be parsed
n_before     <- nrow(rain_raw)
rain_raw     <- rain_raw[!is.na(rain_raw$Date), ]
n_removed    <- n_before - nrow(rain_raw)
if (n_removed > 0) cat("  Removed", n_removed, "rows with unparseable dates.\n")

cat("  Date range:", format(min(rain_raw$Date)), "to", format(max(rain_raw$Date)), "\n")
cat("  Total daily records:", nrow(rain_raw), "\n")


# =============================================================================
# SECTION 3 — AGGREGATE DAILY DATA TO MONTHLY TOTALS
#
# The SPEI package's spi() function requires a monthly time series.
# We sum all daily values within each Year-Month group.
# na.rm = TRUE ensures that months with a few missing days still contribute
# a (partial) total rather than becoming NA entirely.
# =============================================================================

rain_monthly <- rain_raw %>%
  mutate(
    Year  = year(Date),
    Month = month(Date)
  ) %>%
  group_by(Year, Month) %>%
  summarise(
    P = sum(Rain, na.rm = TRUE),   # monthly total precipitation (mm)
    .groups = "drop"
  )

# Construct a first-of-month Date column for plotting
rain_monthly$Date <- as.Date(
  paste(rain_monthly$Year, rain_monthly$Month, "01", sep = "-")
)

cat("\nMonthly aggregation complete.\n")
cat("  Months in record:", nrow(rain_monthly), "\n")
cat("  Mean monthly total:", round(mean(rain_monthly$P), 1), "mm\n")

# Wrap monthly totals in an R time series object (required by spi())
start_year <- min(rain_monthly$Year)
monthly_ts <- ts(rain_monthly$P,
                 start     = c(start_year, 1),
                 frequency = 12)


# =============================================================================
# SECTION 4 — COMPUTE SPI AT THREE SCALES
#
# spi(series, scale = k) fits a gamma distribution to each calendar month's
# k-month precipitation accumulation across all years, then transforms to
# a standardised normal so that SPI = 0 is the long-term median.
#
# All three scales are computed in each script so the output CSV contains
# a complete multi-scale SPI table that can be used for comparison.
#   SPI-3  → short-term / agricultural drought signal
#   SPI-6  → medium-term drought (links to streamflow and soil moisture)
#   SPI-12 → long-term / hydrological drought signal
# =============================================================================

cat("\nFitting SPI distributions...\n")

spi_3  <- spi(monthly_ts, scale = 3)
spi_6  <- spi(monthly_ts, scale = 6)
spi_12 <- spi(monthly_ts, scale = 12)

cat("  SPI-3, SPI-6, SPI-12 computed.\n")


# =============================================================================
# SECTION 5 — ASSEMBLE THE RESULTS DATA FRAME
# =============================================================================

spi_df <- rain_monthly %>%
  mutate(
    SPI_3  = as.numeric(spi_3$fitted),
    SPI_6  = as.numeric(spi_6$fitted),
    SPI_12 = as.numeric(spi_12$fitted)
  )

cat("\nSample of the SPI data frame (first 6 rows):\n")
print(head(spi_df))


# =============================================================================
# SECTION 6 — PLOT SPI-3 WITH DROUGHT THRESHOLD LINES
#
# The horizontal threshold lines follow McKee et al. (1993):
#   -0.8  moderate drought onset
#   -1.3  severe drought onset
#   -1.6  extreme drought onset
#   -2.0  exceptional drought onset
# =============================================================================

plot(
  spi_df$Date, spi_df$SPI_3,
  type = "l", col = "darkblue", lwd = 1.5,
  xlab = "Year",
  ylab = "SPI-3",
  main = "3-Month Standardised Precipitation Index (SPI-3) — Observed Data\nRajshahi Station, Bangladesh (1964–2013)",
  ylim = c(min(spi_df$SPI_3, na.rm = TRUE) - 0.2,
           max(spi_df$SPI_3, na.rm = TRUE) + 0.2)
)

# Zero line — indicates the long-term monthly median
abline(h =  0.0, col = "black", lty = 1, lwd = 0.8)

# Drought severity thresholds
abline(h = -0.8, col = "gray50",   lty = 3, lwd = 1.5)   # moderate onset
abline(h = -1.3, col = "#FFC107",  lty = 2, lwd = 2.0)   # severe
abline(h = -1.6, col = "#FF6F00",  lty = 2, lwd = 2.0)   # extreme
abline(h = -2.0, col = "#D32F2F",  lty = 2, lwd = 2.0)   # exceptional

legend(
  "topright",
  legend = c("SPI-3",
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
# Two complementary metrics are reported:
#
# A. Month counts by severity category
#    Each month is classified into exactly one category based on which SPI-3
#    threshold range it falls into. Counts are reported separately.
#
# B. Drought event cycle analysis using run-length encoding (Run Theory)
#    A drought "event" is a consecutive sequence of months with SPI-3 <= threshold.
#    Run-length encoding (rle()) identifies these spells and returns their lengths.
#    From these we derive:
#      - Total number of discrete drought events
#      - Mean event duration (months)
#      - Longest single event (months)
#
# Note: NA values in SPI_3 (first scale - 1 months lack enough data for the
# rolling accumulation) are treated as non-drought months in the rle() call
# to prevent spurious run breaks.
# =============================================================================

cat("\n", strrep("=", 55), "\n", sep = "")
cat("DROUGHT ANALYSIS RESULTS — SPI-3\n")
cat(strrep("=", 55), "\n", sep = "")

# ── A. Month counts by severity category ─────────────────────────
drought_counts <- spi_df %>%
  summarise(
    Moderate_Months      = sum(SPI_3 <= -0.8 & SPI_3 > -1.3, na.rm = TRUE),
    Severe_Months        = sum(SPI_3 <= -1.3 & SPI_3 > -1.6, na.rm = TRUE),
    Extreme_Months       = sum(SPI_3 <= -1.6 & SPI_3 > -2.0, na.rm = TRUE),
    Exceptional_Months   = sum(SPI_3 <= -2.0,                 na.rm = TRUE),
    Total_Drought_Months = sum(SPI_3 <= -0.8,                 na.rm = TRUE)
  )

cat("\nA. Drought month counts by severity (SPI-3 <=", DROUGHT_THRESHOLD, "threshold):\n")
print(drought_counts)

# Percentage of total months in drought
total_valid <- sum(!is.na(spi_df$SPI_3))
pct_drought <- round(drought_counts$Total_Drought_Months / total_valid * 100, 1)
cat("   →", drought_counts$Total_Drought_Months, "drought months out of",
    total_valid, "valid months (", pct_drought, "%)\n")

# ── B. Drought event cycle analysis (Run Theory) ─────────────────
# Treat NA as non-drought to avoid breaking runs at the warm-up period
is_drought  <- !is.na(spi_df$SPI_3) & (spi_df$SPI_3 <= DROUGHT_THRESHOLD)
drought_runs <- rle(is_drought)

# Extract durations of TRUE runs only (drought spells)
durations <- drought_runs$lengths[drought_runs$values == TRUE]

if (length(durations) == 0) {
  cat("\nB. No complete drought events found at the", DROUGHT_THRESHOLD, "threshold.\n")
} else {
  cycle_metrics <- data.frame(
    Total_Events             = length(durations),
    Mean_Duration_Months     = round(mean(durations, na.rm = TRUE), 1),
    Median_Duration_Months   = median(durations, na.rm = TRUE),
    Max_Duration_Months      = max(durations, na.rm = TRUE),
    Min_Duration_Months      = min(durations, na.rm = TRUE)
  )
  cat("\nB. Drought event cycle analysis (SPI-3, threshold =", DROUGHT_THRESHOLD, "):\n")
  print(cycle_metrics)

  cat("\nDuration distribution (months per event):\n")
  print(table(durations))
}

cat("\nScript complete.\n")
