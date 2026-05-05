# =============================================================================
# Script  : all_years_Precip.R
# Purpose : Extract a daily precipitation time series for a single grid point
#           (Rajshahi, Bangladesh) from IITM-RegCM4-4 historical NetCDF files
#           and convert units from kg m-2 s-1 to mm/day.
#
# Dataset : CORDEX South Asia — WAS-44 domain
#           Driving GCM : MPI-M-MPI-ESM-MR (historical run, r1i1p1)
#           RCM         : IITM-RegCM4-4 v5
#           Variable    : pr  (precipitation flux, kg m-2 s-1  →  mm/day)
#           Period      : 1951–2005 (11 five-year files)
#
# Unit conversion:
#   pr [kg m-2 s-1] × 86400 [s day-1] = pr [mm day-1]
#   (valid because the density of water is 1000 kg m-3, so 1 kg m-2 = 1 mm)
#
# Workflow:
#   1. Uncomment the nc_file entry for the five-year period you want to process.
#   2. Run the script once per file; a CSV is written to output_folder.
#   3. After all 11 files are done, use concatenate_code.R to merge the CSVs.
#
# Output  : One CSV per NetCDF file, named <nc_basename>_Rajshahi.csv
#           Columns: date (YYYY-MM-DD), pr (mm/day)
#
# Dependencies: ncdf4, sp, geosphere, xts
# =============================================================================

library(ncdf4)      # reading NetCDF files
library(sp)         # SpatialPoints and CRS
library(geosphere)  # distGeo() for great-circle distance
library(xts)        # extensible time series


# =============================================================================
# SECTION 1 — USER CONFIGURATION
# Edit the values below before running the script.
# =============================================================================

# --- 1a. Input NetCDF file ---
# Uncomment ONE file at a time, run the script, then move to the next.

# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19510101-19551231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19560101-19601231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19610101-19651231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19660101-19701231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19710101-19751231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19760101-19801231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19810101-19851231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19860101-19901231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19910101-19951231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_19960101-20001231.nc"
# nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_20010101-20051231.nc"

# --- 1b. Variable name in the NetCDF file ---
var_name <- "pr"   # precipitation flux

# --- 1c. Target city coordinates (Rajshahi, Bangladesh) ---
lat_city <- 24.3746   # latitude  (decimal degrees North)
lon_city <- 88.6004   # longitude (decimal degrees East)

# --- 1d. Output folder ---
output_folder <- "OutputHistorical_Precip"

# Validate that nc_file has been set
if (!exists("nc_file")) stop("No nc_file selected. Please uncomment one file in Section 1a.")


# =============================================================================
# SECTION 2 — OPEN THE NetCDF FILE AND READ GRID DIMENSIONS
# =============================================================================

cat("Opening file:", nc_file, "\n")
ncin <- nc_open(nc_file, write = FALSE, readunlim = TRUE,
                verbose = FALSE, auto_GMT = TRUE, suppress_dimvals = FALSE)

print(ncin)

# Read the 2-D latitude and longitude grids
lat <- ncvar_get(ncin, "lat")
lon <- ncvar_get(ncin, "lon")
cat("Grid dimensions — lat:", dim(lat), "| lon:", dim(lon), "\n")


# =============================================================================
# SECTION 3 — DECODE THE TIME AXIS
# =============================================================================

t      <- ncvar_get(ncin, "time")
tunits <- ncatt_get(ncin, "time", "units")$value
cat("Time units string:", tunits, "\n")

origin_str <- sub(".*since ", "", tunits)

if (grepl("day", tunits)) {
  origin_date  <- as.Date(strsplit(origin_str, " ")[[1]][1])
  obsdatadates <- origin_date + as.numeric(t)

} else if (grepl("hour", tunits)) {
  origin_datetime <- as.POSIXct(origin_str, tz = "UTC")
  obsdatadates    <- origin_datetime + as.numeric(t) * 3600

} else if (grepl("second", tunits)) {
  origin_datetime <- as.POSIXct(origin_str, tz = "UTC")
  obsdatadates    <- origin_datetime + as.numeric(t)

} else {
  stop("Unrecognised time units: ", tunits)
}

cat("Date range:", format(min(obsdatadates)), "to", format(max(obsdatadates)),
    "(", length(t), "time steps)\n")


# =============================================================================
# SECTION 4 — FIND THE NEAREST GRID POINT TO THE TARGET CITY
# =============================================================================

coords_matrix <- cbind(as.vector(lon), as.vector(lat))

mesh_points <- SpatialPoints(coords_matrix,
                             proj4string = CRS("+proj=longlat +datum=WGS84"))
city_point  <- SpatialPoints(matrix(c(lon_city, lat_city), nrow = 1),
                             proj4string = CRS("+proj=longlat +datum=WGS84"))

closest_point   <- which.min(distGeo(mesh_points, city_point))
point_ID_matrix <- matrix(1:length(lat), nrow = nrow(lat), ncol = ncol(lat))
ij              <- which(point_ID_matrix == closest_point, arr.ind = TRUE)

cat("Nearest grid point — row:", ij[1], "| col:", ij[2], "\n")
cat("  Grid lat:", lat[ij[1], ij[2]], "| Grid lon:", lon[ij[1], ij[2]], "\n")


# =============================================================================
# SECTION 5 — EXTRACT AND CONVERT THE TIME SERIES
# =============================================================================

timeseries <- ncvar_get(ncin,
                        varid = var_name,
                        start = c(ij[1], ij[2], 1),
                        count = c(1,      1,     -1))

# Convert precipitation flux from kg m-2 s-1 to mm/day
# 1 kg m-2 s-1 × 86400 s day-1 = 86400 mm day-1 (per unit flux)
timeseries <- timeseries * 86400
cat("Unit conversion applied: kg m-2 s-1 × 86400 = mm/day\n")

# Wrap in xts time series
timeseries_ts           <- xts(timeseries, order.by = obsdatadates)
colnames(timeseries_ts) <- var_name

cat("\nSummary of extracted precipitation (mm/day):\n")
print(summary(coredata(timeseries_ts)))


# =============================================================================
# SECTION 6 — PLOT AND SAVE
# =============================================================================

plot(timeseries_ts,
     main = paste("Daily Precipitation (mm/day) —", basename(nc_file)),
     ylab = "Precipitation (mm/day)",
     xlab = "Date")

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

outfile <- file.path(
  output_folder,
  paste0(sub("\\.nc$", "", basename(nc_file)), "_Rajshahi.csv")
)

write.zoo(timeseries_ts, file = outfile, sep = ",")
cat("\nOutput saved to:", outfile, "\n")

nc_close(ncin)
cat("NetCDF file closed.\n")
