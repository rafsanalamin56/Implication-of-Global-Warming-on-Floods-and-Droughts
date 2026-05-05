# =============================================================================
# Script  : all_years.R
# Purpose : Extract a daily precipitation time series for a single grid point
#           (Rajshahi, Bangladesh) from IITM-RegCM4-4 historical NetCDF files.
#
# Dataset : CORDEX South Asia — WAS-44 domain
#           Driving GCM : MPI-M-MPI-ESM-MR (historical run, r1i1p1)
#           RCM         : IITM-RegCM4-4 v5
#           Variable    : pr  (precipitation flux, kg m-2 s-1)
#           Period      : 1951–2005 (11 five-year files)
#
# Workflow:
#   1. Set the nc_file path to the desired five-year chunk (see list below).
#   2. Run the script once per file; a CSV is written to output_folder.
#   3. After all files are processed, use concatenate_code.R to merge the CSVs.
#
# Output  : One CSV per NetCDF file, named <nc_basename>_Rajshahi.csv
#           Columns: date (YYYY-MM-DD), pr (kg m-2 s-1)
#
# NOTE    : Precipitation is kept in the native model units (kg m-2 s-1).
#           To convert to mm/day multiply by 86400 — see all_years_Precip.R.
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
# Uncomment the file you want to process (one at a time) and comment out the rest.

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
  nc_file <- "pr_WAS-44_MPI-M-MPI-ESM-MR_historical_r1i1p1_IITM-RegCM4-4_v5_day_20010101-20051231.nc"

# --- 1b. Variable name in the NetCDF file ---
var_name <- "pr"   # precipitation flux

# --- 1c. Target city coordinates (Rajshahi, Bangladesh) ---
lat_city <- 24.3746   # latitude  (decimal degrees North)
lon_city <- 88.6004   # longitude (decimal degrees East)

# --- 1d. Output folder ---
# The folder will be created automatically if it does not exist.
output_folder <- "OutputHistorical"


# =============================================================================
# SECTION 2 — OPEN THE NetCDF FILE AND READ GRID DIMENSIONS
# =============================================================================

cat("Opening file:", nc_file, "\n")
ncin <- nc_open(nc_file, write = FALSE, readunlim = TRUE,
                verbose = FALSE, auto_GMT = TRUE, suppress_dimvals = FALSE)

# Print a summary of the file contents (variables, dimensions, attributes)
print(ncin)

# Read the 2-D latitude and longitude grids of the model domain
lat <- ncvar_get(ncin, "lat")   # matrix [nlon x nlat] or similar
lon <- ncvar_get(ncin, "lon")

cat("Grid dimensions — lat:", dim(lat), "| lon:", dim(lon), "\n")


# =============================================================================
# SECTION 3 — DECODE THE TIME AXIS
# NetCDF time is stored as a numeric offset (e.g., "days since 1949-12-01").
# This block converts it to R Date or POSIXct objects.
# =============================================================================

t      <- ncvar_get(ncin, "time")
tunits <- ncatt_get(ncin, "time", "units")$value
cat("Time units string:", tunits, "\n")

# Extract the reference date/time from the units string (everything after "since")
origin_str <- sub(".*since ", "", tunits)

if (grepl("day", tunits)) {
  # Offset is in whole days — result is a Date vector
  origin_date  <- as.Date(strsplit(origin_str, " ")[[1]][1])
  obsdatadates <- origin_date + as.numeric(t)

} else if (grepl("hour", tunits)) {
  # Offset is in hours — result is a POSIXct vector
  origin_datetime <- as.POSIXct(origin_str, tz = "UTC")
  obsdatadates    <- origin_datetime + as.numeric(t) * 3600

} else if (grepl("second", tunits)) {
  # Offset is in seconds
  origin_datetime <- as.POSIXct(origin_str, tz = "UTC")
  obsdatadates    <- origin_datetime + as.numeric(t)

} else {
  stop("Unrecognised time units: ", tunits)
}

cat("Date range:", format(min(obsdatadates)), "to", format(max(obsdatadates)),
    "(", length(t), "time steps)\n")


# =============================================================================
# SECTION 4 — FIND THE NEAREST MODEL GRID POINT TO THE TARGET CITY
# Strategy: flatten the 2-D lat/lon grids into a list of all grid points,
# compute the geodesic distance from each to the target city, pick the minimum.
# =============================================================================

# Flatten the 2-D grids into a two-column matrix of [lon, lat] pairs
coords_matrix <- cbind(as.vector(lon), as.vector(lat))

# Create SpatialPoints objects (WGS84 geographic CRS)
mesh_points <- SpatialPoints(coords_matrix,
                             proj4string = CRS("+proj=longlat +datum=WGS84"))
city_point  <- SpatialPoints(matrix(c(lon_city, lat_city), nrow = 1),
                             proj4string = CRS("+proj=longlat +datum=WGS84"))

# Index of the closest grid point in the flattened vector
closest_point <- which.min(distGeo(mesh_points, city_point))

# Convert that flat index back to [row, col] indices in the original 2-D array
point_ID_matrix <- matrix(1:length(lat), nrow = nrow(lat), ncol = ncol(lat))
ij <- which(point_ID_matrix == closest_point, arr.ind = TRUE)

cat("Nearest grid point — row:", ij[1], "| col:", ij[2], "\n")
cat("  Grid lat:", lat[ij[1], ij[2]], "| Grid lon:", lon[ij[1], ij[2]], "\n")


# =============================================================================
# SECTION 5 — EXTRACT THE TIME SERIES AT THE SELECTED GRID POINT
# ncvar_get with start/count reads a single spatial pixel across all time steps.
# =============================================================================

timeseries <- ncvar_get(ncin,
                        varid = var_name,
                        start = c(ij[1], ij[2], 1),   # [x-index, y-index, first time step]
                        count = c(1,      1,     -1))  # read 1 cell, all time steps

# NOTE: 'pr' is in kg m-2 s-1 (model native units).
# To convert to mm/day: multiply by 86400 (seconds per day).
# This script intentionally keeps the raw units; see all_years_Precip.R for the
# mm/day version.

# Wrap the raw vector in an xts (time-indexed) object for easy handling
timeseries_ts <- xts(timeseries, order.by = obsdatadates)
colnames(timeseries_ts) <- var_name

cat("\nQuick summary of extracted series:\n")
print(summary(coredata(timeseries_ts)))


# =============================================================================
# SECTION 6 — PLOT AND SAVE
# =============================================================================

# Quick diagnostic plot
plot(timeseries_ts,
     main  = paste("Daily Precipitation (pr) —", basename(nc_file)),
     ylab  = "Precipitation flux (kg m-2 s-1)",
     xlab  = "Date")

# Build the output file path and write to CSV
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

outfile <- file.path(
  output_folder,
  paste0(sub("\\.nc$", "", basename(nc_file)), "_Rajshahi.csv")
)

write.zoo(timeseries_ts, file = outfile, sep = ",")
cat("\nOutput saved to:", outfile, "\n")

# Always close the NetCDF connection when finished
nc_close(ncin)
cat("NetCDF file closed.\n")
