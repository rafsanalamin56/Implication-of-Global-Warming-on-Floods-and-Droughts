# =============================================================================
# Script  : all_years_temp_future.R
# Purpose : Extract a daily near-surface air temperature time series for a
#           single grid point (Rajshahi, Bangladesh) from IITM-RegCM4-4
#           RCP8.5 projection NetCDF files and convert from Kelvin to Celsius.
#
# Dataset : CORDEX South Asia — WAS-44 domain
#           Driving GCM : MPI-M-MPI-ESM-MR (RCP8.5, r1i1p1)
#           RCM         : IITM-RegCM4-4 v5
#           Variable    : tas  (near-surface air temperature, Kelvin → °C)
#           Period      : 2006–2099 (19 five-year files)
#
# Unit conversion:
#   tas [K] − 273.15 = tas [°C]
#
# Workflow:
#   1. Uncomment the nc_file for the five-year period you want.
#   2. Run once per file; a CSV is written to output_folder.
#   3. Merge all CSVs with concatenate_code.R.
#
# Output  : One CSV per NetCDF file, named <nc_basename>_Rajshahi.csv
#           Columns: date (YYYY-MM-DD), tas_C (°C)
#
# Dependencies: ncdf4, sp, geosphere, xts
# =============================================================================

library(ncdf4)      # reading NetCDF files
library(sp)         # SpatialPoints and CRS
library(geosphere)  # distGeo() for great-circle distance
library(xts)        # extensible time series


# =============================================================================
# SECTION 1 — USER CONFIGURATION
# =============================================================================

# --- 1a. Input NetCDF file (RCP8.5 projection, 2006–2099) ---
# Uncomment ONE file at a time and work through them chronologically.

# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20060101-20101231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20110101-20151231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20160101-20201231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20210101-20251231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20260101-20301231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20310101-20351231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20360101-20401231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20410101-20451231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20460101-20501231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20510101-20551231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20560101-20601231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20610101-20651231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20660101-20701231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20710101-20751231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20760101-20801231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20810101-20851231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20860101-20901231.nc"
# nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20910101-20951231.nc"
  nc_file <- "tas_WAS-44_MPI-M-MPI-ESM-MR_rcp85_r1i1p1_IITM-RegCM4-4_v5_day_20960101-20991231.nc"

# --- 1b. Variable name ---
var_name <- "tas"

# --- 1c. Target city coordinates (Rajshahi, Bangladesh) ---
lat_city <- 24.3746
lon_city <- 88.6004

# --- 1d. Output folder ---
output_folder <- "OutputFuture_Temp"


# =============================================================================
# SECTION 2 — OPEN THE NetCDF FILE AND READ GRID DIMENSIONS
# =============================================================================

cat("Opening file:", nc_file, "\n")
ncin <- nc_open(nc_file, write = FALSE, readunlim = TRUE,
                verbose = FALSE, auto_GMT = TRUE, suppress_dimvals = FALSE)

# Print file metadata: variables, dimensions, global attributes
print(ncin)

# Read the 2-D latitude and longitude grids of the model domain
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

# Wrap in xts and make a quick sanity-check plot in native Kelvin
timeseries_ts <- xts(timeseries, order.by = obsdatadates)

plot(timeseries_ts,
     main = paste("Temperature (K, raw) —", basename(nc_file)),
     ylab = "Temperature (K)",
     xlab = "Date")

# Convert Kelvin to Celsius
timeseries_ts           <- timeseries_ts - 273.15
colnames(timeseries_ts) <- "tas_C"

cat("Unit conversion applied: K − 273.15 = °C\n")
cat("\nSummary of extracted temperature (°C):\n")
print(summary(coredata(timeseries_ts)))


# =============================================================================
# SECTION 6 — PLOT CONVERTED SERIES AND SAVE
# =============================================================================

plot(timeseries_ts,
     main = paste("Daily Temperature RCP8.5 (°C) —", basename(nc_file)),
     ylab = "Temperature (°C)",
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
