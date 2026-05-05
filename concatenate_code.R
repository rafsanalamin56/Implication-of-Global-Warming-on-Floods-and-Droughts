# =============================================================================
# Script  : concatenate_code.R
# Purpose : Read all per-file CSVs produced by the extraction scripts and
#           merge them into a single chronologically sorted CSV.
#
# This script is the final step in the pipeline. After running one of the
# extraction scripts (all_years_Precip.R, all_years_temp.R, etc.) for every
# five-year NetCDF chunk, you will have a folder full of individual CSVs.
# This script stacks them into one continuous time series file.
#
# Workflow:
#   1. Set folder_path to the folder containing the per-file CSVs.
#   2. Set output_path and output_file for the merged result.
#   3. Run the script.
#
# Input  : Folder of CSV files, each with columns: date, variable
# Output : One combined CSV, sorted by date, with duplicate rows removed.
#
# NOTE   : All input CSVs must share the same column structure (same variable
#          name and same date format). Mix-and-match is not supported.
# =============================================================================


# =============================================================================
# SECTION 1 — USER CONFIGURATION
# Set folder_path to whichever output folder you want to merge.
# =============================================================================

# Uncomment the folder corresponding to the data you want to concatenate:

# --- Historical temperature ---
# folder_path <- "OutputHistorical_Temp"

# --- Future temperature (RCP8.5) ---
# folder_path <- "OutputFuture_Temp"

# --- Historical precipitation ---
# folder_path <- "OutputHistorical_Precip"

# --- Future precipitation (RCP8.5) ---
  folder_path <- "OutputFuture_Precip"

# --- Output location and filename ---
output_path <- "ConcatenatedOutput"
output_file <- file.path(output_path, "combined_data.csv")

# Validate that folder_path has been set
if (!exists("folder_path")) stop("No folder_path selected. Please uncomment one option in Section 1.")


# =============================================================================
# SECTION 2 — DISCOVER INPUT FILES
# =============================================================================

# List every CSV in the selected folder (non-recursive)
file_list <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

if (length(file_list) == 0) {
  stop("No CSV files found in: ", folder_path,
       "\nCheck that the extraction scripts have been run and that folder_path is correct.")
}

cat("Found", length(file_list), "CSV file(s) in:", folder_path, "\n")
cat(paste0("  ", basename(file_list), collapse = "\n"), "\n\n")


# =============================================================================
# SECTION 3 — READ AND COMBINE
# Each CSV is read into a data frame; all frames are row-bound into one.
# =============================================================================

combined_data <- do.call(rbind,
                         lapply(file_list, function(f) {
                           df <- read.csv(f)
                           cat("  Read:", basename(f), "—", nrow(df), "rows\n")
                           df
                         }))

cat("\nTotal rows before cleaning:", nrow(combined_data), "\n")


# =============================================================================
# SECTION 4 — SORT AND DEDUPLICATE
# =============================================================================

# The date column is named differently depending on the write.zoo() call:
# it is usually the first column. Detect and rename it to "date" for safety.
date_col <- names(combined_data)[1]
if (date_col != "date") {
  names(combined_data)[1] <- "date"
  cat("Renamed first column from '", date_col, "' to 'date'\n", sep = "")
}

# Parse the date column and sort chronologically
combined_data$date <- as.Date(combined_data$date)
combined_data      <- combined_data[order(combined_data$date), ]

# Remove any duplicate rows (can occur at five-year file boundaries)
n_before <- nrow(combined_data)
combined_data <- combined_data[!duplicated(combined_data$date), ]
n_removed <- n_before - nrow(combined_data)
cat("Duplicate rows removed:", n_removed, "\n")
cat("Final row count:", nrow(combined_data), "\n")

# Diagnostic preview
cat("\nFirst six rows:\n")
print(head(combined_data))
cat("\nLast six rows:\n")
print(tail(combined_data))
cat("\nDate coverage:", format(min(combined_data$date)), "to",
    format(max(combined_data$date)), "\n")


# =============================================================================
# SECTION 5 — SAVE THE COMBINED FILE
# =============================================================================

dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
write.csv(combined_data, output_file, row.names = FALSE)

cat("\nCombined file saved to:", output_file, "\n")
