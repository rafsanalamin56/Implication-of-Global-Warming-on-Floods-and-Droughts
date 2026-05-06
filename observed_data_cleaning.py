"""
observed_data_cleaning.py
=========================
Reshapes a raw rainfall dataset from wide matrix format into a clean
long-format (tidy) table ready for time-series and frequency analysis.

Raw data layout (as received from the source):
    - The CSV has no conventional header row.
    - A row containing a single 4-digit integer (e.g., 1964) marks the
      start of a new year block.
    - Subsequent rows within that block represent individual months
      (column 0 = month number 1–12).
    - Daily rainfall values are in columns 1 through 31 (one per day).
    - Empty cells (NaN) mean no rainfall was recorded on that day.

Output:
    A clean Excel file with columns: Year | Month | Day | Rain
    Invalid calendar dates (e.g., 30 February, 31 April) are removed
    automatically before saving.

Usage:
    1. Place this script in the same folder as 'Data For code.csv'.
    2. Run:  python observed_data_cleaning.py
    3. Output file 'cleaned_rain_data.xlsx' will appear in the same folder.

Dependencies: pandas, numpy, openpyxl (for Excel writing)
"""

import pandas as pd
import numpy as np


# =============================================================================
# SECTION 1 — CONFIGURATION
# =============================================================================

INPUT_FILE  = "Data For code.csv"       # raw wide-format rainfall file
OUTPUT_FILE = "cleaned_rain_data.xlsx"  # tidy long-format output


# =============================================================================
# SECTION 2 — LOAD THE RAW FILE
# We pass header=None because the file has no conventional header row;
# the year and month identifiers are embedded as data values.
# =============================================================================

print(f"Loading raw data from: {INPUT_FILE}")
df = pd.read_csv(INPUT_FILE, header=None)
print(f"  Raw dimensions: {df.shape[0]} rows × {df.shape[1]} columns")


# =============================================================================
# SECTION 3 — PARSE THE WIDE MATRIX INTO LONG FORMAT
#
# The file uses a "stacked year blocks" layout:
#
#   Row type A  →  a single number > 1000  →  year label (e.g., 1964)
#   Row type B  →  a number 1–12 in col 0  →  month row; cols 1–31 = daily values
#
# We iterate row by row, track the current year whenever we hit a type-A row,
# and unpack daily values whenever we hit a type-B row.
# =============================================================================

rows_list    = []   # will collect one dict per valid day
current_year = None  # tracks which year block we are currently inside

for index, row in df.iterrows():
    val_a = row[0]  # first column value for this row

    # ── Detect a year header row ──────────────────────────────────────────
    # Condition: numeric, and greater than 1000 (to distinguish from months/days)
    if pd.notnull(val_a) and isinstance(val_a, (int, float)) and val_a > 1000:
        current_year = int(val_a)
        continue   # move to the next row — no data to extract from a year header

    # ── Detect a month data row ───────────────────────────────────────────
    # Condition: numeric, between 1 and 12 inclusive
    if pd.notnull(val_a) and isinstance(val_a, (int, float)) and 1 <= val_a <= 12:

        # Skip if we somehow arrive here before any year header was found
        if current_year is None:
            continue

        month = int(val_a)

        # Columns 1 through 31 correspond to days 1 through 31
        for day in range(1, 32):
            rain_value = row[day]

            # Skip cells that are empty (no recording for that day)
            if pd.notnull(rain_value):
                rows_list.append({
                    "Year" : current_year,
                    "Month": month,
                    "Day"  : day,
                    "Rain" : rain_value
                })

print(f"  Parsed {len(rows_list)} raw day-records from {current_year} onward.")


# =============================================================================
# SECTION 4 — BUILD THE TIDY DATAFRAME
# =============================================================================

tidy_df = pd.DataFrame(rows_list)

print(f"\nBefore date validation: {len(tidy_df)} rows")
print(f"  Year range : {tidy_df['Year'].min()} – {tidy_df['Year'].max()}")
print(f"  Rain range : {tidy_df['Rain'].min():.1f} – {tidy_df['Rain'].max():.1f} mm")


# =============================================================================
# SECTION 5 — REMOVE IMPOSSIBLE CALENDAR DATES
#
# The raw matrix always has 31 day columns regardless of month length.
# This means entries like 30 February or 31 April will have been parsed.
# pd.to_datetime with errors='coerce' returns NaT for any invalid date,
# and we then drop those rows.
# =============================================================================

tidy_df["_date_check"] = pd.to_datetime(
    tidy_df[["Year", "Month", "Day"]], errors="coerce"
)

n_invalid = tidy_df["_date_check"].isna().sum()
tidy_df   = tidy_df.dropna(subset=["_date_check"]).drop(columns=["_date_check"])

print(f"\nDate validation:")
print(f"  Rows removed (impossible dates): {n_invalid}")
print(f"  Rows remaining                 : {len(tidy_df)}")


# =============================================================================
# SECTION 6 — SORT AND PREVIEW
# =============================================================================

tidy_df = tidy_df.sort_values(["Year", "Month", "Day"]).reset_index(drop=True)

print("\nFirst five rows of the cleaned dataset:")
print(tidy_df.head())
print("\nLast five rows:")
print(tidy_df.tail())

print("\nColumn summary:")
print(tidy_df.describe().round(2))


# =============================================================================
# SECTION 7 — SAVE TO EXCEL
# =============================================================================

tidy_df.to_excel(OUTPUT_FILE, index=False)
print(f"\nCleaned dataset saved to: {OUTPUT_FILE}")
print("Done.")
