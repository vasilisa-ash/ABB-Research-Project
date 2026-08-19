## ============================================================
## PROCESS ONE PLATE — updated to align with new plotting script
## ============================================================
## What this does:
##   1. Reads this plate's raw luminescence + its plate map
##   2. Joins them together
##   3. Stores RAW luminescence — normalisation is now done
##      in the plotting script so it can use the correct
##      per-plate range at analysis time
##   4. Passes through all control flags from the plate map
##   5. Appends to the master CSV
## ============================================================

library(tidyverse)

## ---- Settings for THIS plate — change these each time -----------
raw_data_folder <- "310726_plate4_3dpi"
plate_map_path  <- "310826_plate4a_chemi_map.csv"
master_path     <- "master_hr_data_3dpi.csv"

## ================================================================
## 1. READ RAW LUMINESCENCE
## ================================================================
read_plate <- function(file_path) {
  fname <- tools::file_path_sans_ext(basename(file_path))
  
  ## Try multiple patterns in order of preference
  plate_id <- case_when(
    ## Pattern 1: "170726_plate5_..." — date first (3dpi format)
    !is.na(str_extract(fname, regex("^\\d+_plate\\d+", ignore_case = TRUE))) ~
      str_extract(fname, regex("^\\d+_plate\\d+", ignore_case = TRUE)),
    
    ## Pattern 2: "plate5(Chemiluminescence)_..." — plate first, no date
    ##            extract just "plate5" part
    !is.na(str_extract(fname, regex("^plate\\d+", ignore_case = TRUE))) ~
      str_extract(fname, regex("^plate\\d+", ignore_case = TRUE)),
    
    ## Fallback: use full filename so nothing is lost
    TRUE ~ fname
  )
  
  if (plate_id == fname) {
    warning("Could not extract clean plate ID from: ", fname)
  }
  
  read_csv(file_path, col_types = cols()) %>%
    select(Well, Luminescence = Mean) %>%
    mutate(Batch = fname, Plate = plate_id)
}

plate_files <- list.files(raw_data_folder, pattern = "\\.csv$", full.names = TRUE)

if (length(plate_files) == 0) {
  stop("No CSV files found in: ", raw_data_folder,
       " — check the folder path.")
}

raw_long  <- map_dfr(plate_files, read_plate)
plate_map <- read_csv(plate_map_path, col_types = cols())

## ================================================================
## 2. JOIN PLATE MAP TO RAW DATA
## ================================================================
data <- raw_long %>%
  inner_join(plate_map, by = "Well")

## Check for wells in raw data that didn't match the plate map
unmatched <- raw_long %>%
  anti_join(plate_map, by = "Well")

if (nrow(unmatched) > 0) {
  warning(nrow(unmatched), " wells in raw data have no plate map entry:\n",
          paste(unmatched$Well, collapse = ", "))
}

## ================================================================
## 3. NO NORMALISATION HERE
##    Raw luminescence is stored as-is.
##    Min-max normalisation is done in the plotting script
##    using the correct per-plate range at analysis time.
##    This avoids double-normalisation and keeps the master
##    CSV flexible for different normalisation approaches.
## ================================================================

## ================================================================
## 4. SELECT COLUMNS TO KEEP
##    Include all control flags derived in the plate map script
## ================================================================
new_rows <- data %>%
  select(
    Well,
    Batch,
    Plate,
    Construct,
    Effector,
    Replicate,
    Luminescence,            ## raw luminescence — NEW, replaces Relative_Intensity
    IsControl,
    IsNegControl,            ## NEW — candidate + PvxCP wells
    IsPosControl,            ## NEW — RxWT/Rx + PvxCP wells
    IsEffectorOnlyControl,   ## updated logic from plate map script
    any_of("OD")             ## include OD if present in plate map
  )

## ================================================================
## 5. APPEND TO MASTER FILE
## ================================================================
if (file.exists(master_path)) {
  master <- read_csv(master_path, col_types = cols())
  
  ## Check for duplicate Batch+Well combos
  already_in <- new_rows %>%
    semi_join(master, by = c("Batch", "Well"))
  
  if (nrow(already_in) > 0) {
    warning(nrow(already_in), " wells from this Batch already in master — ",
            "skipping duplicates.")
  }
  
  new_rows <- new_rows %>%
    anti_join(master, by = c("Batch", "Well"))
  
  master <- bind_rows(master, new_rows)
} else {
  master <- new_rows
}

write_csv(master, master_path)

## ================================================================
## 6. CONFIRMATION SUMMARY
## ================================================================
cat("\nMaster file now has", nrow(master), "wells across",
    n_distinct(master$Batch), "plate(s) and",
    n_distinct(master$Construct), "construct(s).\n\n")

cat("Control flag summary for THIS plate:\n")
data %>%
  count(Construct, Effector,
        IsNegControl, IsPosControl,
        IsEffectorOnlyControl, IsControl) %>%
  print(n = Inf)

cat("\nRaw luminescence range for THIS plate:\n")
cat("  Min:", min(data$Luminescence, na.rm = TRUE), "\n")
cat("  Max:", max(data$Luminescence, na.rm = TRUE), "\n")