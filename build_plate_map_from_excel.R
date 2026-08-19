## ============================================================
## BUILD PLATE MAP FROM YOUR EXCEL LAYOUT
## ============================================================
## Your Excel sheet already has condition names written directly
## into the wells (e.g. "Rx_vLRR197+SRE9 R1"). This script reads
## that layout and turns it into the same kind of long-format
## table our raw luminescence data uses, so the two can be joined
## on Well.
## ============================================================

## ============================================================
## BUILD PLATE MAP FROM YOUR EXCEL LAYOUT
## Updated to align with new normalisation + control scheme
## ============================================================

library(tidyverse)
library(readxl)

## ================================================================
## SETTINGS — change these each time
## ================================================================
excel_path  <- "infiltration_plate_layouts.xlsx"
sheet_name  <- "080826-Plate3"
skip_rows   <- 0
has_row_column <- TRUE

## ---- Define canonical names here — MUST match processing script -
## These are used for:
##   1. Identifying control well types
##   2. Standardising capitalisation
##   3. Correctly parsing effector-only wells

## ---- Define canonical names here — MUST match processing script -
pos_ctrl_constructs <- c("RxWT", "Rx")       ## <- remove PvxCP, add Rx
neg_ctrl_effector   <- "PvxCP"               ## negative control effector
filler_constructs   <- c("PTO")              ## filler constructs (not real candidates)             # filler constructs (not real candidates)
                                             # — wells where one of these is the
                                             # "construct" slot are effector-only controls
known_effectors     <- c("SRE7", "SRE9", "SRE12",
                         "SRE14", "SRE14A", "SRE19", "SRE26", "AvrSr35",
                         "PvxCP", "PTO")     # all known effectors (for sanity checks)

## ================================================================
## 1. READ EXCEL LAYOUT
## ================================================================
layout_raw <- read_excel(excel_path, sheet = sheet_name, skip = skip_rows)

if (has_row_column) {
  names(layout_raw)[1] <- "Row"
} else {
  layout_raw <- layout_raw %>%
    mutate(Row = LETTERS[1:nrow(.)], .before = 1)
}

layout_raw <- layout_raw %>%
  select(Row, any_of(as.character(1:12)))

## ================================================================
## 2. RESHAPE GRID → LONG FORMAT
## ================================================================
layout_long <- layout_raw %>%
  pivot_longer(cols = -Row, names_to = "Col", values_to = "Label") %>%
  mutate(
    Col   = as.character(as.integer(Col)),
    Well  = paste0(Row, Col),
    Label = str_trim(as.character(Label))
  ) %>%
  filter(!is.na(Label), !(Label %in% c("-", "—", "", "NA")))

## Extract and strip OD notation if present
layout_long <- layout_long %>%
  mutate(
    OD    = str_extract(Label, regex("OD\\s*[\\d.]+", ignore_case = TRUE)),
    Label = str_squish(
      str_remove(Label, regex("OD\\s*[\\d.]+\\s*", ignore_case = TRUE))
    )
  )

## ================================================================
## 3. PARSE LABEL → Construct / Effector / Replicate
## ================================================================
plate_map <- layout_long %>%
  ## Split off replicate number (e.g. "R1" at the end)
  extract(
    Label,
    into  = c("Base", "Replicate"),
    regex = "^(.*?)\\s*R(\\d+)$",
    remove = FALSE
  ) %>%
  ## Split Construct + Effector on "+"
  separate(
    Base,
    into  = c("Construct", "Effector"),
    sep   = "\\+",
    extra = "merge",
    fill  = "right"
  ) %>%
  mutate(
    Construct = str_trim(Construct),
    Effector  = str_trim(Effector),
    Replicate = as.integer(Replicate)
  )

## ================================================================
## 4. STANDARDISE CAPITALISATION
##    Fixes PVXCP / PVxCP / pvxcp → PvxCP etc.
##    Uses the canonical lists defined at the top
## ================================================================
standardise_name <- function(x, canonical_list) {
  map_chr(x, function(val) {
    if (is.na(val)) return(NA_character_)
    match_idx <- which(str_to_lower(canonical_list) == str_to_lower(val))
    if (length(match_idx) > 0) canonical_list[match_idx[1]] else val
  })
}

all_canonical <- c(pos_ctrl_constructs, neg_ctrl_effector,
                   filler_constructs, known_effectors)

plate_map <- plate_map %>%
  mutate(
    Construct = standardise_name(Construct, all_canonical),
    Effector  = standardise_name(Effector,  all_canonical)
  )

## ================================================================
## 5. DERIVE CONTROL FLAGS
##
## IsEffectorOnlyControl:
##   Wells where a filler construct (PTO) is paired with an effector
##   e.g. "SRE9+PTO" — the effector is being tested without any
##   real NLR construct. PTO is the filler, not a real candidate.
##   We swap Construct/Effector so Construct = the effector being
##   tested, and Effector = PTO (the filler).
##
## IsNegControl:
##   Any real candidate construct paired with PvxCP effector.
##   This is your new normalisation reference (= baseline, no HR).
##
## IsPosControl:
##   RxWT or Rx paired with PvxCP — known strong HR responder.
##
## IsControl:
##   TRUE for any of the above three categories.
## ================================================================
plate_map <- plate_map %>%
  mutate(
    ## Effector-only: BOTH construct and effector are known effectors
    ## e.g. SRE14+PTO — neither is a real NLR candidate
    ## Rx_vLRR14+PTO is NOT effector-only — Rx_vLRR14 is a real candidate
    IsEffectorOnlyControl = Construct %in% known_effectors &
      Effector  %in% known_effectors,
    
    ## Swap Construct/Effector for effector-only wells where
    ## PTO ended up in the Construct slot in the Excel layout
    ## e.g. "PTO+SRE14" → Construct = SRE14, Effector = PTO
    real_construct = case_when(
      IsEffectorOnlyControl & Construct %in% filler_constructs ~ Effector,  # swap
      IsEffectorOnlyControl & Effector  %in% filler_constructs ~ Construct, # already correct
      TRUE ~ Construct
    ),
    real_effector = case_when(
      IsEffectorOnlyControl & Construct %in% filler_constructs ~ Construct, # swap
      IsEffectorOnlyControl & Effector  %in% filler_constructs ~ Effector,  # already correct
      TRUE ~ Effector
    ),
    Construct = real_construct,
    Effector  = real_effector
  ) %>%
  select(-real_construct, -real_effector) %>%
  
  mutate(
    IsPosControl = Construct %in% pos_ctrl_constructs &
      Effector  == neg_ctrl_effector,
    
    IsNegControl = Effector  == neg_ctrl_effector &
      !Construct %in% pos_ctrl_constructs &
      !IsEffectorOnlyControl,
    
    IsControl = IsPosControl | IsNegControl | IsEffectorOnlyControl
  )

## ================================================================
## 6. SANITY CHECKS — read these before saving!
## ================================================================

cat("\n--- Positive controls (should be RxWT/Rx + PvxCP) ---\n")
plate_map %>%
  filter(IsPosControl) %>%
  select(Well, Label, Construct, Effector, Replicate) %>%
  print()

cat("\n--- Negative controls (candidate + PvxCP, normalisation reference) ---\n")
plate_map %>%
  filter(IsNegControl) %>%
  select(Well, Label, Construct, Effector, Replicate) %>%
  print()

cat("\n--- Effector-only controls (effector + PTO filler) ---\n")
plate_map %>%
  filter(IsEffectorOnlyControl) %>%
  select(Well, Label, Construct, Effector, Replicate) %>%
  print()

cat("\n--- Treatment wells (candidates being tested) ---\n")
plate_map %>%
  filter(!IsControl) %>%
  select(Well, Label, Construct, Effector, Replicate) %>%
  print()

cat("\n--- Parsing problems (missing Effector or Replicate) ---\n")
problems <- plate_map %>%
  filter(is.na(Effector) | is.na(Replicate))
if (nrow(problems) == 0) {
  cat("None — all wells parsed cleanly!\n")
} else {
  print(problems %>% select(Well, Label, Construct, Effector, Replicate))
}

## ================================================================
## 7. SAVE
## ================================================================
out_path <- paste0(
  str_to_lower(str_replace_all(sheet_name, "[^A-Za-z0-9]", "_")),
  "_chemi_map.csv"
)

write_csv(plate_map, out_path)
cat("\nPlate map saved to:", out_path, "\n")
cat("Total wells:", nrow(plate_map), "\n")