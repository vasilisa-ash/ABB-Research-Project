library(tidyverse)
library(emmeans)
## ================================================================
## CLEAR MEMORY — prevents stale objects from previous runs
## interfering with this construct's analysis
## ================================================================
rm(list = ls())

## ================================================================
## SETTINGS- Rx experiments
## ================================================================
construct_to_plot  <- "Rx_CFEM"
master_path        <- "master_hr_data_3dpi.csv"
pos_ctrl_raw_names <- c("Rx", "RxWT")
neg_ctrl_effector  <- "PvxCP"
tested_effectors   <- c("SRE7", "SRE9", "SRE14", "SRE14A", "SRE19", "SRE26")

## ----------------------------------------------------------------
## PER-EXPERIMENT CONTROL OVERRIDES
## Use this when a specific experiment's standard control failed
## Key   = Batch name (Experiment_Date extracted from filename)
## Value = alternative effector to use as negative control
##         for normalisation on that date's plates
##
## Leave as empty list if no overrides needed: list()
## ----------------------------------------------------------------
neg_ctrl_display_override <- NULL   
neg_ctrl_overrides <- list()
pos_ctrl_display   <- "Rx+PvxCP"
    ## PvxCP contaminated on this date — use PTO instead
  ## add more dates here if needed:
  ## "150826" = "PTO"

## ================================================================
## SETTINGS — Sr35 experiment
## ================================================================
construct_to_plot  <- "Sr35_vLRR21"
master_path        <- "master_hr_data_4dpi.csv"
pos_ctrl_raw_names <- c("Sr35WT", "Sr35")
neg_ctrl_effector  <- "AvrSr35"
tested_effectors   <- c("AvrSr35")
pos_ctrl_display   <- "Sr35+AvrSr35"
neg_ctrl_overrides <- list()

## Add this new setting — what to call the neg ctrl box in the figure
## For Rx experiments:    "PvxCP"
## For Sr35 experiments:  "Sr35+AvrSr35"
neg_ctrl_display_override <- "Sr35+AvrSr35"

## ================================================================
## COLOURS
## ================================================================
fill_pos_ctrl  <- "#F0E0E0"   # pale rose    — Rx+PvxCP
fill_neg_ctrl  <- "#DDEEFF"   # pale blue    — PvxCP
fill_treatment <- "#D4EAD4"   # pale green   — tested effector
fill_other     <- "#F5F5F5"   # near white   — other controls

okabe_ito_points <- c(
  "#E69F00",   # orange
  "#0072B2",   # dark blue
  "#009E73",   # bluish green
  "#D55E00",   # vermillion
  "#CC79A7",   # reddish purple
  "#000000",   # black
  "#56B4E9",   # sky blue
  "#F0E442"    # yellow
)

## ================================================================
## 1. LOAD DATA
## ================================================================
data <- read_csv(master_path, col_types = cols())

dupes <- data %>% count(Plate, Well) %>% filter(n > 1)
if (nrow(dupes) > 0) {
  warning(nrow(dupes), " duplicate Plate+Well combos found — check master CSV.")
}

## ================================================================
## 2. IDENTIFY PLATES FOR THIS CONSTRUCT
## ================================================================
plates_for_construct <- data %>%
  filter(Construct == construct_to_plot) %>%
  pull(Plate) %>%
  unique()

if (length(plates_for_construct) == 0) {
  stop("No wells found for '", construct_to_plot,
       "'\nAvailable: ", paste(unique(data$Construct), collapse = ", "))
}

## ================================================================
## 3. PULL DATA SUBSETS
## ================================================================

## (a) Treatment wells
treatment_data <- data %>%
  filter(Construct == construct_to_plot)

## ================================================================
## 3. PULL DATA SUBSETS
## ================================================================

## (a) Treatment wells — KEEP AS IS
treatment_data <- data %>%
  filter(Construct == construct_to_plot)

## (b) Negative control — REPLACE WITH NEW VERSION
## Build per-plate negative control effector lookup
plate_to_batch <- data %>%
  filter(Plate %in% plates_for_construct) %>%
  distinct(Plate, Batch) %>%
  mutate(Experiment_Date = str_extract(Batch, "^\\d{6}"))

plate_neg_ctrl <- plate_to_batch %>%
  mutate(
    neg_ctrl_effector_this_plate = if (length(neg_ctrl_overrides) == 0) {
      ## No overrides at all — use default for every plate
      neg_ctrl_effector
    } else {
      ## Some overrides exist — check each plate
      case_when(
        Experiment_Date %in% names(neg_ctrl_overrides) ~
          unlist(neg_ctrl_overrides[Experiment_Date]),
        TRUE ~ neg_ctrl_effector
      )
    }
  )

cat("\n--- Negative control effector per plate ---\n")
print(plate_neg_ctrl)

neg_control_data <- map_dfr(
  seq_len(nrow(plate_neg_ctrl)),
  function(i) {
    data %>%
      filter(
        Construct == construct_to_plot,
        Plate     == plate_neg_ctrl$Plate[i],
        Effector  == plate_neg_ctrl$neg_ctrl_effector_this_plate[i]
      )
  }
)

if (nrow(neg_control_data) == 0) {
  stop("No negative control wells found — check IsNegControl column ",
       "and neg_ctrl_overrides settings.")
}

cat("\n--- Negative control wells found ---\n")
neg_control_data %>%
  count(Plate, Construct, Effector) %>%
  print(n = Inf)
## Define experiment_batches BEFORE experiment_dates
experiment_batches <- data %>%
  filter(Plate %in% plates_for_construct) %>%
  pull(Batch) %>%
  unique()

## Now experiment_dates can use it
experiment_dates <- str_extract(experiment_batches, "^\\d{6}") %>% unique()

all_plates_in_experiment <- data %>%
  filter(str_extract(Batch, "^\\d{6}") %in% experiment_dates) %>%
  pull(Plate) %>%
  unique()
## (c) Positive control — KEEP AS IS
## Widen the search for positive controls to ALL plates on same date
## not just same batch string
experiment_dates <- str_extract(experiment_batches, "^\\d{6}") %>% unique()

all_plates_in_experiment <- data %>%
  filter(str_extract(Batch, "^\\d{6}") %in% experiment_dates) %>%
  pull(Plate) %>%
  unique()


## (c) Positive control — Sr35WT + AvrSr35
pos_control_data <- data %>%
  filter(
    IsPosControl,
    Effector  == neg_ctrl_effector,       ## AvrSr35
    Construct %in% pos_ctrl_raw_names,    ## Sr35WT
    Plate %in% all_plates_in_experiment
  ) %>%
  distinct(Plate, Well, .keep_all = TRUE)

pos_ctrl_plates   <- unique(pos_control_data$Plate)
pos_ctrl_external <- !any(pos_ctrl_plates %in% plates_for_construct)

if (pos_ctrl_external) {
  message(
    "Note: Positive control is from a different plate (",
    paste(pos_ctrl_plates, collapse = ", "),
    ") — normalised independently to that plate's own range."
  )
}

if (nrow(pos_control_data) == 0) {
  warning("No positive control wells found — ",
          pos_ctrl_display, " will be omitted.")  ## <- updated message
}

## (d) Other controls — KEEP AS IS
include_effector_only_controls <- FALSE

other_control_data <- data %>%
  filter(
    IsEffectorOnlyControl,
    Plate %in% plates_for_construct,
    !str_detect(Effector,  regex("pvxcp", ignore_case = TRUE)),
    !str_detect(Construct, regex("pvxcp", ignore_case = TRUE))
  ) %>%
  { if (!include_effector_only_controls) slice(., 0) else . } %>%
  distinct(Plate, Well, .keep_all = TRUE)

## Diagnostics — KEEP AS IS
cat("\n--- Data subset summary ---\n")
cat("Treatment wells:      ", nrow(treatment_data), "\n")
cat("Neg control wells:    ", nrow(neg_control_data), "\n")
cat("Pos control wells:    ", nrow(pos_control_data),
    "(from", n_distinct(pos_control_data$Plate), "plate(s))\n")
cat("Other control wells:  ", nrow(other_control_data), "\n")

## ================================================================
## 4. MIN-MAX NORMALISATION — REPLACE WITH NEW VERSION
## ================================================================
plate_ranges <- data %>%
  filter(Plate %in% all_plates_in_experiment) %>%
  group_by(Plate) %>%
  summarise(
    plate_min = min(Luminescence, na.rm = TRUE),
    plate_max = max(Luminescence, na.rm = TRUE),
    .groups   = "drop"
  )

if (any(duplicated(plate_ranges$Plate))) {
  stop("Duplicate plates in plate_ranges — check master CSV.")
}

minmax_normalise <- function(df) {
  result <- df %>%
    left_join(plate_ranges, by = "Plate") %>%
    mutate(
      Relative_Intensity_norm = (Luminescence - plate_min) /
        (plate_max - plate_min)
    ) %>%
    select(-plate_min, -plate_max)
  
  if (nrow(result) != nrow(df)) {
    warning("Row count changed during normalisation join — ",
            nrow(df), " rows in, ", nrow(result), " rows out.")
  }
  result
}

treatment_norm   <- minmax_normalise(treatment_data)
pos_control_norm <- minmax_normalise(pos_control_data)
other_ctrl_norm  <- minmax_normalise(other_control_data)
neg_control_norm <- minmax_normalise(neg_control_data)

## ================================================================
## 5. RELABEL — REPLACE WITH NEW VERSION
## ================================================================

## Check if any plates used an override
dates_for_construct <- plate_neg_ctrl$Experiment_Date
overridden_dates    <- dates_for_construct[
  dates_for_construct %in% names(neg_ctrl_overrides)
]

if (length(overridden_dates) > 0) {
  all_override_effectors <- unique(unlist(neg_ctrl_overrides))
  if (length(all_override_effectors) == 1) {
    neg_ctrl_display_label <- all_override_effectors
  } else {
    neg_ctrl_display_label <- paste(
      c(neg_ctrl_effector, all_override_effectors),
      collapse = "/"
    )
  }
  message("Note: Using '", neg_ctrl_display_label,
          "' as negative control display label")
} else {
  ## Use override display name if provided, otherwise default to effector name
  neg_ctrl_display_label <- if (!is.null(neg_ctrl_display_override)) {
    neg_ctrl_display_override   ## "Sr35+AvrSr35" for Sr35 experiments
  } else {
    neg_ctrl_effector           ## "PvxCP" for Rx experiments
  }
}

## When an override is used, display label should just be the 
## override effector name, not "PvxCP/PTO"
if (length(overridden_dates) > 0) {
  ## If ALL plates use the same override, just show that effector name
  all_override_effectors <- unique(unlist(neg_ctrl_overrides))
  
  if (length(all_override_effectors) == 1) {
    ## All overrides use same effector — just show that name
    neg_ctrl_display_label <- all_override_effectors   ## "PTO"
  } else {
    ## Mixed overrides — show combined label
    neg_ctrl_display_label <- paste(
      c(neg_ctrl_effector, all_override_effectors),
      collapse = "/"
    )
  }
  message("Note: Using '", neg_ctrl_display_label, 
          "' as negative control display label")
} else {
  neg_ctrl_display_label <- neg_ctrl_effector   ## "PvxCP" as normal
}

## Use the custom pos ctrl label defined in settings
pos_ctrl_label <- if_else(
  pos_ctrl_external,
  paste0(pos_ctrl_display, "\u2020"),   ## "Sr35WT+AvrSr35†"
  pos_ctrl_display                       ## "Sr35WT+AvrSr35"
)

pos_control_plot <- pos_control_norm %>%
  mutate(plot_label = pos_ctrl_label, group_type = "pos_ctrl")

neg_control_plot <- neg_control_norm %>%
  mutate(plot_label = neg_ctrl_display_label, group_type = "neg_ctrl")

other_ctrl_plot <- other_ctrl_norm %>%
  mutate(
    plot_label = paste0(Construct, "+", Effector),
    group_type = "other_ctrl"
  )

## Exclude from treatment: PvxCP always, plus any override effectors
effectors_with_own_box <- c(
  neg_ctrl_effector,                        ## PvxCP always excluded
  unlist(neg_ctrl_overrides)                ## PTO excluded when used as neg ctrl
) %>% unique()

treatment_plot <- treatment_norm %>%
  filter(!Effector %in% effectors_with_own_box) %>%
  mutate(
    plot_label = Effector,
    group_type = if_else(Effector %in% tested_effectors, "treatment", "other_ctrl")
  )

treatment_plot <- treatment_norm %>%
  filter(!Effector %in% effectors_with_own_box) %>%
  mutate(
    plot_label = Effector,
    group_type = if_else(Effector %in% tested_effectors, "treatment", "other_ctrl")
  )

cat("\n--- treatment_plot effectors after exclusion ---\n")
treatment_plot %>%
  count(Construct, Effector, plot_label) %>%
  print(n = Inf)

## ================================================================
## 6. COMBINE AND SET FACTOR ORDER
## ================================================================
plot_data <- bind_rows(
  pos_control_plot,
  neg_control_plot,
  treatment_plot,
  other_ctrl_plot
) %>%
  select(
    Well, Batch, Plate, Construct, Effector,
    plot_label, group_type, Replicate,
    Relative_Intensity = Relative_Intensity_norm
  ) %>%
  group_by(plot_label) %>%
  filter(sum(!is.na(Relative_Intensity)) >= 2) %>%
  ungroup() %>%
  ## Extract date from Batch filename for legend
  mutate(Experiment_Date = str_extract(Batch, "^\\d{6}"))

other_ctrl_labels <- sort(unique(
  plot_data$plot_label[plot_data$group_type == "other_ctrl"]
))
other_ctrl_labels <- setdiff(other_ctrl_labels, tested_effectors)

effector_levels <- unique(c(
  pos_ctrl_label,
  neg_ctrl_display_label,
  tested_effectors,
  other_ctrl_labels
))
effector_levels <- effector_levels[effector_levels %in% plot_data$plot_label]

plot_data <- plot_data %>%
  mutate(plot_label = factor(plot_label, levels = effector_levels))

cat("\n--- Groups that will appear in figure ---\n")
cat(paste(effector_levels, collapse = ", "), "\n")

## ================================================================
## 7. FILL COLOURS
## ================================================================
group_type_lookup <- plot_data %>%
  distinct(plot_label, group_type) %>%
  group_by(plot_label) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(plot_label = as.character(plot_label))

fill_values <- effector_levels %>%
  tibble(plot_label = .) %>%
  left_join(group_type_lookup, by = "plot_label") %>%
  mutate(
    fill = case_when(
      group_type == "pos_ctrl"  ~ fill_pos_ctrl,
      group_type == "neg_ctrl"  ~ fill_neg_ctrl,
      group_type == "treatment" ~ fill_treatment,
      TRUE                      ~ fill_other
    )
  ) %>%
  pull(fill) %>%
  setNames(effector_levels)

cat("\n--- Box fill assignments ---\n")
print(tibble(group = names(fill_values), fill_colour = fill_values))

## ================================================================
## 8. STATISTICS — ANOVA + DUNNETT'S TEST
##    Positive control excluded from stats if from external plate
##    (different normalisation scale makes comparison invalid)
## ================================================================
anova_data <- plot_data %>%
  ## Exclude pos ctrl from stats if it's from a different plate
  { if (pos_ctrl_external) filter(., group_type != "pos_ctrl") else . } %>%
  mutate(plot_label = as.character(plot_label))

aov_model <- aov(Relative_Intensity ~ plot_label, data = anova_data)

cat("\n--- ANOVA summary ---\n")
print(summary(aov_model))

emm <- emmeans(aov_model, ~ plot_label)

## Section 8 — stats reference must match the actual plot_label
## Since neg_ctrl_display_label is now "Sr35+AvrSr35", use that
dunnett_raw <- contrast(
  emm,
  method = "trt.vs.ctrl",
  ref    = neg_ctrl_display_label,   ## "Sr35+AvrSr35" — must match plot_label exactly
  adjust = "dunnettx"
)

cat("\n--- Raw contrast names from emmeans ---\n")
print(summary(dunnett_raw)$contrast)

dunnett_contrasts <- dunnett_raw %>%
  as_tibble() %>%
  mutate(
    plot_label = str_trim(
      str_remove(contrast,
                 regex(paste0("\\s*-\\s*", neg_ctrl_display_label, "\\s*$")))
    ),
    plot_label = str_trim(str_remove_all(plot_label, "[()]")),
    sig_label  = case_when(
      is.na(p.value)  ~ NA_character_,
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ NA_character_
    )
  ) %>%
  filter(!is.na(sig_label))

cat("\n--- Extracted labels vs expected ---\n")
cat("Extracted:", paste(dunnett_contrasts$plot_label, collapse = ", "), "\n")
cat("Expected: ", paste(effector_levels, collapse = ", "), "\n")

y_positions <- plot_data %>%
  group_by(plot_label) %>%
  summarise(
    y_pos   = min(quantile(Relative_Intensity, 0.95, na.rm = TRUE) * 1.06, 0.97),
    .groups = "drop"
  ) %>%
  mutate(plot_label = as.character(plot_label))

sig_labels <- dunnett_contrasts %>%
  left_join(y_positions, by = "plot_label") %>%
  mutate(plot_label = factor(plot_label, levels = effector_levels)) %>%
  filter(!is.na(plot_label), !is.na(y_pos))

cat("\n--- Significance labels to be plotted ---\n")
print(sig_labels %>% select(plot_label, p.value, sig_label, y_pos))



## ================================================================
## 9. PLOT — optimised for small display in multi-panel figures
## ================================================================

## Build subtitle BEFORE ggplot call
## ================================================================
## 9. PLOT — compact, readable at small size
## ================================================================

pos_ctrl_note <- if (pos_ctrl_external) "\u2020 separate plate" else ""

n_dates  <- n_distinct(plot_data$Experiment_Date)
n_groups <- n_distinct(plot_data$plot_label)

## Fixed compact dimensions — wider than tall, not square
## This gives more room for x-axis labels and boxes
plot_width  <- 1.4 * n_groups   ## scales with number of groups
plot_height <- 4.5              ## fixed height — compact

p <- ggplot(plot_data, aes(x = plot_label, y = Relative_Intensity)) +
  
  geom_boxplot(
    aes(fill = plot_label),
    width         = 0.55,
    outlier.shape = NA,
    alpha         = 0.9,
    show.legend   = FALSE
  ) +
  
  geom_jitter(
    aes(color = Experiment_Date),
    width = 0.15,
    size  = 2.0,
    alpha = 0.85
  ) +
  
  geom_text(
    data        = sig_labels,
    aes(x = plot_label, y = y_pos, label = sig_label),
    inherit.aes = FALSE,
    size        = 5,
    fontface    = "bold",
    colour      = "black"
  ) +
  
  scale_fill_manual(values = fill_values) +
  
  scale_color_manual(
    values = okabe_ito_points[seq_len(n_dates)],
    name   = "Date"
  ) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(mult = c(0.02, 0.06))
  ) +
  
  scale_x_discrete(
    expand = expansion(add = 0.5)
  ) +
  
  labs(
    title    = construct_to_plot,
    subtitle = paste0(
      "* p<0.05  ** p<0.01  *** p<0.001 vs ", neg_ctrl_effector,
      if (pos_ctrl_note != "") paste0("  |  ", pos_ctrl_note) else ""
    ),
    x = NULL,
    y = "Relative Intensity (0-1)"
  ) +
  
  theme_classic(base_size = 14) +    ## increased base font size
  theme(
    ## Title — large and bold, minimal margin
    plot.title       = element_text(
      size   = 16,
      face   = "bold",
      margin = margin(b = 1)
    ),
    plot.subtitle    = element_text(
      size   = 10,
      colour = "grey40",
      margin = margin(b = 3)
    ),
    
    ## Tight margins — remove as much white space as possible
    plot.margin      = margin(t = 6, r = 2, b = 2, l = 2),
    
    ## Axis text — large enough to read at small display size
    axis.text.x      = element_text(
      angle  = 40,       ## slightly less angle = less vertical space
      hjust  = 1,
      size   = 12,
      face   = "bold"    ## bold x labels = easier to read small
    ),
    axis.text.y      = element_text(size = 11),
    axis.title.y     = element_text(
      size   = 12,
      margin = margin(r = 4)
    ),
    
    ## Legend — put it INSIDE the plot to save horizontal space
    ## positioned in the top right where there's empty space
    ## In your theme() call, replace the legend position settings with:
      
      ## Move legend outside to the right — avoids overlapping data
      legend.position        = "right",
      legend.background      = element_blank(),   ## remove box around legend
      legend.title           = element_text(size = 10, face = "bold"),
      legend.text            = element_text(size = 9),
      legend.key.size        = unit(0.35, "cm"),
      legend.margin          = margin(0, 0, 0, 0),
    )

print(p)

ggsave(
  paste0(construct_to_plot, "_HR_minmax_3dpi.png"),
  p,
  width  = plot_width,
  height = plot_height,
  dpi    = 300
)