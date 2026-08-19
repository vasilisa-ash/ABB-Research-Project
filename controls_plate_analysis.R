rm(list = ls())
library(tidyverse)
library(emmeans)

## ================================================================
## SETTINGS
## ================================================================
controls_plate_id    <- "030826_plate10"
pos_ctrl_plate_id    <- "110826_3dpi_5(Chemiluminescence)_well_measurements"
master_path          <- "master_hr_data_3dpi.csv"
stats_reference      <- "RxWT+PTO"

okabe_ito_points <- c(
  "#E69F00", "#0072B2", "#009E73", "#D55E00",
  "#CC79A7", "#000000", "#56B4E9", "#F0E442"
)

fill_rx       <- "#F0E0E0"   ## pale rose   — Rx system
fill_sr35     <- "#DDEEFF"   ## pale blue   — Sr35 system
fill_effector <- "#F5F0E0"   ## pale yellow — effector only

## ================================================================
## 1. LOAD DATA
## ================================================================
data <- read_csv(master_path, col_types = cols())

## ================================================================
## 2. PULL CONTROLS PLATE DATA
##    Exclude old contaminated PvxCP wells
## ================================================================
## (Section 2) — exclude ALL PvxCP conditions from controls plate
plate_data_main <- data %>%
  filter(
    Plate     == controls_plate_id,
    Effector  != "PvxCP",    ## removes RxMCS2+PvxCP
    Construct != "PvxCP"     ## removes PvxCP+PTO
  )

## Verify nothing PvxCP-related remains
cat("--- PvxCP conditions remaining (should be 0) ---\n")
plate_data_main %>%
  filter(Effector == "PvxCP" | Construct == "PvxCP") %>%
  count(Construct, Effector) %>%
  print()

## ================================================================
## 3. PULL CONDITIONS FROM 110826 PLATE
##    - Rx+PvxCP          → positive control
##    - RxMCS2+PvxCP      → negative control (replacement for contaminated)
##    - PvxCP+PTO         → effector-only control (replacement for contaminated)
## ================================================================
pos_ctrl_data <- data %>%
  filter(
    Plate == pos_ctrl_plate_id,
    (Construct %in% c("Rx", "RxWT") & Effector == "PvxCP") |  ## pos ctrl
      (Construct == "RxMCS2"          & Effector == "PvxCP") |  ## neg ctrl
      (Construct == "PvxCP"           & Effector == "PTO")       ## effector only
  )

## Verify what was pulled
cat("\n--- Conditions pulled from 110826 plate ---\n")
pos_ctrl_data %>%
  count(Plate, Construct, Effector) %>%
  print(n = Inf)

## ================================================================
## 4. NORMALISE EACH PLATE TO ITS OWN RANGE
## ================================================================

## Controls plate range — calculated from ALL wells on that plate
## including the contaminated ones (they set the true plate range)
## so we use the full plate for range calculation
controls_plate_full <- data %>%
  filter(Plate == controls_plate_id)

ctrl_min <- min(controls_plate_full$Luminescence, na.rm = TRUE)
ctrl_max <- max(controls_plate_full$Luminescence, na.rm = TRUE)

cat("\n--- Controls plate luminescence range ---\n")
cat("Min:", ctrl_min, "Max:", ctrl_max, "\n")

plate_data_main <- plate_data_main %>%
  mutate(
    Relative_Intensity = (Luminescence - ctrl_min) /
      (ctrl_max - ctrl_min),
    source_plate = "controls_plate"
  )

## Positive control plate range
pos_ctrl_plate_full <- data %>%
  filter(Plate == pos_ctrl_plate_id)

pos_min <- min(pos_ctrl_plate_full$Luminescence, na.rm = TRUE)
pos_max <- max(pos_ctrl_plate_full$Luminescence, na.rm = TRUE)

cat("\n--- Positive control plate luminescence range ---\n")
cat("Min:", pos_min, "Max:", pos_max, "\n")

pos_ctrl_data <- pos_ctrl_data %>%
  mutate(
    Relative_Intensity = (Luminescence - pos_min) /
      (pos_max - pos_min),
    source_plate = "pos_ctrl_plate"
  )

## ================================================================
## 5. BUILD PLOT LABELS AND GROUP TYPES
## ================================================================
pos_ctrl_data <- pos_ctrl_data %>%
  mutate(
    plot_label = case_when(
      Construct %in% c("Rx", "RxWT") & Effector == "PvxCP" ~ "Rx+PvxCP†",
      Construct == "RxMCS2"          & Effector == "PvxCP" ~ "RxMCS2+PvxCP†",
      Construct == "PvxCP"           & Effector == "PTO"   ~ "PvxCP+PTO†",
      TRUE ~ paste0(Construct, "+", Effector)
    ),
    group_type = case_when(
      Construct %in% c("Rx", "RxWT", "RxMCS2") ~ "rx_system",
      Construct == "PvxCP"                      ~ "effector_only",
      TRUE                                      ~ "other"
    ),
    source_plate = "pos_ctrl_plate"
  )

## ================================================================
## 6. COMBINE
## ================================================================
plot_data <- bind_rows(plate_data_main, pos_ctrl_data) %>%
  mutate(Experiment_Date = str_extract(Batch, "^\\d{6}"))

cat("\n--- All groups in combined plot data ---\n")
plot_data %>%
  count(plot_label, group_type, source_plate) %>%
  print(n = Inf)

## ================================================================
## 7. SET FACTOR ORDER
##    Rx system | Sr35 system | Effector only
## ================================================================
level_order <- c(
  ## Rx system
  "Rx+PvxCP†",
  "RxWT+PTO",
  "RxWT+SRE12",
  "RxMCS2+PvxCP†",    ## <- replacement from 110826
  "RxMCS2+PTO",
  "RxMCS2+AvrSr35",
  
  ## Sr35 system
  "Sr35WT+AvrSr35",
  "Sr35WT+PTO",
  "Sr35WT+SRE12",
  
  ## Effector only
  "AvrSr35+PTO",
  "PvxCP+PTO†",        ## <- replacement from 110826
  "SRE12+PTO",
  "PTO alone"
)

## Keep only levels present in data
level_order <- level_order[level_order %in% plot_data$plot_label]

## Add any unexpected labels at end
extra_levels <- setdiff(unique(plot_data$plot_label), level_order)
if (length(extra_levels) > 0) {
  cat("\n--- Unexpected labels added at end ---\n")
  print(extra_levels)
  level_order <- c(level_order, extra_levels)
}

plot_data <- plot_data %>%
  mutate(plot_label = factor(plot_label, levels = level_order))

## ================================================================
## 8. FILL COLOURS
## ================================================================
group_type_lookup <- plot_data %>%
  distinct(plot_label, group_type) %>%
  mutate(plot_label = as.character(plot_label))

fill_values <- level_order %>%
  tibble(plot_label = .) %>%
  left_join(group_type_lookup, by = "plot_label") %>%
  mutate(
    fill = case_when(
      group_type == "rx_system"     ~ fill_rx,
      group_type == "sr35_system"   ~ fill_sr35,
      group_type == "effector_only" ~ fill_effector,
      TRUE                          ~ "#F5F5F5"
    )
  ) %>%
  pull(fill) %>%
  setNames(level_order)

cat("\n--- Fill assignments ---\n")
print(tibble(group = names(fill_values), fill = fill_values))

## ================================================================
## 9. STATISTICS — ANOVA + DUNNETT'S vs RxWT+PTO
##    Exclude external positive control from stats
##    (different plate = different normalisation scale)
## ================================================================
anova_data <- plot_data %>%
  filter(source_plate == "controls_plate") %>%  ## exclude external pos ctrl
  mutate(plot_label = as.character(plot_label))

if (!stats_reference %in% anova_data$plot_label) {
  stop("Reference '", stats_reference, "' not found.\nAvailable: ",
       paste(unique(anova_data$plot_label), collapse = ", "))
}

aov_model <- aov(Relative_Intensity ~ plot_label, data = anova_data)

cat("\n--- ANOVA summary ---\n")
print(summary(aov_model))

emm <- emmeans(aov_model, ~ plot_label)

dunnett_raw <- contrast(
  emm,
  method = "trt.vs.ctrl",
  ref    = stats_reference,
  adjust = "dunnettx"
)

cat("\n--- Raw contrast names ---\n")
print(summary(dunnett_raw)$contrast)

dunnett_contrasts <- dunnett_raw %>%
  as_tibble() %>%
  mutate(
    plot_label = str_trim(
      str_remove(
        contrast,
        regex(paste0("\\s*-\\s*\\(?",
                     str_escape(stats_reference),
                     "\\)?\\s*$"))
      )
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

y_positions <- plot_data %>%
  group_by(plot_label) %>%
  summarise(
    y_pos   = min(quantile(Relative_Intensity, 0.95, na.rm = TRUE) * 1.06, 0.97),
    .groups = "drop"
  ) %>%
  mutate(plot_label = as.character(plot_label))

sig_labels <- dunnett_contrasts %>%
  left_join(y_positions, by = "plot_label") %>%
  mutate(plot_label = factor(plot_label, levels = level_order)) %>%
  filter(!is.na(plot_label), !is.na(y_pos))

cat("\n--- Significance labels to be plotted ---\n")
print(sig_labels %>% select(plot_label, p.value, sig_label, y_pos))

## ================================================================
## 10. PLOT
## ================================================================
n_dates    <- n_distinct(plot_data$Experiment_Date)
n_groups   <- n_distinct(plot_data$plot_label)
plot_width  <- 1.4 * n_groups
plot_height <- 4.5

## Calculate separator positions
rx_levels   <- level_order[level_order %in%
                             plot_data$plot_label[plot_data$group_type == "rx_system"]]
sr35_levels <- level_order[level_order %in%
                             plot_data$plot_label[plot_data$group_type == "sr35_system"]]

sep1 <- length(rx_levels) + 0.5
sep2 <- length(rx_levels) + length(sr35_levels) + 0.5

p <- ggplot(plot_data, aes(x = plot_label, y = Relative_Intensity)) +
  
  geom_vline(
    xintercept = c(sep1, sep2),
    linetype   = "dotted",
    colour     = "grey70",
    linewidth  = 0.4
  ) +
  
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
  
  scale_x_discrete(expand = expansion(add = 0.5)) +
  
  labs(
    title    = "HR assay controls",
    subtitle = paste0(
      "* p<0.05  ** p<0.01  *** p<0.001 vs ", stats_reference, "  |  ",
      "Colours: \u25A0 Rx system  \u25A0 Sr35 system  \u25A0 Effector only  |  ",
      "\u2020 Rx+PvxCP from separate plate (", 
      str_extract(pos_ctrl_plate_id, "^\\d{6}"),
      ", independent normalisation)"
    ),
    x = NULL,
    y = "Relative Intensity (0-1)"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    plot.title    = element_text(size = 16, face = "bold", margin = margin(b = 1)),
    plot.subtitle = element_text(size = 8,  colour = "grey40", margin = margin(b = 3)),
    plot.margin   = margin(t = 6, r = 2, b = 2, l = 2),
    axis.text.x   = element_text(angle = 40, hjust = 1, size = 11, face = "bold"),
    axis.text.y   = element_text(size = 10),
    axis.title.y  = element_text(size = 11, margin = margin(r = 4)),
    legend.position   = "right",
    legend.background = element_blank(),
    legend.title      = element_text(size = 10, face = "bold"),
    legend.text       = element_text(size = 9),
    legend.key.size   = unit(0.35, "cm"),
    legend.margin     = margin(0, 0, 0, 0)
  )

print(p)

ggsave(
  "HR_controls_plate_3dpi.png",
  p,
  width  = plot_width,
  height = plot_height,
  dpi    = 300
)