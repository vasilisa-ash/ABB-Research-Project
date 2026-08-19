rm(list = ls())
library(tidyverse)

## ================================================================
## SETTINGS
## ================================================================
master_path     <- "master_hr_data_3dpi.csv"
pos_ctrl_plate  <- "210726_plate5"

## Effectors to include — SRE12 removed (already on control plate)
sre_effectors   <- c("SRE7", "SRE9", "SRE14", "SRE19")

okabe_ito_points <- c(
  "#E69F00", "#0072B2", "#009E73", "#D55E00",
  "#CC79A7", "#000000", "#56B4E9", "#F0E442"
)

fill_pos_ctrl      <- "#F0E0E0"   ## pale rose   — Rx+PvxCP positive control
fill_pto           <- "#F5F0E0"   ## pale yellow — effector alone
fill_scaffold      <- "#DDEEFF"   ## pale blue   — effector + scaffold

## ================================================================
## 1. LOAD DATA
## ================================================================
data <- read_csv(master_path, col_types = cols())

## ================================================================
## 2. PULL EFFECTOR CONTROL DATA
## ================================================================

## (a) Effector + PTO — effector alone
effector_pto <- data %>%
  filter(
    Construct %in% sre_effectors,
    Effector  == "PTO",
    IsEffectorOnlyControl
  )

cat("--- Effector + PTO wells ---\n")
effector_pto %>%
  count(Construct, Effector, Plate) %>%
  print(n = Inf)

## (b) Effector + RxMCS2 or RxWT/Rx
effector_scaffold <- data %>%
  filter(
    Effector  %in% sre_effectors,
    Construct %in% c("RxMCS2", "RxWT", "Rx")
  )

cat("\n--- Effector + scaffold wells ---\n")
effector_scaffold %>%
  count(Construct, Effector, Plate) %>%
  print(n = Inf)

## (c) Positive control — Rx+PvxCP from 210726_plate5
pos_ctrl_data <- data %>%
  filter(
    Plate     == pos_ctrl_plate,
    Construct %in% c("Rx", "RxWT"),
    Effector  == "PvxCP",
    IsPosControl
  )

cat("\n--- Positive control wells ---\n")
pos_ctrl_data %>%
  count(Plate, Construct, Effector) %>%
  print(n = Inf)

## ================================================================
## 3. NORMALISE PER PLATE
## ================================================================
all_plates <- c(
  unique(effector_pto$Plate),
  unique(effector_scaffold$Plate),
  unique(pos_ctrl_data$Plate)
) %>% unique()

cat("\n--- Plates involved ---\n")
print(all_plates)

plate_ranges <- data %>%
  filter(Plate %in% all_plates) %>%
  group_by(Plate) %>%
  summarise(
    plate_min = min(Luminescence, na.rm = TRUE),
    plate_max = max(Luminescence, na.rm = TRUE),
    .groups   = "drop"
  )

minmax_normalise <- function(df) {
  result <- df %>%
    left_join(plate_ranges, by = "Plate") %>%
    mutate(
      Relative_Intensity = (Luminescence - plate_min) /
        (plate_max - plate_min)
    ) %>%
    select(-plate_min, -plate_max)
  
  if (nrow(result) != nrow(df)) {
    warning("Row count changed during normalisation join!")
  }
  result
}

effector_pto_norm      <- minmax_normalise(effector_pto)
effector_scaffold_norm <- minmax_normalise(effector_scaffold)
pos_ctrl_norm          <- minmax_normalise(pos_ctrl_data)

## ================================================================
## 4. BUILD PLOT LABELS
## ================================================================
effector_pto_plot <- effector_pto_norm %>%
  mutate(
    plot_label = paste0(Construct, " alone"),
    group_type = "effector_alone",
    effector   = Construct
  )

effector_scaffold_plot <- effector_scaffold_norm %>%
  mutate(
    plot_label = paste0(Construct, "+", Effector),
    group_type = "effector_scaffold",
    effector   = Effector
  )

pos_ctrl_plot <- pos_ctrl_norm %>%
  mutate(
    plot_label = "Rx+PvxCP†",
    group_type = "pos_ctrl",
    effector   = "pos_ctrl"
  )

## ================================================================
## 5. COMBINE
## ================================================================
plot_data <- bind_rows(
  pos_ctrl_plot,
  effector_pto_plot,
  effector_scaffold_plot
) %>%
  mutate(Experiment_Date = str_extract(Batch, "^\\d{6}"))

cat("\n--- All groups in plot data ---\n")
plot_data %>%
  count(plot_label, group_type, effector) %>%
  print(n = Inf)

## ================================================================
## 6. SET FACTOR ORDER
##    Rx+PvxCP first | then each effector: alone then scaffold
## ================================================================
level_order <- c("Rx+PvxCP†")

for (eff in sre_effectors) {
  alone_label <- paste0(eff, " alone")
  if (alone_label %in% plot_data$plot_label) {
    level_order <- c(level_order, alone_label)
  }
  
  scaffold_labels <- plot_data %>%
    filter(effector == eff, group_type == "effector_scaffold") %>%
    pull(plot_label) %>%
    unique() %>%
    sort()
  level_order <- c(level_order, scaffold_labels)
}

level_order <- level_order[level_order %in% plot_data$plot_label]

## Add any unexpected labels
extra_levels <- setdiff(unique(plot_data$plot_label), level_order)
if (length(extra_levels) > 0) {
  cat("\n--- Unexpected labels ---\n")
  print(extra_levels)
  level_order <- c(level_order, extra_levels)
}

cat("\n--- Factor order ---\n")
print(level_order)

plot_data <- plot_data %>%
  mutate(plot_label = factor(plot_label, levels = level_order))

## ================================================================
## 7. FILL COLOURS
## ================================================================
group_type_lookup <- plot_data %>%
  distinct(plot_label, group_type) %>%
  mutate(plot_label = as.character(plot_label))

fill_values <- level_order %>%
  tibble(plot_label = .) %>%
  left_join(group_type_lookup, by = "plot_label") %>%
  mutate(
    fill = case_when(
      group_type == "pos_ctrl"         ~ fill_pos_ctrl,
      group_type == "effector_alone"   ~ fill_pto,
      group_type == "effector_scaffold"~ fill_scaffold,
      TRUE                             ~ "#F5F5F5"
    )
  ) %>%
  pull(fill) %>%
  setNames(level_order)

cat("\n--- Fill assignments ---\n")
print(tibble(group = names(fill_values), fill = fill_values))

## ================================================================
## 8. VERTICAL SEPARATORS between effector groups
## ================================================================
sep_positions <- c(1.5)  ## after Rx+PvxCP

running_total <- 1  ## start after pos ctrl
for (i in seq_along(sre_effectors)) {
  eff <- sre_effectors[i]
  eff_levels <- level_order[
    str_detect(level_order, paste0("^", eff)) |
      str_detect(level_order, paste0("\\+", eff, "$"))
  ]
  running_total <- running_total + length(eff_levels)
  if (i < length(sre_effectors)) {
    sep_positions <- c(sep_positions, running_total + 0.5)
  }
}

cat("\n--- Separator positions ---\n")
print(sep_positions)

## ================================================================
## 8b. STATISTICS — ANOVA + DUNNETT'S TEST
##     Compare scaffold condition vs alone within each effector group
## ================================================================
sig_labels_all <- map_dfr(sre_effectors, function(eff) {
  
  ## Get data for this effector only
  eff_data <- plot_data %>%
    filter(effector == eff) %>%
    mutate(plot_label = as.character(plot_label))
  
  alone_label <- paste0(eff, " alone")
  
  ## Need at least 2 groups
  if (n_distinct(eff_data$plot_label) < 2) {
    message("Skipping ", eff, " — only one group available")
    return(tibble())
  }
  
  if (!alone_label %in% eff_data$plot_label) {
    message("Skipping ", eff, " — no alone condition found")
    return(tibble())
  }
  
  tryCatch({
    aov_model <- aov(Relative_Intensity ~ plot_label, data = eff_data)
    
    emm <- emmeans(aov_model, ~ plot_label)
    
    dunnett_raw <- contrast(
      emm,
      method = "trt.vs.ctrl",
      ref    = alone_label,
      adjust = "dunnettx"
    )
    
    cat("\n--- Raw contrasts for", eff, "---\n")
    print(summary(dunnett_raw)$contrast)
    
    dunnett_raw %>%
      as_tibble() %>%
      mutate(
        plot_label = str_trim(
          str_remove(
            contrast,
            regex(paste0("\\s*-\\s*\\(?",
                         str_escape(alone_label),
                         "\\)?\\s*$"))
          )
        ),
        plot_label = str_trim(str_remove_all(plot_label, "[()]")),
        effector   = eff,
        sig_label  = case_when(
          is.na(p.value)  ~ NA_character_,
          p.value < 0.001 ~ "***",
          p.value < 0.01  ~ "**",
          p.value < 0.05  ~ "*",
          TRUE            ~ NA_character_
        )
      ) %>%
      filter(!is.na(sig_label))
    
  }, error = function(e) {
    message("Stats failed for ", eff, ": ", e$message)
    return(tibble())
  })
})

## Y positions
y_positions <- plot_data %>%
  group_by(plot_label) %>%
  summarise(
    y_pos   = min(quantile(Relative_Intensity, 0.95, na.rm = TRUE) * 1.06, 0.97),
    .groups = "drop"
  ) %>%
  mutate(plot_label = as.character(plot_label))

sig_labels <- sig_labels_all %>%
  left_join(y_positions, by = "plot_label") %>%
  mutate(plot_label = factor(plot_label, levels = level_order)) %>%
  filter(!is.na(plot_label), !is.na(y_pos))

cat("\n--- Significance labels to be plotted ---\n")
print(sig_labels %>% select(plot_label, p.value, sig_label, y_pos))

## ================================================================
## 9. PLOT 
## ================================================================
n_dates    <- n_distinct(plot_data$Experiment_Date)
n_groups   <- n_distinct(plot_data$plot_label)
plot_width  <- 1.4 * n_groups
plot_height <- 4.5

p <- ggplot(plot_data, aes(x = plot_label, y = Relative_Intensity)) +
  
  geom_vline(
    xintercept = sep_positions,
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
    title    = "Effector specificity controls",
    subtitle = paste0(
      "* p<0.05  ** p<0.01  *** p<0.001 vs effector alone  |  ",
      "Colours: \u25A0 Rx+PvxCP  ",
      "\u25A0 Effector alone  ",
      "\u25A0 Effector + scaffold  |  ",
      "\u2020 Rx+PvxCP from separate plate (210726)"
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
  "effector_specificity_controls_3dpi.png",
  p,
  width  = plot_width,
  height = plot_height,
  dpi    = 300
)