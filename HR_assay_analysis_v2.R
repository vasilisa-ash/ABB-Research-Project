## ============================================================
## HR ASSAY ANALYSIS v2 — faceted by construct (vLRR)
## ============================================================
## Structure of this experiment:
##   - Several vLRR constructs, each tested against a few
##     different effectors (SRE9, SRE12, AvrSr35, PvxCP, SRE23...)
##   - One shared control: RxWT + PvxCP
##   - You want: one panel per construct, one box per effector
##     within that panel, all compared back to the shared control
## ============================================================

library(tidyverse)


## ---- 0. Read the raw luminescence plates -------------------------

## Put all your raw plate CSVs in one folder. Each file = one
## plate/experiment (one "Batch"). Change this to match your
## folder name:
raw_data_folder <- "170726_infiltration_plate_5_6dpi"          # <- CHANGE THIS to your folder name
plate_map_path  <- "170726_plate_5_6dpi_chemi_map.csv"       # <- your filled-in well map

## Your imager software (CellPax) exports one row per well already,
## with columns: Image, Well, Mean — so no grid reshaping needed.
## We just rename Mean -> Luminescence and tag each file with a
## Batch name (from the filename).
##
## We don't need to manually drop the empty border wells here either
## — when we join against plate_map further down, only wells that
## exist in BOTH tables are kept, and the border wells were never
## in your plate map, so they drop out automatically.

read_plate <- function(file_path) {
  read_csv(file_path, col_types = cols()) %>%
    select(Well, Luminescence = Mean) %>%
    mutate(Batch = tools::file_path_sans_ext(basename(file_path)))
}

plate_files <- list.files(raw_data_folder, pattern = "\\.csv$", full.names = TRUE)
raw_long <- map_dfr(plate_files, read_plate)

plate_map <- read_csv(plate_map_path, col_types = cols())

data <- raw_long %>%
  inner_join(plate_map, by = "Well")


## ---- 1. Normalise, per plate/batch (see earlier explanation) ----
data <- data %>%
  group_by(Batch) %>%
  mutate(
    Relative_Intensity = (Luminescence - min(Luminescence)) /
                          (max(Luminescence) - min(Luminescence))
  ) %>%
  ungroup()


## ---- 2. Split off the control, and build the plotting table -----
control_data <- data %>% filter(IsControl)

## repeat the control's actual replicate values into every
## construct's panel, so it shows up as a reference box each time
## (this is purely for DISPLAY — the significance tests below use
## the real, un-duplicated control_data, not this repeated copy)
constructs <- data %>% filter(!IsControl) %>% pull(Construct) %>% unique()

control_repeated <- map_dfr(constructs, function(v) {
  control_data %>% mutate(Construct = v, Effector = "Control")
})

plot_data <- bind_rows(
  data %>% filter(!IsControl),
  control_repeated
) %>%
  select(Well, Batch, Construct, Effector, Replicate, Relative_Intensity)


## ---- 3. Significance tests: each Construct x Effector vs the real control
## Running BOTH Wilcoxon and a t-test side by side, rather than
## picking one — at n=3 per group it's worth seeing how much the
## choice of test itself is driving the result before you decide
## which one to report.
sig_labels <- data %>%
  filter(!IsControl) %>%
  group_by(Construct, Effector) %>%
  summarise(
    p_wilcox = tryCatch(
      wilcox.test(Relative_Intensity, control_data$Relative_Intensity)$p.value,
      error = function(e) NA_real_
    ),
    p_ttest = tryCatch(
      t.test(Relative_Intensity, control_data$Relative_Intensity)$p.value,
      error = function(e) NA_real_
    ),
    y_pos = max(Relative_Intensity, na.rm = TRUE) * 1.18,
    .groups = "drop"
  ) %>%
  mutate(
    ## turn each test's p-value into stars/ns separately, so both
    ## can be shown on the plot at once for direct comparison
    label_wilcox = case_when(
      is.na(p_wilcox)  ~ "n/a",
      p_wilcox < 0.001 ~ "***",
      p_wilcox < 0.01  ~ "**",
      p_wilcox < 0.05  ~ "*",
      TRUE             ~ "ns"
    ),
    label_ttest = case_when(
      is.na(p_ttest)  ~ "n/a",
      p_ttest < 0.001 ~ "***",
      p_ttest < 0.01  ~ "**",
      p_ttest < 0.05  ~ "*",
      TRUE            ~ "ns"
    ),
    ## combined label shown on the plot, e.g. "W: ns / T: **"
    label = paste0("W: ", label_wilcox, "\nT: ", label_ttest)
  )

## Quick look at both side by side before plotting:
print(sig_labels %>% select(Construct, Effector, p_wilcox, p_ttest, label_wilcox, label_ttest))


## ---- 4. Plot: facet by Construct, x-axis = Effector --------------
p <- ggplot(plot_data, aes(x = Effector, y = Relative_Intensity)) +
  geom_boxplot(
    aes(fill = Effector == "Control"),
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.9,
    show.legend = FALSE
  ) +
  geom_jitter(
    aes(color = Batch),
    width = 0.15,
    size = 1.8,
    alpha = 0.8
  ) +
  geom_text(
    data = sig_labels,
    aes(x = Effector, y = y_pos, label = label),
    inherit.aes = FALSE,
    size = 3,
    lineheight = 0.9
  ) +
  facet_wrap(~ Construct, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c(`TRUE` = "grey80", `FALSE` = "#8DA0CB")) +
  labs(
    title = "HR Intensity by construct and effector",
    x = NULL,
    y = "Relative Intensity (0-1)"
  ) +
  guides(color = "none") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )


print(p)

ggsave("170726_plate5_6dpi_chemi_figure.png", p, width = 12, height = 5, dpi = 300)
