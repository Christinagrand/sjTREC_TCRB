# ============================================================
# SUPPLEMENTARY FIGURE S9
# TCRbeta DIVERSITY: GINI-SIMPSON VS NORMALISED SHANNON
#
# A: Full cohort - recurrence-free survival
# B: Full cohort - overall survival
# C: Intermediate/high Leibovich - recurrence-free survival
# D: Intermediate/high Leibovich - overall survival
#
# Cox models adjusted for age, sex and Leibovich risk group
# ============================================================


library(tidyverse)
library(survival)
library(broom)
library(ggtext)

# ============================================================
# 1. DIRECTORIES
# ============================================================

# Input and output directories
data_dir <- "data/"
out_dir <- "results/TRB_simpson_shannon/"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# LOAD + PREPARE
# ============================================================

dat <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
)
dat_ih <- dat %>%
  filter(
    tolower(Leibscore_gr) %in% c(
      "intermediate",
      "high"
    )
  )


# ============================================================
# COMPLETE-CASE DATA
# ============================================================

os_full <- dat %>%
  filter(
    complete.cases(
      TRB_z,
      shannon_z,
      time_year_surgery,
      death
    )
  )

rfs_full <- dat %>%
  filter(
    complete.cases(
      TRB_z,
      shannon_z,
      t_rec_surgery,
      rec
    )
  )

os_ih <- dat_ih %>%
  filter(
    complete.cases(
      TRB_z,
      shannon_z,
      time_year_surgery,
      death
    )
  )

rfs_ih <- dat_ih %>%
  filter(
    complete.cases(
      TRB_z,
      shannon_z,
      t_rec_surgery,
      rec
    )
  )


# ============================================================
# FUNCTION
# ============================================================

fit_marker <- function(
  data,
  time,
  event,
  marker,
  metric,
  outcome,
  cohort
) {
  fit <- coxph(
    as.formula(
      paste0(
        "Surv(", time, ",", event, ") ~ ",
        marker, " + age_surgery + Sex + Leibovich"
      )
    ),
    data = data
  )

  tidy(
    fit,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    filter(
      term == marker
    ) %>%
    transmute(
      Cohort = cohort,
      Outcome = outcome,
      Metric = metric,
      N = fit$n,
      Events = fit$nevent,
      HR = estimate,
      CI_low = conf.low,
      CI_high = conf.high,
      p = p.value
    )
}


# ============================================================
# FULL ANALYSES
# ============================================================

results <- bind_rows(
  # Full cohort: recurrence-free survival
  fit_marker(
    rfs_full,
    "t_rec_surgery",
    "rec",
    "TRB_z",
    "Gini-Simpson",
    "RFS",
    "Full cohort"
  ),
  fit_marker(
    rfs_full,
    "t_rec_surgery",
    "rec",
    "shannon_z",
    "Normalized Shannon",
    "RFS",
    "Full cohort"
  ),

  # Full cohort: overall survival
  fit_marker(
    os_full,
    "time_year_surgery",
    "death",
    "TRB_z",
    "Gini-Simpson",
    "OS",
    "Full cohort"
  ),
  fit_marker(
    os_full,
    "time_year_surgery",
    "death",
    "shannon_z",
    "Normalized Shannon",
    "OS",
    "Full cohort"
  ),

  # Intermediate/high: recurrence-free survival
  fit_marker(
    rfs_ih,
    "t_rec_surgery",
    "rec",
    "TRB_z",
    "Gini-Simpson",
    "RFS",
    "Intermediate/high"
  ),
  fit_marker(
    rfs_ih,
    "t_rec_surgery",
    "rec",
    "shannon_z",
    "Normalized Shannon",
    "RFS",
    "Intermediate/high"
  ),

  # Intermediate/high: overall survival
  fit_marker(
    os_ih,
    "time_year_surgery",
    "death",
    "TRB_z",
    "Gini-Simpson",
    "OS",
    "Intermediate/high"
  ),
  fit_marker(
    os_ih,
    "time_year_surgery",
    "death",
    "shannon_z",
    "Normalized Shannon",
    "OS",
    "Intermediate/high"
  )
) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c(
        "Normalized Shannon",
        "Gini-Simpson"
      )
    ),
    Panel = case_when(
      Cohort == "Full cohort" & Outcome == "RFS" ~
        paste0(
          "<b>A. Full cohort - recurrence-free survival</b><br>",
          "N = ", N, ", events = ", Events
        ),
      Cohort == "Full cohort" & Outcome == "OS" ~
        paste0(
          "<b>B. Full cohort - overall survival</b><br>",
          "N = ", N, ", events = ", Events
        ),
      Cohort == "Intermediate/high" & Outcome == "RFS" ~
        paste0(
          "<b>C. Intermediate/high - recurrence-free survival</b><br>",
          "N = ", N, ", events = ", Events
        ),
      Cohort == "Intermediate/high" & Outcome == "OS" ~
        paste0(
          "<b>D. Intermediate/high - overall survival</b><br>",
          "N = ", N, ", events = ", Events
        )
    ),
    Panel = factor(
      Panel,
      levels = unique(Panel)
    ),
    hr_label = sprintf(
      "%.2f (%.2f–%.2f)",
      HR,
      CI_low,
      CI_high
    ),
    p_label = case_when(
      p < 0.001 ~ "<0.001",
      TRUE ~ sprintf(
        "%.3f",
        p
      )
    )
  )


print(results)


# ============================================================
# POSITIONS FOR TEXT COLUMNS
# ============================================================

hr_x <- max(
  results$CI_high,
  na.rm = TRUE
) * 1.30

p_x <- hr_x * 1.95

x_upper <- p_x * 1.45


# ============================================================
# HEADER DATA
# ============================================================

header_df <- tibble(
  Panel = factor(
    levels(results$Panel),
    levels = levels(results$Panel)
  ),
  Metric = factor(
    "Normalized Shannon",
    levels = levels(results$Metric)
  )
)


# ============================================================
# FOREST PLOT
# ============================================================

fig_trb <- ggplot(
  results,
  aes(
    x = HR,
    y = Metric
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_errorbar(
    aes(
      xmin = CI_low,
      xmax = CI_high
    ),
    orientation = "y",
    width = 0.08
  ) +
  geom_point(
    size = 2.8
  ) +

  # ----------------------------------------------------------
  # HR (95% CI) column
  # ----------------------------------------------------------

  geom_text(
    aes(
      x = hr_x,
      label = hr_label
    ),
    hjust = 0,
    size = 3.5
  ) +

  # ----------------------------------------------------------
  # p value column
  # ----------------------------------------------------------

  geom_text(
    aes(
      x = p_x,
      label = p_label
    ),
    hjust = 0,
    size = 3.6
  ) +

  # ----------------------------------------------------------
  # Column headers
  # ----------------------------------------------------------

  geom_text(
    data = header_df,
    aes(
      x = hr_x,
      y = Metric,
      label = "HR (95% CI)"
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = -17.5,
    fontface = "bold",
    size = 3.6
  ) +
  geom_text(
    data = header_df,
    aes(
      x = p_x,
      y = Metric,
      label = "p value"
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = -17.5,
    fontface = "bold",
    size = 3.6
  ) +
  facet_wrap(
    ~Panel,
    ncol = 2
  ) +
  scale_x_log10(
    limits = c(
      min(
        results$CI_low,
        na.rm = TRUE
      ) * 0.8,
      x_upper
    )
  ) +
  labs(
    x = "Hazard ratio per 1 SD higher TCRβ diversity",
    y = NULL
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = ggtext::element_markdown(
      size = 13,
      lineheight = 1.4,
      hjust = 0
    ),
    axis.text.y = element_text(
      size = 12
    ),
    axis.text.x = element_text(
      size = 11
    ),
    axis.title.x = element_text(
      size = 12
    ),
    plot.margin = margin(
      t = 8,
      r = 10,
      b = 5,
      l = 5
    )
  )


fig_trb


# ============================================================
# SAVE FOREST PLOT
# ============================================================

ggsave(
  filename = file.path(
    out_dir,
    "Figure_TCRbeta_combined_sensitivity.pdf"
  ),
  plot = fig_trb,
  width = 14,
  height = 8
)

ggsave(
  filename = file.path(
    out_dir,
    "Figure_TCRbeta_combined_sensitivity.png"
  ),
  plot = fig_trb,
  width = 14,
  height = 8,
  dpi = 600
)
