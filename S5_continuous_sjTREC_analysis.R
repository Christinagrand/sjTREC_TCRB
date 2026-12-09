# ============================================================
# CONTINUOUS sjTREC ANALYSIS
# OS + RFS
# Adjusted for age, sex, and Leibovich score
# ============================================================

library(tidyverse)
library(survival)
library(broom)
library(patchwork)

# ============================================================
# 1. DIRECTORIES
# ============================================================

# Input and output directories
data_dir <- "data/"
out_dir <- "results/continuous_sjTREC/"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# 2. LOAD DATA
# ============================================================

dat <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
)


# ============================================================
# 3. OS DATA
# ============================================================

os_data <- dat %>%
  filter(
    !is.na(log2_sjTREC),
    !is.na(time_year_surgery),
    !is.na(death)
  )

# ============================================================
# 4. CONTINUOUS COX - OS
# ============================================================

cox_os <- coxph(
  Surv(
    time_year_surgery,
    death
  ) ~
    log2_sjTREC +
    age_surgery +
    Sex +
    Leibovich,
  data = os_data
)


# sjTREC result only
os_result <- tidy(
  cox_os,
  exponentiate = TRUE,
  conf.int = TRUE
) %>%
  filter(
    term == "log2_sjTREC"
  ) %>%
  select(
    term,
    estimate,
    conf.low,
    conf.high,
    p.value
  )

print(
  os_result
)


# ============================================================
# 5. RFS DATA
# ============================================================

rfs_data <- dat %>%
  filter(
    !is.na(log2_sjTREC),
    !is.na(t_rec_surgery),
    !is.na(rec)
  )


cat(
  "RFS N:",
  nrow(rfs_data),
  "\n"
)

cat(
  "RFS recurrences:",
  sum(rfs_data$rec),
  "\n"
)


# ============================================================
# 6. CONTINUOUS COX - RFS
# ============================================================

cox_rfs <- coxph(
  Surv(
    t_rec_surgery,
    rec
  ) ~
    log2_sjTREC +
    age_surgery +
    Sex +
    Leibovich,
  data = rfs_data
)


summary(
  cox_rfs
)


# sjTREC result only
rfs_result <- tidy(
  cox_rfs,
  exponentiate = TRUE,
  conf.int = TRUE
) %>%
  filter(
    term == "log2_sjTREC"
  ) %>%
  select(
    term,
    estimate,
    conf.low,
    conf.high,
    p.value
  )

print(
  rfs_result
)


# ============================================================
# FOREST PLOTS - FULL MULTIVARIABLE MODELS
# Forest plot + separate HR/CI and p-value columns
# ============================================================

# ============================================================
# 7. PREPARE COX RESULTS
# ============================================================

prepare_forest_data <- function(model) {
  tidy(
    model,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    mutate(
      Variable = case_when(
        term == "log2_sjTREC" ~ "sjTREC, log2",
        term == "age_surgery" ~ "Age",
        term == "SexWoman" ~ "Sex: Woman vs man",
        term == "SexFemale" ~ "Sex: Woman vs man",
        term == "Leibovichintermediate" ~
          "Leibovich: Intermediate vs low",
        term == "Leibovichhigh" ~
          "Leibovich: High vs low",
        TRUE ~ term
      ),
      HR_CI = sprintf(
        "%.2f (%.2f–%.2f)",
        estimate,
        conf.low,
        conf.high
      ),
      P_value = case_when(
        p.value < 0.001 ~ "<0.001",
        TRUE ~ sprintf(
          "%.3f",
          p.value
        )
      )
    )
}


os_forest_data <- prepare_forest_data(
  cox_os
)

rfs_forest_data <- prepare_forest_data(
  cox_rfs
)


# ============================================================
# 8. FUNCTION TO MAKE ONE FOREST + TABLE
# ============================================================

make_forest <- function(
  df,
  title
) {
  # Keep model order, with first variable at top
  df <- df %>%
    mutate(
      Variable = factor(
        Variable,
        levels = rev(
          Variable
        )
      )
    )


  # ----------------------------------------------------------
  # FOREST PANEL
  # ----------------------------------------------------------

  p_forest <- ggplot(
    df,
    aes(
      x = estimate,
      y = Variable
    )
  ) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_errorbarh(
      aes(
        xmin = conf.low,
        xmax = conf.high
      ),
      height = 0.14,
      linewidth = 0.7
    ) +
    geom_point(
      size = 3
    ) +
    scale_x_log10() +
    labs(
      title = title,
      subtitle = if (grepl("Recurrence-free", title)) {
        paste0("N = ", cox_rfs$n, ", events = ", cox_rfs$nevent)
      } else {
        paste0("N = ", cox_os$n, ", events = ", cox_os$nevent)
      },
      x = "Hazard ratio",
      y = NULL
    ) +
    theme_classic(
      base_size = 12
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 12,
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 10,
        colour = "grey40"
      ),
      axis.text.y = element_text(
        size = 10
      ),
      axis.title.x = element_text(
        size = 10
      ),
      plot.margin = margin(
        t = 10,
        r = 10,
        b = 10,
        l = 5
      )
    )


  # ----------------------------------------------------------
  # RESULTS TABLE
  # ----------------------------------------------------------

  p_table <- ggplot(
    df,
    aes(
      y = Variable
    )
  ) +
    geom_text(
      aes(
        x = 1,
        label = HR_CI
      ),
      hjust = 0.5,
      size = 3.4
    ) +
    geom_text(
      aes(
        x = 2,
        label = P_value
      ),
      hjust = 0.5,
      size = 3.4
    ) +
    annotate(
      "text",
      x = 1,
      y = length(
        unique(
          df$Variable
        )
      ) + 0.65,
      label = "HR (95% CI)",
      fontface = "bold",
      size = 3.4
    ) +
    annotate(
      "text",
      x = 2,
      y = length(
        unique(
          df$Variable
        )
      ) + 0.65,
      label = "p value",
      fontface = "bold",
      size = 3.4
    ) +
    scale_x_continuous(
      limits = c(
        0.5,
        2.5
      )
    ) +
    scale_y_discrete(
      limits = levels(
        df$Variable
      )
    ) +
    coord_cartesian(
      clip = "off"
    ) +
    theme_void() +
    theme(
      plot.margin = margin(
        t = 10,
        r = 5,
        b = 10,
        l = 0
      )
    )


  # ----------------------------------------------------------
  # COMBINE FOREST + TABLE
  # ----------------------------------------------------------

  p_forest +
    p_table +
    plot_layout(
      widths = c(
        1.7,
        1
      )
    )
}


# ============================================================
# 9. MAKE RFS AND OS PLOTS
# ============================================================

plot_rfs <- make_forest(
  rfs_forest_data,
  "A   Recurrence-free survival"
)

plot_os <- make_forest(
  os_forest_data,
  "B   Overall survival"
)

print(
  plot_rfs
)

print(
  plot_os
)


# ============================================================
# 10. COMBINE AS SUPPLEMENTARY FIGURE
#
# A = Recurrence-free survival
# B = Overall survival
# ============================================================

combined_forest <-
  wrap_elements(
    full = plot_rfs
  ) /
    wrap_elements(
      full = plot_os
    )

print(
  combined_forest
)


ggsave(
  file.path(
    out_dir,
    "Continuous_sjTREC_full_model_forest_combined.pdf"
  ),
  plot = combined_forest,
  width = 8,
  height = 9
)

ggsave(
  file.path(
    out_dir,
    "Continuous_sjTREC_full_model_forest_combined.png"
  ),
  plot = combined_forest,
  width = 8,
  height = 9,
  dpi = 600,
  bg = "white"
)
