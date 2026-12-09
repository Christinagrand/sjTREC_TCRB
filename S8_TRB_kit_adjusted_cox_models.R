# ============================================================
# SUPPLEMENTARY FIGURE S8
# TCRbeta DIVERSITY: KIT-ADJUSTED COX MODELS
#
# A: TCRbeta diversity - recurrence-free survival
# B: TCRbeta diversity - overall survival
#
# Adjusted for age, sex, Leibovich risk group and sequencing kit
# ============================================================

library(tidyverse)
library(survival)
library(patchwork)
library(grid)

# ============================================================
# 1. DIRECTORIES
# ============================================================

# Input and output directories
data_dir <- "data/"
out_dir <- "results/TRB_kit_adjusted_cox/"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2. LOAD + PREPARE
# ============================================================

dat <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
)

# ============================================================
# 3. TCRβ DATA
# ============================================================

trb_os <- dat %>%
  filter(
    !is.na(TRB_z),
    !is.na(time_year_surgery),
    !is.na(death)
  )

trb_rfs <- dat %>%
  filter(
    !is.na(TRB_z),
    !is.na(t_rec_surgery),
    !is.na(rec)
  )


# ============================================================
# 4. COX MODELS
# ============================================================

cox_trb_os <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + age_surgery + Sex + Leibovich + kit,
  data = trb_os
)

cox_trb_rfs <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + age_surgery + Sex + Leibovich + kit,
  data = trb_rfs
)


# ============================================================
# 5. EXTRACT COX RESULTS
# ============================================================

extract_cox <- function(fit) {
  s <- summary(fit)

  coef_df <- as.data.frame(
    s$coefficients
  )

  ci_df <- as.data.frame(
    s$conf.int
  )

  tibble(
    term = rownames(coef_df),
    HR = coef_df[["exp(coef)"]],
    low = ci_df[["lower .95"]],
    high = ci_df[["upper .95"]],
    p = coef_df[["Pr(>|z|)"]]
  )
}


# ============================================================
# 6. FOREST-PLOT FUNCTION
# ============================================================

make_forest <- function(
  fit,
  title,
  subtitle,
  term_labels,
  colour
) {
  d <- extract_cox(fit) %>%
    mutate(
      label = recode(
        term,
        !!!term_labels
      ),
      result = if_else(
        p < 0.001,
        sprintf(
          "%.2f (%.2f–%.2f), p < 0.001",
          HR,
          low,
          high
        ),
        sprintf(
          "%.2f (%.2f–%.2f), p = %.3f",
          HR,
          low,
          high,
          p
        )
      ),
      y = rev(
        seq_len(
          n()
        )
      )
    )

  forest <- ggplot(
    d,
    aes(
      x = HR,
      y = y
    )
  ) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      colour = "grey60",
      linewidth = 0.4
    ) +
    geom_segment(
      aes(
        x = low,
        xend = high,
        yend = y
      ),
      linewidth = 0.65,
      colour = colour
    ) +
    geom_point(
      size = 2.4,
      colour = colour
    ) +
    scale_x_log10() +
    scale_y_continuous(
      breaks = d$y,
      labels = d$label,
      limits = c(
        0.5,
        max(d$y) + 0.5
      )
    ) +
    labs(
      x = "Hazard ratio",
      y = NULL
    ) +
    theme_classic(
      base_size = 9
    ) +
    theme(
      axis.text.y = element_text(
        size = 7.5,
        colour = "black"
      ),
      axis.text.x = element_text(
        size = 7,
        colour = "black"
      ),
      axis.title.x = element_text(
        size = 8
      ),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(
        2,
        2,
        2,
        2
      )
    )

  text <- ggplot(
    d,
    aes(
      x = 0,
      y = y
    )
  ) +
    geom_text(
      aes(
        label = result
      ),
      hjust = 0,
      size = 2.5
    ) +
    annotate(
      "text",
      x = 0,
      y = max(d$y) + 0.35,
      label = "HR (95% CI), p value",
      hjust = 0,
      fontface = "bold",
      size = 2.6
    ) +
    scale_x_continuous(
      limits = c(
        0,
        1
      )
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        max(d$y) + 0.5
      )
    ) +
    coord_cartesian(
      clip = "off"
    ) +
    theme_void()

  inside <- wrap_plots(
    forest,
    text,
    nrow = 1,
    widths = c(
      1.35,
      1
    )
  ) +
    plot_annotation(
      title = title,
      subtitle = subtitle,
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 10
        ),
        plot.subtitle = element_text(
          size = 7.5,
          colour = "grey35"
        )
      )
    )

  wrap_elements(
    full = inside
  )
}


# ============================================================
# 7. TERM LABELS
# ============================================================

trb_labels <- c(
  "TRB_z" = "TCRβ diversity (per 1 SD)",
  "age_surgery" = "Age (per year)",
  "SexWoman" = "Woman vs man",
  "Leibovichintermediate" = "Leibovich: intermediate vs low",
  "Leibovichhigh" = "Leibovich: high vs low",
  "kitKit 2" = "Kit 2 vs Kit 1"
)


# ============================================================
# 8. TCRβ ONLY - KIT-ADJUSTED COX MODELS
# ============================================================

panel_trb_A <- make_forest(
  cox_trb_rfs,
  "A   TCRβ: recurrence-free survival",
  paste0(
    "N = ",
    nrow(trb_rfs),
    ", events = ",
    sum(trb_rfs$rec)
  ),
  trb_labels,
  "#6E8FB3"
)

panel_trb_B <- make_forest(
  cox_trb_os,
  "B   TCRβ: overall survival",
  paste0(
    "N = ",
    nrow(trb_os),
    ", events = ",
    sum(trb_os$death)
  ),
  trb_labels,
  "#6E8FB3"
)

figure_trb_kit <- wrap_plots(
  panel_trb_A,
  panel_trb_B,
  ncol = 2
)

figure_trb_kit

ggsave(
  file.path(
    out_dir,
    "Supplementary_Figure_TRB_kit_adjusted_Cox.pdf"
  ),
  figure_trb_kit,
  width = 260,
  height = 85,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  file.path(
    out_dir,
    "Supplementary_Figure_TRB_kit_adjusted_Cox.png"
  ),
  figure_trb_kit,
  width = 260,
  height = 85,
  units = "mm",
  dpi = 600,
  bg = "white"
)
