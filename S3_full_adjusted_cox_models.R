# ============================================================
# SUPPLEMENTARY FIGURE
# FULL ADJUSTED COX MODELS
#
# A: sjTREC - recurrence-free survival
# B: sjTREC - overall survival
# C: TCRβ - recurrence-free survival
# D: TCRβ - overall survival
#
# All model covariates shown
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
out_dir <- "results/full_adjusted_cox/"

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
# 3. sjTREC DATA
# ============================================================

trec_os <- dat %>%
  filter(
    !is.na(sjTREC),
    !is.na(time_year_surgery),
    !is.na(death)
  )

trec_rfs <- dat %>%
  filter(
    !is.na(sjTREC),
    !is.na(t_rec_surgery),
    !is.na(rec)
  )


# ============================================================
# 4. TCRβ DATA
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
# 5. COX MODELS
# ============================================================

cox_trec_os <- coxph(
  Surv(time_year_surgery, death) ~
    sjTREC_group + age_surgery + Sex + Leibovich,
  data = trec_os
)

cox_trec_rfs <- coxph(
  Surv(t_rec_surgery, rec) ~
    sjTREC_group + age_surgery + Sex + Leibovich,
  data = trec_rfs
)

cox_trb_os <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_os
)

cox_trb_rfs <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_rfs
)


# ============================================================
# 6. EXTRACT COX RESULTS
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
# 7. FOREST-PLOT FUNCTION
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
# 8. TERM LABELS
# ============================================================

trec_labels <- c(
  "sjTREC_groupHigh sjTREC" = "High vs low sjTREC",
  "age_surgery" = "Age (per year)",
  "SexWoman" = "Woman vs man",
  "Leibovichintermediate" = "Leibovich: intermediate vs low",
  "Leibovichhigh" = "Leibovich: high vs low"
)

trb_labels <- c(
  "TRB_z" = "TCRβ diversity (per 1 SD)",
  "age_surgery" = "Age (per year)",
  "SexWoman" = "Woman vs man",
  "Leibovichintermediate" = "Leibovich: intermediate vs low",
  "Leibovichhigh" = "Leibovich: high vs low"
)


# ============================================================
# 9. PANELS
# ============================================================

panel_A <- make_forest(
  cox_trec_rfs,
  "A   sjTREC: recurrence-free survival",
  paste0(
    "N = ", nrow(trec_rfs),
    ", events = ", sum(trec_rfs$rec)
  ),
  trec_labels,
  "#2F6F73"
)

panel_B <- make_forest(
  cox_trec_os,
  "B   sjTREC: overall survival",
  paste0(
    "N = ", nrow(trec_os),
    ", events = ", sum(trec_os$death)
  ),
  trec_labels,
  "#2F6F73"
)

panel_C <- make_forest(
  cox_trb_rfs,
  "C   TCRβ: recurrence-free survival",
  paste0(
    "N = ",
    nrow(trb_rfs),
    ", events = ",
    sum(trb_rfs$rec)
  ),
  trb_labels,
  "#6E8FB3"
)

panel_D <- make_forest(
  cox_trb_os,
  "D   TCRβ: overall survival",
  paste0(
    "N = ",
    nrow(trb_os),
    ", events = ",
    sum(trb_os$death)
  ),
  trb_labels,
  "#6E8FB3"
)


# ============================================================
# 10. COMBINE 2 x 2
# ============================================================

figure_supp_cox <- wrap_plots(
  panel_A,
  panel_B,
  panel_C,
  panel_D,
  ncol = 2
)

figure_supp_cox


# ============================================================
# 11. SAVE
# ============================================================

ggsave(
  file.path(
    out_dir,
    "Supplementary_Figure_full_Cox_models.pdf"
  ),
  figure_supp_cox,
  width = 240,
  height = 160,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  file.path(
    out_dir,
    "Supplementary_Figure_full_Cox_models.png"
  ),
  figure_supp_cox,
  width = 240,
  height = 160,
  units = "mm",
  dpi = 600,
  bg = "white"
)
