# ============================================================
# SUPPLEMENTARY FIGURE S12
# NEUTROPHIL-ADJUSTED COX MODELS
#
# A: sjTREC - recurrence-free survival
# B: sjTREC - overall survival
# C: TCRbeta diversity - recurrence-free survival
# D: TCRbeta diversity - overall survival
#
# Comparison of models with and without neutrophil adjustment
# All models adjusted for age, sex and Leibovich risk group
# ============================================================

library(tidyverse)
library(survival)
library(broom)
library(patchwork)

# ============================================================
# 1. DIRECTORIES + COLOURS
# ============================================================

# Input and output directories
data_dir <- "data/"
out_dir <- "results/neutrophil_adjusted_cox/"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# sjTREC colour
col_high <- "#2F6F73"

# TCRbeta colour
col_trb <- "#6E8FB3"

# ============================================================
# 2. LOAD + PREPARE
# ============================================================

dat <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
)



# ============================================================
# 3. sjTREC OS DATA
# ============================================================


os_data <- dat %>%
  filter(
    !is.na(sjTREC_group),
    !is.na(time_year_surgery),
    !is.na(death),
    !is.na(Pop1_DSkemaNeutrofileGranulocyt)
  )


# ============================================================
# 4. sjTREC TIME-TO-RECURRENCE DATA
# ============================================================

rfs_data <- dat %>%
  filter(
    !is.na(sjTREC_group),
    !is.na(t_rec_surgery),
    !is.na(rec),
    !is.na(Pop1_DSkemaNeutrofileGranulocyt)
  )


# ============================================================
# 5. ADJUSTED sjTREC COX MODELS
# ============================================================

# Without neutrophils
cox_os_no_neut <- coxph(
  Surv(time_year_surgery, death) ~
    sjTREC_group + age_surgery + Sex + Leibovich,
  data = os_data
)

cox_rfs_no_neut <- coxph(
  Surv(t_rec_surgery, rec) ~
    sjTREC_group + age_surgery + Sex + Leibovich,
  data = rfs_data
)

# With neutrophils
cox_os <- coxph(
  Surv(time_year_surgery, death) ~
    sjTREC_group + age_surgery + Sex + Leibovich + Pop1_DSkemaNeutrofileGranulocyt,
  data = os_data
)

cox_rfs <- coxph(
  Surv(t_rec_surgery, rec) ~
    sjTREC_group + age_surgery + Sex + Leibovich + Pop1_DSkemaNeutrofileGranulocyt,
  data = rfs_data
)

# ============================================================
# 6. sjTREC COX RESULTS
# ============================================================

forest_dat <- bind_rows(
  tidy(cox_rfs_no_neut, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "sjTREC_groupHigh sjTREC") %>%
    mutate(Outcome = "RFS", Model = "Without neutrophils"),
  tidy(cox_rfs, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "sjTREC_groupHigh sjTREC") %>%
    mutate(Outcome = "RFS", Model = "With neutrophils"),
  tidy(cox_os_no_neut, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "sjTREC_groupHigh sjTREC") %>%
    mutate(Outcome = "OS", Model = "Without neutrophils"),
  tidy(cox_os, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "sjTREC_groupHigh sjTREC") %>%
    mutate(Outcome = "OS", Model = "With neutrophils")
) %>%
  mutate(
    Biomarker = "sjTREC",
    N = if_else(Outcome == "RFS", cox_rfs$n, cox_os$n),
    Events = if_else(Outcome == "RFS", cox_rfs$nevent, cox_os$nevent)
  )

# ============================================================
# 7. TRB OS + TIME-TO-RECURRENCE ANALYSIS DATA
# ============================================================

trb_os <- dat %>%
  filter(
    !is.na(TRB_z),
    !is.na(time_year_surgery),
    !is.na(death),
    !is.na(Pop1_DSkemaNeutrofileGranulocyt)
  )


trb_rfs <- dat %>%
  filter(
    !is.na(TRB_z),
    !is.na(t_rec_surgery),
    !is.na(rec),
    !is.na(Pop1_DSkemaNeutrofileGranulocyt)
  )


# ============================================================
# 8. CONTINUOUS TRB COX MODELS
# ============================================================

# Without neutrophils
cox_trb_os_no_neut <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_os
)

cox_trb_rfs_no_neut <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_rfs
)

# With neutrophils
cox_trb_os <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + age_surgery + Sex + Leibovich + Pop1_DSkemaNeutrofileGranulocyt,
  data = trb_os
)

cox_trb_rfs <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + age_surgery + Sex + Leibovich + Pop1_DSkemaNeutrofileGranulocyt,
  data = trb_rfs
)

# ============================================================
# 9. TCRbeta COX RESULTS
# ============================================================

trb_forest_dat <- bind_rows(
  tidy(cox_trb_rfs_no_neut, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "TRB_z") %>%
    mutate(Outcome = "RFS", Model = "Without neutrophils"),
  tidy(cox_trb_rfs, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "TRB_z") %>%
    mutate(Outcome = "RFS", Model = "With neutrophils"),
  tidy(cox_trb_os_no_neut, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "TRB_z") %>%
    mutate(Outcome = "OS", Model = "Without neutrophils"),
  tidy(cox_trb_os, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "TRB_z") %>%
    mutate(Outcome = "OS", Model = "With neutrophils")
) %>%
  mutate(
    Biomarker = "TCRbeta",
    N = if_else(Outcome == "RFS", cox_trb_rfs$n, cox_trb_os$n),
    Events = if_else(Outcome == "RFS", cox_trb_rfs$nevent, cox_trb_os$nevent)
  )


# ============================================================
# CLEAN FOUR-PANEL FOREST PLOT
# ============================================================
plot_data <- bind_rows(
  forest_dat,
  trb_forest_dat
)
# Format results for the text column
plot_data <- plot_data %>%
  mutate(
    stat_text = paste0(
      sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      "\n",
      if_else(
        p.value < 0.001,
        "p < 0.001",
        sprintf("p = %.3f", p.value)
      )
    )
  )

# Create one panel containing a forest plot and a text column
make_panel <- function(d, panel_title, colour) {
  d <- d %>%
    mutate(
      Model = factor(
        Model,
        levels = c("With neutrophils", "Without neutrophils")
      )
    )

  # Forest plot
  p_forest <- ggplot(
    d,
    aes(x = estimate, y = Model)
  ) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      colour = "grey65"
    ) +
    geom_errorbar(
      aes(xmin = conf.low, xmax = conf.high),
      orientation = "y",
      width = 0.08,
      linewidth = 0.8,
      colour = colour
    ) +
    geom_point(
      size = 2.8,
      colour = colour
    ) +
    scale_x_log10(
      limits = c(0.15, 2)
    ) +
    labs(
      x = "Hazard ratio",
      y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 8),
      axis.title.x = element_text(size = 9),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
    )

  # Separate statistics column
  p_text <- ggplot(
    d,
    aes(x = 0, y = Model)
  ) +
    geom_text(
      aes(label = stat_text),
      hjust = 0,
      size = 3,
      lineheight = 1.2
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    theme_void() +
    theme(
      plot.margin = margin(5, 2, 5, 2)
    )

  # Combine the two parts
  wrap_elements(
    full = wrap_plots(
      p_forest,
      p_text,
      nrow = 1,
      widths = c(1.4, 1)
    ) +
      plot_annotation(
        title = panel_title,
        subtitle = paste0(
          "N = ", unique(d$N),
          ", events = ", unique(d$Events)
        ),
        theme = theme(
          plot.title = element_text(
            face = "bold",
            size = 11,
            hjust = 0.2
          ),
          plot.subtitle = element_text(
            size = 10,
            colour = "grey40",
            hjust = 0.2
          )
        )
      )
  )
}

# ============================================================
# CREATE FOUR PANELS
# ============================================================

panel_A <- make_panel(
  filter(plot_data, Biomarker == "sjTREC", Outcome == "RFS"),
  "A   sjTREC: RFS",
  col_high
)

panel_B <- make_panel(
  filter(plot_data, Biomarker == "sjTREC", Outcome == "OS"),
  "B   sjTREC: OS",
  col_high
)

panel_C <- make_panel(
  filter(plot_data, Biomarker == "TCRbeta", Outcome == "RFS"),
  "C   TCRβ: RFS",
  col_trb
)

panel_D <- make_panel(
  filter(plot_data, Biomarker == "TCRbeta", Outcome == "OS"),
  "D   TCRβ: OS",
  col_trb
)

bottom_row <- (panel_A | panel_B) /
  (panel_C | panel_D)

bottom_row


# ============================================================
# 10. SAVE FIGURE
# ============================================================
ggsave(
  file.path(out_dir, "cox_neutrophile.pdf"),
  bottom_row,
  width = 300,
  height = 120,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "cox_neutrophile.png"),
  bottom_row,
  width = 300,
  height = 120,
  units = "mm",
  dpi = 600,
  bg = "white"
)
