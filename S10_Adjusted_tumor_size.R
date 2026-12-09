# ============================================================
# SUPPLEMENTARY FIGURE S10
# TUMOUR SIZE-ADJUSTED COX MODELS
#
# A: sjTREC - recurrence-free and overall survival
# B: TCRbeta diversity - recurrence-free and overall survival
#
# Adjusted for age, sex, Leibovich risk group and tumour size
# ============================================================

library(tidyverse)
library(survival)
library(survminer)
library(broom)
library(patchwork)
library(grid)

# ============================================================
# 1. DIRECTORIES + COLOURS
# ============================================================

# Input and output directories
data_dir <- "data/"
out_dir <- "results/tumor_size_adjusted_cox/"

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
    !is.na(tumor_size_mm)
  )


# ============================================================
# 4. sjTREC TIME-TO-RECURRENCE DATA
# ============================================================

rfs_data <- dat %>%
  filter(
    !is.na(sjTREC_group),
    !is.na(t_rec_surgery),
    !is.na(rec),
    !is.na(tumor_size_mm)
  )


# ============================================================
# 5. ADJUSTED sjTREC COX MODELS
# ============================================================

cox_os <- coxph(
  Surv(
    time_year_surgery,
    death
  ) ~
    sjTREC_group +
    age_surgery +
    Sex +
    Leibovich +
    tumor_size_mm,
  data = os_data
)


cox_rfs <- coxph(
  Surv(
    t_rec_surgery,
    rec
  ) ~
    sjTREC_group +
    age_surgery +
    Sex +
    Leibovich +
    tumor_size_mm,
  data = rfs_data
)

# ============================================================
# 6. PANEL A: sjTREC COX
# ============================================================

forest_dat <- bind_rows(
  tidy(
    cox_rfs,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    filter(
      term == "sjTREC_groupHigh sjTREC"
    ) %>%
    mutate(
      Outcome = "Recurrence-free survival"
    ),
  tidy(
    cox_os,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    filter(
      term == "sjTREC_groupHigh sjTREC"
    ) %>%
    mutate(
      Outcome = "Overall survival"
    )
) %>%
  mutate(
    Outcome = factor(
      Outcome,
      levels = c(
        "Overall survival",
        "Recurrence-free survival"
      )
    ),
    hr_text = sprintf(
      "%.2f (%.2f–%.2f)",
      estimate,
      conf.low,
      conf.high
    ),
    p_text = if_else(
      p.value < 0.001,
      "p < 0.001",
      sprintf(
        "p = %.3f",
        p.value
      )
    ),

    # Put HR/CI and p-value on separate lines
    stat_text = paste0(
      hr_text,
      "\n",
      p_text
    )
  )


print(
  forest_dat %>%
    select(
      Outcome,
      estimate,
      conf.low,
      conf.high,
      p.value
    )
)


# ------------------------------------------------------------
# Panel C: forest part
# ------------------------------------------------------------

forest_plot <- ggplot(
  forest_dat,
  aes(
    x = estimate,
    y = Outcome
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.4,
    colour = "grey60"
  ) +
  geom_errorbar(
    aes(
      xmin = conf.low,
      xmax = conf.high
    ),
    height = 0.08,
    linewidth = 0.7,
    colour = col_high
  ) +
  geom_point(
    size = 2.6,
    colour = col_high
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio",
    y = NULL
  ) +
  theme_classic(
    base_size = 9
  ) +
  theme(
    axis.text.y = element_text(
      size = 8,
      colour = "black"
    ),
    axis.text.x = element_text(
      size = 7.5,
      colour = "black"
    ),
    axis.title.x = element_text(
      size = 8.5
    ),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      2,
      3,
      2,
      2
    )
  )


# ------------------------------------------------------------
# Panel C: statistics text
# ------------------------------------------------------------

forest_text <- ggplot(
  forest_dat,
  aes(
    x = 0,
    y = Outcome
  )
) +
  geom_text(
    aes(
      label = stat_text
    ),
    hjust = 0,
    vjust = 0.5,
    lineheight = 1.15,
    size = 2.7
  ) +
  annotate(
    "text",
    x = 0,
    y = 2.45,
    label = "HR (95% CI)",
    fontface = "bold",
    hjust = 0,
    size = 2.8
  ) +
  scale_x_continuous(
    limits = c(
      0,
      1
    ),
    expand = c(
      0,
      0
    )
  ) +
  theme_void() +
  theme(
    plot.margin = margin(
      2,
      3,
      2,
      2
    )
  )


# ------------------------------------------------------------
# Combine panel C
# ------------------------------------------------------------

panel_A_inside <- wrap_plots(
  forest_plot,
  forest_text,
  nrow = 1,
  widths = c(
    1.55,
    0.95
  )
) +

  plot_annotation(
    title = "A   sjTREC Cox regression",
    subtitle = paste0(
      "High vs low sjTREC\n",
      "Adjusted for age, sex, tumor size and Leibovich"
    ),
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 10
      ),
      plot.subtitle = element_text(
        size = 8,
        colour = "grey35"
      )
    )
  )


panel_A <- wrap_elements(
  full = panel_A_inside
)


# ============================================================
# 7. TRB OS + TIME-TO-RECURRENCE ANALYSIS DATA
# ============================================================

trb_os <- dat %>%
  filter(
    !is.na(TRB_z),
    !is.na(time_year_surgery),
    !is.na(death),
    !is.na(tumor_size_mm)
  )


trb_rfs <- dat %>%
  filter(
    !is.na(TRB_z),
    !is.na(t_rec_surgery),
    !is.na(rec),
    !is.na(tumor_size_mm)
  )


# ============================================================
# 8. CONTINUOUS TRB COX MODELS
# ============================================================

cox_trb_os <- coxph(
  Surv(
    time_year_surgery,
    death
  ) ~
    TRB_z +
    age_surgery +
    Sex +
    Leibovich +
    tumor_size_mm,
  data = trb_os
)


cox_trb_rfs <- coxph(
  Surv(
    t_rec_surgery,
    rec
  ) ~
    TRB_z +
    age_surgery +
    Sex +
    Leibovich +
    tumor_size_mm,
  data = trb_rfs
)


# ============================================================
# 9. PANEL D: CONTINUOUS TRB COX
# ============================================================

trb_forest_dat <- bind_rows(
  tidy(
    cox_trb_os,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    filter(
      term == "TRB_z"
    ) %>%
    mutate(
      Outcome = "Overall survival",
      N = nrow(trb_os),
      Events = sum(trb_os$death)
    ),
  tidy(
    cox_trb_rfs,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    filter(
      term == "TRB_z"
    ) %>%
    mutate(
      Outcome = "Recurrence-free survival",
      N = nrow(trb_rfs),
      Events = sum(trb_rfs$rec)
    )
) %>%
  mutate(
    Outcome = factor(
      Outcome,
      levels = c(
        "Overall survival",
        "Recurrence-free survival"
      )
    ),
    hr_text = sprintf(
      "%.2f (%.2f–%.2f)",
      estimate,
      conf.low,
      conf.high
    ),
    p_text = if_else(
      p.value < 0.001,
      "p < 0.001",
      sprintf(
        "p = %.3f",
        p.value
      )
    ),

    # Put HR/CI and p-value on separate lines
    stat_text = paste0(
      hr_text,
      "\n",
      p_text
    )
  )


print(
  trb_forest_dat %>%
    select(
      Outcome,
      N,
      Events,
      estimate,
      conf.low,
      conf.high,
      p.value
    )
)


# ------------------------------------------------------------
# Panel D: forest part
# ------------------------------------------------------------

trb_forest_plot <- ggplot(
  trb_forest_dat,
  aes(
    x = estimate,
    y = Outcome
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.4,
    colour = "grey60"
  ) +
  geom_errorbar(
    aes(
      xmin = conf.low,
      xmax = conf.high
    ),
    height = 0.08,
    linewidth = 0.7,
    colour = col_trb
  ) +
  geom_point(
    size = 2.6,
    colour = col_trb
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio",
    y = NULL
  ) +
  theme_classic(
    base_size = 9
  ) +
  theme(
    axis.text.y = element_text(
      size = 8,
      colour = "black"
    ),
    axis.text.x = element_text(
      size = 7.5,
      colour = "black"
    ),
    axis.title.x = element_text(
      size = 8.5
    ),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      2,
      3,
      2,
      2
    )
  )


# ------------------------------------------------------------
# Panel D: statistics text
# ------------------------------------------------------------

trb_forest_text <- ggplot(
  trb_forest_dat,
  aes(
    x = 0,
    y = Outcome
  )
) +
  geom_text(
    aes(
      label = stat_text
    ),
    hjust = 0,
    vjust = 0.5,
    lineheight = 1.15,
    size = 2.7
  ) +
  annotate(
    "text",
    x = 0,
    y = 2.45,
    label = "HR (95% CI)",
    fontface = "bold",
    hjust = 0,
    size = 2.8
  ) +
  scale_x_continuous(
    limits = c(
      0,
      1
    ),
    expand = c(
      0,
      0
    )
  ) +
  theme_void() +
  theme(
    plot.margin = margin(
      2,
      3,
      2,
      2
    )
  )


# ------------------------------------------------------------
# Combine panel D
# ------------------------------------------------------------

panel_B_inside <- wrap_plots(
  trb_forest_plot,
  trb_forest_text,
  nrow = 1,
  widths = c(
    1.55,
    0.95
  )
) +

  plot_annotation(
    title = "B   TCRβ Cox regression",
    subtitle = paste0(
      "TCRβ per 1 SD\n",
      "Adjusted for age, sex, tumor size and Leibovich"
    ),
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 10
      ),
      plot.subtitle = element_text(
        size = 8,
        colour = "grey35"
      )
    )
  )


panel_B <- wrap_elements(
  full = panel_B_inside
)


# ============================================================
# 10. FINAL SUPPLEMENTARY FIGURE
# ============================================================


figure <- wrap_plots(
  panel_A,
  panel_B,
  nrow = 1,
  widths = c(
    1,
    1
  )
)


# ============================================================
# 11. SAVE FIGURE
# ============================================================

ggsave(
  file.path(out_dir, "cox_tumor_size.pdf"),
  figure,
  width = 190,
  height = 100,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "cox_tumor_size.png"),
  figure,
  width = 190,
  height = 100,
  units = "mm",
  dpi = 600,
  bg = "white"
)
