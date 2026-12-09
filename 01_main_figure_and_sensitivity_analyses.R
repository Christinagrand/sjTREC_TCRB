# ============================================================
# MAIN FIGURE: sjTREC AND TCRbeta DIVERSITY
#
# A: sjTREC high vs low - Recurrence-free survival
# B: sjTREC high vs low - Overall survival
# C: Adjusted sjTREC Cox regression - RFS and OS
# D: Adjusted TCRbeta Cox regression - RFS and OS
#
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

# ------------------------------------------------------------
# Input and output directories
# ------------------------------------------------------------

# Update this path to the directory containing the input data
data_dir <- "data/"

# Directory for generated figures
out_dir <- "results/main_figure/"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# sjTREC
col_high <- "#2F6F73"
col_low <- "#B55F72"

# TRB
col_trb <- "#6E8FB3"


# ============================================================
# 2. LOAD + PREPARE
# ============================================================

dat <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
)
# ============================================================
# 3. P VALUE FUNCTION
# ============================================================

format_p <- function(p) {
  ifelse(
    p < 0.001,
    "p < 0.001",
    sprintf(
      "p = %.3f",
      p
    )
  )
}


# ============================================================
# 4. sjTREC OS DATA
# ============================================================


os_data <- dat %>%
  filter(
    !is.na(sjTREC_group),
    !is.na(time_year_surgery),
    !is.na(death)
  )


# ============================================================
# 5. sjTREC TIME-TO-RECURRENCE DATA
# ============================================================

rfs_data <- dat %>%
  filter(
    !is.na(sjTREC_group),
    !is.na(t_rec_surgery),
    !is.na(rec)
  )

# ============================================================
# 6. KM PANEL FUNCTION
#    Log-rank p + unadjusted Cox HR
# ============================================================

make_km_panel <- function(
  data,
  time,
  event,
  group,
  panel_letter,
  title,
  ylab,
  palette,
  legend_labs
) {
  d <- data %>%
    mutate(
      .time = .data[[time]],
      .event = .data[[event]],
      .group = .data[[group]]
    )


  # ----------------------------------------------------------
  # Kaplan-Meier fit
  # ----------------------------------------------------------

  fit <- survfit(
    Surv(
      .time,
      .event
    ) ~ .group,
    data = d
  )


  # ----------------------------------------------------------
  # Log-rank test
  # ----------------------------------------------------------

  p <- survdiff(
    Surv(
      .time,
      .event
    ) ~ .group,
    data = d
  )$pvalue


  # ----------------------------------------------------------
  # Unadjusted Cox regression
  #
  # Low sjTREC = reference
  # HR therefore = High vs Low
  # ----------------------------------------------------------

  cox_unadjusted <- coxph(
    Surv(
      .time,
      .event
    ) ~ .group,
    data = d
  )


  cox_result <- tidy(
    cox_unadjusted,
    exponentiate = TRUE,
    conf.int = TRUE
  )


  hr_text <- sprintf(
    "HR = %.2f (95%% CI %.2f–%.2f)",
    cox_result$estimate[1],
    cox_result$conf.low[1],
    cox_result$conf.high[1]
  )


  # ----------------------------------------------------------
  # KM plot
  # ----------------------------------------------------------

  g <- ggsurvplot(
    fit,
    data = d,
    fun = "pct",
    conf.int = TRUE,
    conf.int.alpha = 0.06,
    risk.table = TRUE,
    risk.table.height = 0.18,
    risk.table.title = NULL,
    risk.table.fontsize = 2.5,
    palette = palette,
    legend.title = "",
    legend.labs = legend_labs,
    xlab = "Years",
    ylab = ylab,
    break.x.by = 2.5,
    censor.size = 1.5,
    size = 0.8,
    ggtheme = theme_classic(
      base_size = 9
    )
  )


  # ----------------------------------------------------------
  # Survival plot
  # ----------------------------------------------------------

  g$plot <- g$plot +
    labs(
      title = paste0(
        panel_letter,
        "   ",
        title
      ),
      subtitle = paste0(
        "Log-rank ", format_p(p),
        "\n",
        hr_text
      )
    ) +

    theme(
      plot.title = element_text(
        face = "bold",
        size = 10
      ),
      plot.subtitle = element_text(
        size = 8,
        colour = "grey30",
        lineheight = 1.1
      ),
      axis.title = element_text(
        size = 8.5
      ),
      axis.text = element_text(
        size = 7.5,
        colour = "black"
      ),
      legend.position = c(
        0.76,
        0.94
      ),
      legend.direction = "vertical",
      legend.text = element_text(
        size = 7
      ),
      legend.key.width = unit(
        0.8,
        "cm"
      ),
      legend.key.height = unit(
        0.30,
        "cm"
      ),
      legend.background = element_rect(
        fill = scales::alpha(
          "white",
          0.75
        ),
        colour = NA
      ),
      plot.margin = margin(
        3,
        3,
        0,
        3
      )
    )


  # ----------------------------------------------------------
  # Risk table
  # ----------------------------------------------------------

  g$table <- g$table +
    theme_classic(
      base_size = 7
    ) +
    theme(
      axis.text.x = element_text(
        size = 6.7,
        colour = "black"
      ),
      axis.text.y = element_text(
        size = 6.5,
        colour = "black"
      ),
      axis.title.x = element_text(
        size = 7.5
      ),
      axis.title.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      plot.margin = margin(
        0,
        3,
        2,
        3
      )
    )


  # ----------------------------------------------------------
  # Combine curve + risk table
  # ----------------------------------------------------------

  wrap_elements(
    full = wrap_plots(
      g$plot,
      g$table,
      ncol = 1,
      heights = c(
        4.4,
        1
      )
    )
  )
}


# ============================================================
# 7. PANELS A + B
# ============================================================

panel_B <- make_km_panel(
  os_data,
  "time_year_surgery",
  "death",
  "sjTREC_group",
  "B",
  "Overall survival",
  "Overall survival (%)",

  # Factor order is Low, High
  c(
    col_low,
    col_high
  ),
  c(
    "Low sjTREC",
    "High sjTREC"
  )
)


panel_A <- make_km_panel(
  rfs_data,
  "t_rec_surgery",
  "rec",
  "sjTREC_group",
  "A",
  "Recurrence-free survival",
  "Recurrence-free survival (%)",

  # Factor order is Low, High
  c(
    col_low,
    col_high
  ),
  c(
    "Low sjTREC",
    "High sjTREC"
  )
)


# ============================================================
# 8. ADJUSTED sjTREC COX MODELS
# ============================================================

cox_os <- coxph(
  Surv(
    time_year_surgery,
    death
  ) ~
    sjTREC_group +
    age_surgery +
    Sex +
    Leibovich,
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
    Leibovich,
  data = rfs_data
)

# ============================================================
# 9. PANEL C: sjTREC COX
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

panel_C_inside <- wrap_plots(
  forest_plot,
  forest_text,
  nrow = 1,
  widths = c(
    1.55,
    0.95
  )
) +

  plot_annotation(
    title = "C   sjTREC Cox regression",
    subtitle = paste0(
      "High vs low sjTREC\n",
      "Adjusted for age, sex, and Leibovich"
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


panel_C <- wrap_elements(
  full = panel_C_inside
)


# ============================================================
# 11. TRB OS + TIME-TO-RECURRENCE ANALYSIS DATA
# ============================================================

trb_os <- dat %>%
  filter(
    !is.na(TRB),
    !is.na(time_year_surgery),
    !is.na(death)
  )


trb_rfs <- dat %>%
  filter(
    !is.na(TRB),
    !is.na(t_rec_surgery),
    !is.na(rec)
  )

# ============================================================
# 12. CONTINUOUS TRB COX MODELS
# ============================================================

cox_trb_os <- coxph(
  Surv(
    time_year_surgery,
    death
  ) ~
    TRB_z +
    age_surgery +
    Sex +
    Leibovich,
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
    Leibovich,
  data = trb_rfs
)


# ============================================================
# 13. PANEL D: CONTINUOUS TRB COX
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

panel_D_inside <- wrap_plots(
  trb_forest_plot,
  trb_forest_text,
  nrow = 1,
  widths = c(
    1.55,
    0.95
  )
) +

  plot_annotation(
    title = "D   TCRβ Cox regression",
    subtitle = paste0(
      "TCRβ per 1 SD\n",
      "Adjusted for age, sex, and Leibovich"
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


panel_D <- wrap_elements(
  full = panel_D_inside
)


# ============================================================
# 14. FINAL MAIN FIGURE
# ============================================================

top_row <- wrap_plots(
  panel_A,
  panel_B,
  nrow = 1,
  widths = c(
    1,
    1
  )
)


bottom_row <- wrap_plots(
  panel_C,
  panel_D,
  nrow = 1,
  widths = c(
    1,
    1
  )
)


figure_main <- wrap_plots(
  top_row,
  bottom_row,
  ncol = 1,
  heights = c(
    2.3,
    1.25
  )
)


figure_main


# ============================================================
# 15. SAVE MAIN FIGURE
# ============================================================

ggsave(
  paste0(
    out_dir,
    "Main_Figure_sjTREC_TRB.pdf"
  ),
  figure_main,
  width = 190,
  height = 180,
  units = "mm",
  device = cairo_pdf
)


ggsave(
  paste0(
    out_dir,
    "Main_Figure_sjTREC_TRB.png"
  ),
  figure_main,
  width = 190,
  height = 180,
  units = "mm",
  dpi = 600,
  bg = "white"
)


ggsave(
  paste0(
    out_dir,
    "Main_Figure_sjTREC_TRB.jpg"
  ),
  figure_main,
  width = 190,
  height = 180,
  units = "mm",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 16. TEST THE PROPORTIONAL HAZARDS ASSUMPTION
#
# Schoenfeld residual test (cox.zph) on the four main models
# from sections 8 + 12. One row per term (all variables in the
# model), plus the global test.
# ============================================================

library(officer)
library(flextable)


# ------------------------------------------------------------
# 16.1 Run the tests
#
# One data frame per model: test results plus the number of
# patients and events actually used by that model
# ------------------------------------------------------------

ph_table <- bind_rows(
  "sjTREC, recurrence" = as.data.frame(cox.zph(cox_rfs)$table),
  "TCRβ, recurrence" = as.data.frame(cox.zph(cox_trb_rfs)$table),
  "sjTREC, overall survival" = as.data.frame(cox.zph(cox_os)$table),
  "TCRβ, overall survival" = as.data.frame(cox.zph(cox_trb_os)$table),
  .id = "Model"
) %>%
  rownames_to_column("Term") %>%
  mutate(Term = sub("\\.\\.\\.[0-9]+$", "", Term))

print(ph_table)


model_info <- tibble(
  Model = c(
    "sjTREC, recurrence",
    "TCRβ, recurrence",
    "sjTREC, overall survival",
    "TCRβ, overall survival"
  ),
  N = c(cox_rfs$n, cox_trb_rfs$n, cox_os$n, cox_trb_os$n),
  Events = c(
    cox_rfs$nevent, cox_trb_rfs$nevent,
    cox_os$nevent, cox_trb_os$nevent
  ),
  Event_name = c("recurrences", "recurrences", "deaths", "deaths")
)

# ============================================================
# 16.2 PREPARE WORD TABLE
# ============================================================

ph_tab <- purrr::map_dfr(unique(ph_table$Model), function(m) {
  d <- ph_table %>%
    left_join(model_info, by = "Model") %>%
    filter(Model == m)

  bind_rows(
    tibble(
      Term = paste0(
        m, " (n = ", d$N[1], "; ",
        d$Events[1], " ", d$Event_name[1], ")"
      ),
      p = NA_real_,
      is_group = TRUE
    ),
    d %>% mutate(is_group = FALSE)
  )
}) %>%
  mutate(
    Term = recode(
      Term,
      "sjTREC_group" = "sjTREC (high vs low)",
      "TRB_z" = "TCRβ (per 1 SD)",
      "age_surgery" = "Age at surgery",
      "Leibovich" = "Leibovich risk group",
      "GLOBAL" = "Global test"
    ),
    P = case_when(
      is_group | is.na(p) ~ "",
      p < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p)
    )
  )

group_rows <- which(ph_tab$is_group)
sig_rows <- which(!ph_tab$is_group & !is.na(ph_tab$p) & ph_tab$p < 0.05)


# ============================================================
# 16.3 CREATE AND SAVE WORD TABLE
# ============================================================

line <- fp_border(color = "black", width = 1)

ph_ft <- flextable(
  ph_tab,
  col_keys = c("Term", "P")
) %>%
  set_header_labels(
    Term = "Model / variable",
    P = "PH test p-value"
  ) %>%
  flextable::font(fontname = "Arial", part = "all") %>%
  fontsize(size = 10, part = "all") %>%
  bold(part = "header") %>%
  border_remove() %>%
  hline_top(part = "header", border = line) %>%
  hline_bottom(part = "header", border = line) %>%
  hline_bottom(part = "body", border = line) %>%
  merge_h_range(i = group_rows, j1 = "Term", j2 = "P") %>%
  bold(i = group_rows, part = "body") %>%
  bg(i = group_rows, bg = "#EDEDED", part = "body") %>%
  bold(i = sig_rows, j = "P", part = "body") %>%
  align(j = "P", align = "center", part = "all") %>%
  align(j = "Term", align = "left", part = "all") %>%
  width(j = "Term", width = 3.5) %>%
  width(j = "P", width = 1.2) %>%
  set_table_properties(layout = "fixed") %>%
  padding(
    padding.top = 3,
    padding.bottom = 3,
    part = "all"
  )

save_as_docx(
  "Tests of the proportional hazards assumption" = ph_ft,
  path = file.path(out_dir, "Supplementary_Table_PH_tests.docx")
)

# ============================================================
# 17. STRATIFIED RECURRENCE MODELS
#
# Follows from the section 16 output: Leibovich was the only
# term with p < 0.05, and only in the two recurrence models.
# Those two models are refitted here with Leibovich as strata
# instead of as a covariate.
# Same time variable, age variable and data as sections 8 + 12.
# If section 16 gives a different result, change this section.
# ============================================================

cox_rfs_strat <- coxph(
  Surv(
    t_rec_surgery,
    rec
  ) ~
    sjTREC_group +
    age_surgery +
    Sex +
    strata(Leibovich),
  data = rfs_data
)


cox_trb_rfs_strat <- coxph(
  Surv(
    t_rec_surgery,
    rec
  ) ~
    TRB_z +
    age_surgery +
    Sex +
    strata(Leibovich),
  data = trb_rfs
)


# Patients and recurrences in each stratified model
cat(
  "\nsjTREC stratified: N =", cox_rfs_strat$n,
  " Recurrences =", cox_rfs_strat$nevent,
  "\nTRB stratified:    N =", cox_trb_rfs_strat$n,
  " Recurrences =", cox_trb_rfs_strat$nevent,
  "\n"
)


# Recurrences per Leibovich group (how much each stratum contributes)
print(
  table(
    Leibovich = rfs_data$Leibovich,
    Recurrence = rfs_data$rec
  )
)

# Marker HR, 95% CI and Wald p from the two stratified models
# (the numbers quoted in the text)
print(
  bind_rows(
    tidy(cox_rfs_strat, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == "sjTREC_groupHigh sjTREC"),
    tidy(cox_trb_rfs_strat, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == "TRB_z")
  ) %>%
    select(term, estimate, conf.low, conf.high, p.value) %>%
    mutate(
      across(c(estimate, conf.low, conf.high), ~ sprintf("%.2f", .x)),
      p.value = sprintf("%.3f", p.value)
    )
)


# ============================================================
# 18. INTERACTION TESTS: LEIBOVICH RISK GROUP
#
# Compare low vs intermediate/high Leibovich risk
# Likelihood ratio tests for interaction
# ============================================================

# Create two risk groups
rfs_data <- rfs_data %>%
  mutate(risk_group = factor(
    if_else(Leibovich == "low", "Low", "Intermediate/high")
  ))

os_data <- os_data %>%
  mutate(risk_group = factor(
    if_else(Leibovich == "low", "Low", "Intermediate/high")
  ))

trb_rfs <- trb_rfs %>%
  mutate(risk_group = factor(
    if_else(Leibovich == "low", "Low", "Intermediate/high")
  ))

trb_os <- trb_os %>%
  mutate(risk_group = factor(
    if_else(Leibovich == "low", "Low", "Intermediate/high")
  ))

table(rfs_data$risk_group, rfs_data$rec)
table(os_data$risk_group, os_data$death)
table(trb_rfs$risk_group, trb_rfs$rec)
table(trb_os$risk_group, trb_os$death)

# ---- 18.1 sjTREC - RFS ----
sjtrec_rfs_base <- coxph(
  Surv(t_rec_surgery, rec) ~ Leibovich + sjTREC_group + age_surgery + Sex,
  data = rfs_data
)
sjtrec_rfs_int <- coxph(
  Surv(t_rec_surgery, rec) ~ Leibovich + sjTREC_group + sjTREC_group:risk_group + age_surgery + Sex,
  data = rfs_data
)
c(n = sjtrec_rfs_base$n, events = sjtrec_rfs_base$nevent)
anova(sjtrec_rfs_base, sjtrec_rfs_int)

# ---- 18.2 sjTREC - OS ----
sjtrec_os_base <- coxph(
  Surv(time_year_surgery, death) ~ Leibovich + sjTREC_group + age_surgery + Sex,
  data = os_data
)
sjtrec_os_int <- coxph(
  Surv(time_year_surgery, death) ~ Leibovich + sjTREC_group + sjTREC_group:risk_group + age_surgery + Sex,
  data = os_data
)
c(n = sjtrec_os_base$n, events = sjtrec_os_base$nevent)
anova(sjtrec_os_base, sjtrec_os_int)

# ---- 18.3 TCRbeta - RFS ----
trb_rfs_base <- coxph(
  Surv(t_rec_surgery, rec) ~ Leibovich + TRB_z + age_surgery + Sex,
  data = trb_rfs
)
trb_rfs_int <- coxph(
  Surv(t_rec_surgery, rec) ~ Leibovich + TRB_z + TRB_z:risk_group + age_surgery + Sex,
  data = trb_rfs
)
c(n = trb_rfs_base$n, events = trb_rfs_base$nevent)
anova(trb_rfs_base, trb_rfs_int)

# ---- 18.4 TCRbeta - OS ----
trb_os_base <- coxph(
  Surv(time_year_surgery, death) ~ Leibovich + TRB_z + age_surgery + Sex,
  data = trb_os
)
trb_os_int <- coxph(
  Surv(time_year_surgery, death) ~ Leibovich + TRB_z + TRB_z:risk_group + age_surgery + Sex,
  data = trb_os
)
c(n = trb_os_base$n, events = trb_os_base$nevent)
anova(trb_os_base, trb_os_int)


# ============================================================
# JOINT COX MODEL: sjTREC + TCRbeta DIVERSITY
# Supplementary Figure S14
# ============================================================

# 1. Prepare data
joint_rfs <- dat %>%
  filter(
    complete.cases(
      sjTREC_group, TRB_z, t_rec_surgery, rec,
      age_surgery, Sex, Leibovich
    )
  )


# 2. Fit joint models
cox_joint_rfs <- coxph(
  Surv(t_rec_surgery, rec) ~
    sjTREC_group + TRB_z + age_surgery + Sex + Leibovich,
  data = joint_rfs
)


summary(cox_joint_rfs)

# 3. Function to create each panel
make_joint_panel <- function(fit, title) {
  plot_data <- tidy(
    fit,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    mutate(
      Variable = case_when(
        grepl("^sjTREC_group", term) ~ "High vs low sjTREC",
        term == "TRB_z" ~ "TCRβ diversity (per 1 SD)",
        term == "age_surgery" ~ "Age (per year)",
        grepl("^Sex", term) ~ "Woman vs man",
        grepl("^Leibovich.*intermediate", term, ignore.case = TRUE) ~
          "Leibovich: intermediate vs low",
        grepl("^Leibovich.*high", term, ignore.case = TRUE) ~
          "Leibovich: high vs low",
        TRUE ~ NA_character_
      )
    )

  if (nrow(plot_data) != 6 || anyNA(plot_data$Variable) ||
    anyDuplicated(plot_data$Variable)) {
    stop("Unexpected Cox terms. Check factor levels and term names.")
  }

  plot_data <- plot_data %>%
    mutate(
      Variable = factor(
        Variable,
        levels = rev(c(
          "High vs low sjTREC",
          "TCRβ diversity (per 1 SD)",
          "Age (per year)",
          "Woman vs man",
          "Leibovich: intermediate vs low",
          "Leibovich: high vs low"
        ))
      ),
      stat_text = paste0(
        sprintf(
          "%.2f (%.2f–%.2f), ",
          estimate, conf.low, conf.high
        ),
        if_else(
          p.value < 0.001,
          "p < 0.001",
          sprintf("p = %.3f", p.value)
        )
      )
    )

  # Forest plot
  p_forest <- ggplot(
    plot_data,
    aes(x = estimate, y = Variable)
  ) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      colour = "grey60"
    ) +
    geom_errorbar(
      aes(xmin = conf.low, xmax = conf.high),
      orientation = "y",
      width = 0.12,
      linewidth = 0.7,
      colour = "#6E8FB3"
    ) +
    geom_point(
      size = 2.5,
      colour = "#6E8FB3"
    ) +
    scale_x_log10(
      breaks = c(0.3, 1, 3, 10, 30)
    ) +
    coord_cartesian(xlim = c(0.25, 55)) +
    labs(
      x = "Hazard ratio",
      y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.y = element_text(
        size = 9,
        colour = "black"
      ),
      axis.text.x = element_text(
        size = 9,
        colour = "black"
      ),
      axis.title.x = element_text(size = 10),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(5, 5, 5, 5)
    )

  # HR, CI and p-value column
  p_text <- ggplot(
    plot_data,
    aes(x = 0, y = Variable)
  ) +
    geom_text(
      aes(label = stat_text),
      hjust = 0,
      size = 3.0
    ) +
    annotate(
      "text",
      x = 0,
      y = 6.65,
      label = "HR (95% CI), p value",
      fontface = "bold",
      hjust = 0,
      size = 3.1
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    scale_y_discrete(
      limits = levels(plot_data$Variable),
      expand = expansion(add = c(0.6, 0.95))
    ) +
    theme_void() +
    theme(
      plot.margin = margin(5, 0, 5, 5)
    )

  # Match y-axis spacing for forest and text
  p_forest <- p_forest +
    scale_y_discrete(
      limits = levels(plot_data$Variable),
      expand = expansion(add = c(0.6, 0.95))
    )

  panel <- wrap_plots(
    p_forest,
    p_text,
    nrow = 1,
    widths = c(1.65, 1.1)
  ) +
    plot_annotation(
      title = paste0("sjTREC + TCRβ: ", title),
      subtitle = paste0(
        "N = ", fit$n,
        ", events = ", fit$nevent
      ),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 12
        ),
        plot.subtitle = element_text(
          size = 9,
          colour = "grey40"
        )
      )
    )

  wrap_elements(full = panel)
}

# 4. Create figure
figure_joint <- make_joint_panel(
  cox_joint_rfs,
  "recurrence-free survival"
)

figure_joint

# 5. Save
ggsave(
  file.path(out_dir, "Figure_S14_joint_Cox.pdf"),
  figure_joint,
  width = 165,
  height = 110,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Figure_S14_joint_Cox.png"),
  figure_joint,
  width = 165,
  height = 110,
  units = "mm",
  dpi = 600,
  bg = "white"
)


# ============================================================
# FUNCTIONAL FORM CHECKS
# Linear versus natural cubic spline (3 df)
# ============================================================

library(survival)
library(splines)

# ============================================================
# 1. TCRbeta diversity - RFS
# ============================================================

# Linear model
trb_rfs_linear <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_rfs
)

# Spline model
trb_rfs_spline <- coxph(
  Surv(t_rec_surgery, rec) ~
    ns(TRB_z, df = 3) + age_surgery + Sex + Leibovich,
  data = trb_rfs
)

anova(trb_rfs_linear, trb_rfs_spline, test = "LRT")


# ============================================================
# 2. TCRbeta diversity - OS
# ============================================================

trb_os_linear <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_os
)

trb_os_spline <- coxph(
  Surv(time_year_surgery, death) ~
    ns(TRB_z, df = 3) + age_surgery + Sex + Leibovich,
  data = trb_os
)
anova(trb_os_linear, trb_os_spline, test = "LRT")


# ============================================================
# 3. Age - sjTREC RFS model
# ============================================================

sjtrec_rfs_age_linear <- coxph(
  Surv(t_rec_surgery, rec) ~
    sjTREC_group + age_surgery + Sex + Leibovich,
  data = rfs_data
)

sjtrec_rfs_age_spline <- coxph(
  Surv(t_rec_surgery, rec) ~
    sjTREC_group + ns(age_surgery, df = 3) +
    Sex + Leibovich,
  data = rfs_data
)

anova(sjtrec_rfs_age_linear, sjtrec_rfs_age_spline, test = "LRT")


# ============================================================
# 4. Age - sjTREC OS model
# ============================================================

sjtrec_os_age_linear <- coxph(
  Surv(time_year_surgery, death) ~
    sjTREC_group + age_surgery + Sex + Leibovich,
  data = os_data
)

sjtrec_os_age_spline <- coxph(
  Surv(time_year_surgery, death) ~
    sjTREC_group + ns(age_surgery, df = 3) +
    Sex + Leibovich,
  data = os_data
)

anova(sjtrec_os_age_linear, sjtrec_os_age_spline, test = "LRT")


# ============================================================
# 5. Age - TCRbeta RFS model
# ============================================================

trb_rfs_age_linear <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_rfs
)

trb_rfs_age_spline <- coxph(
  Surv(t_rec_surgery, rec) ~
    TRB_z + ns(age_surgery, df = 3) +
    Sex + Leibovich,
  data = trb_rfs
)

anova(trb_rfs_age_linear, trb_rfs_age_spline, test = "LRT")


# ============================================================
# 6. Age - TCRbeta OS model
# ============================================================

trb_os_age_linear <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + age_surgery + Sex + Leibovich,
  data = trb_os
)

trb_os_age_spline <- coxph(
  Surv(time_year_surgery, death) ~
    TRB_z + ns(age_surgery, df = 3) +
    Sex + Leibovich,
  data = trb_os
)

anova(trb_os_age_linear, trb_os_age_spline, test = "LRT")
