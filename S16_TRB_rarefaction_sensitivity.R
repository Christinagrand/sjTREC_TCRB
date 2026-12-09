# ============================================================
# SUPPLEMENTARY FIGURE S16
# TCRbeta RAREFACTION SENSITIVITY ANALYSIS
#
# A: Original vs rarefied Gini-Simpson diversity
# B: Original vs rarefied Cox regression for RFS
#
# Rarefaction performed using 100 repetitions per sample
# Cox models adjusted for age, sex and Leibovich risk group
#
# Requires sample-level clonotype counts and clinical data
# ============================================================

library(tidyverse)
library(survival)
library(patchwork)

# ============================================================
# 1. DIRECTORIES AND PARAMETERS
# ============================================================

data_dir <- "data/"
out_dir <- "results/TRB_rarefaction/"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

set.seed(1)
n_reps <- 100

# ============================================================
# 1. LOAD CLONE TABLES
# ============================================================

clones <- readRDS(
  file.path(data_dir, "TRB_clones_FINAL_PAPER.rds")
) %>%
  mutate(
    kit = factor(kit, levels = c("Kit 1", "Kit 2"))
  )


# ============================================================
# 3. COMMON RAREFACTION DEPTH
# ============================================================

depth <- clones %>%
  group_by(
    kit,
    sampleid
  ) %>%
  summarise(
    depth = sum(count),
    .groups = "drop"
  )


print(
  depth %>%
    group_by(kit) %>%
    summarise(
      N = n(),
      min = min(depth),
      q10 = quantile(depth, 0.10),
      median = median(depth),
      max = max(depth)
    )
)


target_depth <- min(
  depth$depth
)

cat(
  "\nRarefaction depth:",
  target_depth,
  "\n"
)

# ============================================================
# 4. RAREFACTION FUNCTION
# ============================================================

rarefy_sample <- function(
  counts,
  target,
  n_reps = 100
) {
  pool <- rep.int(
    seq_along(counts),
    counts
  )

  metrics <- replicate(
    n_reps,
    {
      picks <- sample(
        pool,
        size = target,
        replace = FALSE
      )

      rare_counts <- tabulate(
        picks,
        nbins = length(counts)
      )

      rare_counts <- rare_counts[
        rare_counts > 0
      ]

      freq <- rare_counts /
        sum(rare_counts)

      # --------------------------
      # Simpson diversity
      # --------------------------
      simpson <- 1 - sum(freq^2)

      # --------------------------
      # Shannon diversity
      # --------------------------
      shannon <- -sum(
        freq * log(freq)
      )

      # --------------------------
      # Normalised Shannon
      # --------------------------
      n_clonotypes <- length(rare_counts)

      norm_shannon <- ifelse(
        n_clonotypes > 1,
        shannon / log(n_clonotypes),
        0
      )

      c(
        simpson = simpson,
        shannon = shannon,
        norm_shannon = norm_shannon
      )
    }
  )


  tibble(
    simpson_rarefied = mean(
      metrics["simpson", ]
    ),
    simpson_rarefied_sd = sd(
      metrics["simpson", ]
    ),
    shannon_rarefied = mean(
      metrics["shannon", ]
    ),
    shannon_rarefied_sd = sd(
      metrics["shannon", ]
    ),
    norm_shannon_rarefied = mean(
      metrics["norm_shannon", ]
    ),
    norm_shannon_rarefied_sd = sd(
      metrics["norm_shannon", ]
    )
  )
}


# ============================================================
# 5. RAREFY EACH SAMPLE
# ============================================================

rarefied <- clones %>%
  group_by(
    sampleid
  ) %>%
  group_modify(
    ~ rarefy_sample(
      counts = .x$count,
      target = target_depth,
      n_reps = n_reps
    )
  ) %>%
  ungroup()

# ============================================================
# 6. COMPARE ORIGINAL AND RAREFIED GINI-SIMPSON DIVERSITY
# ============================================================

# Calculate original Gini-Simpson diversity
original_simpson <- clones %>%
  group_by(kit, sampleid) %>%
  summarise(
    simpson_original = {
      freq <- count / sum(count)
      1 - sum(freq^2)
    },
    .groups = "drop"
  )


# Join original and rarefied diversity
simpson_compare <- original_simpson %>%
  left_join(
    rarefied %>%
      select(
        sampleid,
        simpson_rarefied,
        simpson_rarefied_sd
      ),
    by = c("sampleid")
  )


# Convert to long format for plotting
simpson_compare_long <- simpson_compare %>%
  pivot_longer(
    cols = c(simpson_original, simpson_rarefied),
    names_to = "analysis",
    values_to = "simpson"
  ) %>%
  mutate(
    analysis = recode(
      analysis,
      simpson_original = "Before",
      simpson_rarefied = "After"
    ),
    analysis = factor(
      analysis,
      levels = c("Before", "After")
    ),
    concentration = 1 - simpson
  )


# Check results
simpson_compare %>%
  group_by(kit) %>%
  summarise(
    n = n(),
    median_original = median(simpson_original),
    median_rarefied = median(simpson_rarefied),
    median_rarefaction_sd = median(simpson_rarefied_sd),
    .groups = "drop"
  )

# ============================================================
# 7. ORIGINAL VS RAREFIED DIVERSITY
# ============================================================


figure_diversity <- ggplot(
  simpson_compare,
  aes(
    x = simpson_original,
    y = simpson_rarefied,
    colour = kit
  )
) +
  geom_point(
    alpha = 0.6,
    size = 1.8
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  facet_wrap(
    ~kit,
    nrow = 1
  ) +
  scale_colour_manual(
    values = c(
      "Kit 1" = "#2F6F73",
      "Kit 2" = "#6E8FB3"
    )
  ) +
  labs(
    x = "Original TCRβ Gini-Simpson diversity",
    y = paste0(
      "Rarefied TCRβ Gini-Simpson diversity (",
      target_depth,
      " molecules)"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey50"
    ),
    strip.text = element_text(face = "bold")
  )


figure_diversity


# Save PDF
ggsave(
  file.path(
    out_dir,
    paste0("TRB_diversity_rarefaction_", target_depth, ".pdf")
  ),
  figure_diversity,
  width = 170,
  height = 90,
  units = "mm",
  device = cairo_pdf
)

# Save PNG
ggsave(
  file.path(
    out_dir,
    paste0("TRB_diversity_rarefaction_", target_depth, ".png")
  ),
  figure_diversity,
  width = 170,
  height = 90,
  units = "mm",
  dpi = 600,
  bg = "white"
)

# ============================================================
# 9. COX REGRESSION: ORIGINAL VS RAREFIED DIVERSITY
# ============================================================

library(survival)

clinical <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
) %>%
  mutate(
    sampleid = as.character(sampleid)
  )

# Combine diversity and clinical data
cox_data <- clinical %>%
  inner_join(simpson_compare, by = c("sampleid", "kit")) %>%
  # Standardise on the TCRβ analysis kit, as in the main analysis
  filter(!is.na(TRB_z)) %>%
  mutate(
    simpson_original_z = as.numeric(scale(simpson_original)),
    simpson_rarefied_z = as.numeric(scale(simpson_rarefied))
  ) %>%
  # Then keep patients with complete RFS data and covariates
  filter(
    !is.na(t_rec_surgery), !is.na(rec),
    !is.na(age_surgery), !is.na(Sex), !is.na(Leibovich)
  )

# Must be TRUE: original diversity reproduces the paper's TRB_z
all.equal(cox_data$simpson_original_z, cox_data$TRB_z)
nrow(cox_data) # expect 198

# Original diversity
cox_original <- coxph(
  Surv(t_rec_surgery, rec) ~
    simpson_original_z + age_surgery + Sex + Leibovich,
  data = cox_data
)

# Rarefied diversity (500 molecules)
cox_rarefied <- coxph(
  Surv(t_rec_surgery, rec) ~
    simpson_rarefied_z + age_surgery + Sex + Leibovich,
  data = cox_data
)

# ============================================================
# 10. FOREST PLOT: ORIGINAL VS RAREFIED COX MODELS
# ============================================================

# Extract TCRβ estimates from each Cox model
extract_trb <- function(fit, term, label) {
  s <- summary(fit)

  tibble(
    analysis = label,
    HR = s$conf.int[term, "exp(coef)"],
    low = s$conf.int[term, "lower .95"],
    high = s$conf.int[term, "upper .95"],
    p = s$coefficients[term, "Pr(>|z|)"],
    N = fit$n,
    events = fit$nevent
  )
}

cox_comparison <- bind_rows(
  extract_trb(
    cox_original,
    "simpson_original_z",
    "Original"
  ),
  extract_trb(
    cox_rarefied,
    "simpson_rarefied_z",
    paste0("Rarefied (", target_depth, " molecules)")
  )
) %>%
  mutate(
    analysis = factor(
      analysis,
      levels = rev(unique(analysis))
    ),
    result = sprintf(
      "%.2f (%.2f–%.2f), p = %.3f",
      HR, low, high, p
    )
  )

print(cox_comparison)

# ============================================================
# 11. COMBINED SUPPLEMENTARY FIGURE
#
# A: Original vs rarefied TCRβ Gini-Simpson diversity
# B: Original vs rarefied Cox regression (RFS)
# ============================================================

library(patchwork)


# ============================================================
# 11.2 PANEL A: ORIGINAL VS RAREFIED DIVERSITY
# ============================================================

panel_A <- ggplot(
  simpson_compare,
  aes(
    x = simpson_original,
    y = simpson_rarefied,
    colour = kit
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey60",
    linewidth = 0.4
  ) +
  geom_point(
    alpha = 0.65,
    size = 1.5
  ) +
  facet_wrap(
    ~kit,
    nrow = 1
  ) +
  scale_colour_manual(
    values = c(
      "Kit 1" = "#2F6F73",
      "Kit 2" = "#6E8FB3"
    )
  ) +
  labs(
    x = "Original Gini-Simpson diversity",
    y = paste0(
      "Rarefied Gini-Simpson diversity\n(",
      target_depth,
      " molecules)"
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey60"
    ),
    strip.text = element_text(size = 9),
    axis.text = element_text(size = 8)
  )


# ============================================================
# 11.3 PANEL B: COX REGRESSION COMPARISON
# ============================================================

# Prepare results
cox_plot_data <- cox_comparison %>%
  mutate(
    y = rev(seq_len(n()))
  )

# Forest plot
cox_forest <- ggplot(
  cox_plot_data,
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
    colour = "#6E8FB3",
    linewidth = 0.7
  ) +
  geom_point(
    colour = "#6E8FB3",
    size = 2.5
  ) +
  scale_x_log10(
    breaks = c(0.5, 0.75, 1, 1.5)
  ) +
  scale_y_continuous(
    breaks = cox_plot_data$y,
    labels = as.character(cox_plot_data$analysis),
    limits = c(0.5, 2.5)
  ) +
  labs(
    x = "Hazard ratio",
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.y = element_text(
      size = 8,
      colour = "black"
    ),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )


# Separate text column
cox_text <- ggplot(
  cox_plot_data,
  aes(
    x = 0,
    y = y
  )
) +
  geom_text(
    aes(label = result),
    hjust = 0,
    size = 2.7
  ) +
  annotate(
    "text",
    x = 0,
    y = 2.4,
    label = "HR (95% CI), p value",
    fontface = "bold",
    hjust = 0,
    size = 2.7
  ) +
  scale_x_continuous(
    limits = c(0, 1)
  ) +
  scale_y_continuous(
    limits = c(0.5, 2.5)
  ) +
  coord_cartesian(
    clip = "off"
  ) +
  theme_void()

# Combine forest plot and text into one panel
panel_B <- wrap_elements(
  full = wrap_plots(
    cox_forest,
    cox_text,
    nrow = 1,
    widths = c(1.2, 1.5)
  )
)

# Combine panels A and B
figure_depth_sensitivity <- (
  panel_A | panel_B
) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        face = "bold",
        size = 12
      )
    )
  )

figure_depth_sensitivity


# ============================================================
# 12. SAVE COMBINED SUPPLEMENTARY FIGURE
# ============================================================

ggsave(
  file.path(
    out_dir,
    "Supplementary_Figure_TRB_depth_sensitivity.pdf"
  ),
  figure_depth_sensitivity,
  width = 250,
  height = 100,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  file.path(
    out_dir,
    "Supplementary_Figure_TRB_depth_sensitivity.png"
  ),
  figure_depth_sensitivity,
  width = 250,
  height = 100,
  units = "mm",
  dpi = 600,
  bg = "white"
)
