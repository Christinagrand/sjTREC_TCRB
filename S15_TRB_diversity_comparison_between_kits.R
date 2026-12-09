# ============================================================
# SUPPLEMENTARY FIGURE S15
# TCRbeta DIVERSITY COMPARISON BETWEEN SEQUENCING KITS
#
# A: Gini-Simpson diversity by sequencing kit
# B: Normalised Shannon diversity by sequencing kit
# C: Empirical cumulative distribution of Gini-Simpson diversity
#
# Comparison of Kit 1 and Kit 2
# ============================================================

library(tidyverse)
library(survival)
library(survminer)
library(broom)
library(patchwork)

# ============================================================
# 1. DIRECTORIES
# ============================================================

data_dir <- "data/"
out_dir <- "results/TRB_kit_comparison/"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# TRB AXIS BREAKS
#
# Coordinates remain transformed,
# but labels show values on the original Simpson scale.
# ============================================================

trb_breaks_original <- c(
  0.65,
  0.90,
  0.99,
  0.999,
  1
)

trb_breaks_transformed <- -log10(
  1 - trb_breaks_original
)

trb_labels <- c(
  "0.65",
  "0.90",
  "0.99",
  "0.999",
  "1"
)

# ============================================================
# 2. LOAD FINAL DATASET
# ============================================================

dat <- readRDS(
  file.path(data_dir, "localized_RCC_analysis_data.rds")
)

# ============================================================
# 3. PREPARE VARIABLES
# ============================================================

dat <- dat %>%
  mutate(
    kit = factor(
      kit,
      levels = c("Kit 1", "Kit 2")
    ),

    # Transform TCRbeta Simpson for visualisation
    TRB_plot = -log10(1 - TRB)
  )


# ============================================================
# 4. TRB DISTRIBUTION DATA
# ============================================================

trb_dist <- dat %>%
  filter(
    !is.na(TRB),
    !is.na(normalized_shannon),
    !is.na(kit)
  )

cat("\nTRB samples by sequencing kit:\n")

print(
  trb_dist %>%
    count(kit)
)


# ============================================================
# 5. DISTRIBUTION TESTS
# ============================================================

wilcox_simpson <- wilcox.test(
  TRB ~ kit,
  data = trb_dist,
  exact = FALSE
)

wilcox_shannon <- wilcox.test(
  normalized_shannon ~ kit,
  data = trb_dist,
  exact = FALSE
)

cat("\nWilcoxon Gini-Simpson:\n")
print(wilcox_simpson)

cat("\nWilcoxon normalised Shannon:\n")
print(wilcox_shannon)

# ============================================================
# 6. HELPER FOR P-VALUE LABELS
# ============================================================

format_p <- function(p) {
  if (p < 0.001) {
    "P < 0.001"
  } else {
    paste0(
      "P = ",
      formatC(
        p,
        format = "f",
        digits = 3
      )
    )
  }
}


# ============================================================
# FIGURE s15
# SEQUENCING KIT COMPARISON
# ============================================================


# ============================================================
# s15A. SIMPSON
# ============================================================

p_s15a <- ggplot(
  trb_dist,
  aes(
    x = kit,
    y = TRB_plot,
    fill = kit
  )
) +
  geom_violin(
    width = 0.8,
    trim = FALSE,
    alpha = 0.35,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.22,
    outlier.shape = NA,
    alpha = 0.65
  ) +
  geom_jitter(
    width = 0.08,
    height = 0,
    alpha = 0.45,
    size = 1.3
  ) +
  annotate(
    "text",
    x = 1.5,
    y = Inf,
    label = format_p(
      wilcox_simpson$p.value
    ),
    vjust = 1.5,
    size = 3.5
  ) +
  scale_y_continuous(
    breaks = trb_breaks_transformed,
    labels = trb_labels
  ) +
  labs(
    x = NULL,
    y = "TCRβ Gini-Simpson diversity"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "none"
  )


# ============================================================
# s15B. NORMALIZED SHANNON
# ============================================================

p_s15b <- ggplot(
  trb_dist,
  aes(
    x = kit,
    y = normalized_shannon,
    fill = kit
  )
) +
  geom_violin(
    width = 0.8,
    trim = FALSE,
    alpha = 0.35,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.22,
    outlier.shape = NA,
    alpha = 0.65
  ) +
  geom_jitter(
    width = 0.08,
    height = 0,
    alpha = 0.45,
    size = 1.3
  ) +
  annotate(
    "text",
    x = 1.5,
    y = Inf,
    label = format_p(
      wilcox_shannon$p.value
    ),
    vjust = 1.5,
    size = 3.5
  ) +
  labs(
    x = NULL,
    y = "TCRβ normalized Shannon diversity"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "none"
  )


# ============================================================
# s15C. SIMPSON ECDF
# ============================================================

p_s15c <- ggplot(
  trb_dist,
  aes(
    x = TRB_plot,
    colour = kit
  )
) +
  stat_ecdf(
    linewidth = 0.9
  ) +
  scale_x_continuous(
    breaks = trb_breaks_transformed,
    labels = trb_labels
  ) +
  labs(
    x = "TCRβ Gini-Simpson diversity",
    y = "Cumulative proportion",
    colour = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "top"
  )


# ============================================================
# COMBINE FIGURE s15
# ============================================================

fig_s15 <- (
  p_s15a |
    p_s15b |
    p_s15c
) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 14
    )
  )

ggsave(
  filename = file.path(
    out_dir,
    "Supplementary_TRB.pdf"
  ),
  plot = fig_s15,
  width = 10.5,
  height = 3.8
)


ggsave(
  filename = file.path(
    out_dir,
    "Supplementary_TRB.png"
  ),
  plot = fig_s15,
  width = 10.5,
  height = 3.8,
  dpi = 600
)
