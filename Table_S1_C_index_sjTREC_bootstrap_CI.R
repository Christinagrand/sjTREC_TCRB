# ============================================================
# SUPPLEMENTARY TABLE S1: sjTREC C-INDEX ANALYSIS
#
# Recurrence-free survival
#
# Models:
#   1. Leibovich only
#   2. Leibovich + sjTREC high/low
#
# Uses all eligible patients with sjTREC.
# TRB is NOT required.
#
# C-index is optimism-corrected using bootstrap resampling.
# ============================================================

library(tidyverse)
library(survival)
library(officer)
library(flextable)

# ============================================================
# 1. DIRECTORIES
# ============================================================

data_dir <- "data/"
out_dir <- "results/C_index/"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

input_file <- file.path(
  data_dir,
  "localized_RCC_analysis_data.rds"
)

stopifnot(file.exists(input_file))

cat("Input:", input_file, "\n")
cat("Output:", out_dir, "\n")

# ============================================================
# 2. LOAD DATA
#
# rec, t_rec and Leibovich are already created in the
# final dataset.
# ============================================================

dat <- readRDS(input_file)
dat <- dat %>%
  filter(
    !is.na(sjTREC),
    !is.na(sjTREC_group),
    !is.na(Leibovich),
    !is.na(t_rec_surgery),
    !is.na(rec)
  ) %>%
  droplevels()


cat(
  "\nPatients kept:", nrow(dat),
  "\nRecurrences:", sum(dat$rec),
  "\n"
)


# ============================================================
# 4. MODEL FITTING FUNCTION
# ============================================================

fit_models <- function(d) {
  list(
    "Leibovich only" =
      coxph(
        Surv(t_rec_surgery, rec) ~ Leibovich,
        data = d,
        x = TRUE
      ),
    "Leibovich + sjTREC" =
      coxph(
        Surv(t_rec_surgery, rec) ~ Leibovich + sjTREC_group,
        data = d,
        x = TRUE
      )
  )
}


# ============================================================
# 5. C-INDEX FUNCTION
#
# Predict risk from fitted model in dataset d and calculate
# Harrell's concordance index.
# ============================================================
get_cindex <- function(fit, d) {
  risk <- predict(
    fit,
    newdata = d,
    type = "lp"
  )

  concordance(
    Surv(t_rec_surgery, rec) ~ risk,
    data = d,
    reverse = TRUE
  )$concordance
}


# ============================================================
# 6. BOOTSTRAP OPTIMISM CORRECTION
#
# Corrected C =
# apparent C - mean(bootstrap C - test C)
# ============================================================

get_corrected_cindex <- function(
  d,
  B = 2000,
  seed = 1
) {
  set.seed(seed)


  # ----------------------------------------------------------
  # Apparent performance
  # Fit on original data and evaluate on original data
  # ----------------------------------------------------------

  models <- fit_models(d)

  apparent <- sapply(
    models,
    function(fit) {
      get_cindex(
        fit,
        d
      )
    }
  )


  # ----------------------------------------------------------
  # Bootstrap optimism
  # ----------------------------------------------------------

  optimism <- matrix(
    NA_real_,
    nrow = B,
    ncol = length(models),
    dimnames = list(
      NULL,
      names(models)
    )
  )


  # ============================================================
  # Bootstrap optimism
  # ============================================================

  for (b in seq_len(B)) {
    # Create bootstrap sample
    boot_index <- sample(
      seq_len(nrow(d)),
      size = nrow(d),
      replace = TRUE
    )

    boot <- d[
      boot_index, ,
      drop = FALSE
    ]

    # Fit models on bootstrap sample
    boot_models <- tryCatch(
      fit_models(boot),
      error = function(e) NULL
    )
    if (is.null(boot_models)) next

    # FIRST MODEL: Leibovich only

    c_boot_1 <- get_cindex(
      boot_models[[1]],
      boot
    )

    c_test_1 <- get_cindex(
      boot_models[[1]],
      d
    )

    optimism_1 <- c_boot_1 - c_test_1


    # SECOND MODEL: Leibovich + sjTREC

    c_boot_2 <- get_cindex(
      boot_models[[2]],
      boot
    )

    c_test_2 <- get_cindex(
      boot_models[[2]],
      d
    )

    optimism_2 <- c_boot_2 - c_test_2


    # Store optimism for this bootstrap iteration
    optimism[b, ] <- c(
      optimism_1,
      optimism_2
    )
  }


  # ----------------------------------------------------------
  # Mean optimism and corrected C
  # ----------------------------------------------------------

  n_valid <- sum(complete.cases(optimism))
  if (n_valid < 0.95 * B) {
    stop("Fewer than 95% of inner bootstrap iterations succeeded.")
  }

  mean_optimism <- colMeans(
    optimism,
    na.rm = TRUE
  )


  tibble(
    Model = names(models),
    Apparent_C = apparent,
    Optimism = mean_optimism,
    Corrected_C =
      apparent - mean_optimism
  )
}


# ============================================================
# 7. RUN ANALYSIS FUNCTION
# ============================================================

run_analysis <- function(
  d,
  analysis_name,
  B = 2000
) {
  models <- fit_models(
    d
  )


  cindex_results <- get_corrected_cindex(
    d,
    B = B
  )


  # ----------------------------------------------------------
  # Likelihood ratio test
  # Does sjTREC improve model fit beyond Leibovich?
  # ----------------------------------------------------------

  lrt_p <- anova(
    models[[1]],
    models[[2]],
    test = "LRT"
  )[2, "Pr(>|Chi|)"]


  # ----------------------------------------------------------
  # Baseline corrected C
  # ----------------------------------------------------------

  baseline_c <- cindex_results$Corrected_C[
    cindex_results$Model ==
      "Leibovich only"
  ]


  # ----------------------------------------------------------
  # Results
  # ----------------------------------------------------------

  cindex_results %>%
    mutate(
      Analysis = analysis_name,
      N = nrow(d),
      Recurrences = sum(d$rec),
      Delta_corrected_C =
        Corrected_C - baseline_c,
      LRT_p = lrt_p
    ) %>%
    select(
      Analysis,
      Model,
      N,
      Recurrences,
      Apparent_C,
      Optimism,
      Corrected_C,
      Delta_corrected_C,
      LRT_p
    )
}


# ============================================================
# 8. ALL LOCALISED PATIENTS
# ============================================================

results_all <- run_analysis(
  dat,
  analysis_name = "All patients",
  B = 2000
)


# ============================================================
# 9. INTERMEDIATE + HIGH LEIBOVICH
#
# Uses same sjTREC median cut-off as full cohort.
# ============================================================

dat_ih <- dat %>%
  filter(
    Leibovich %in%
      c(
        "intermediate",
        "high"
      )
  ) %>%
  droplevels()


cat(
  "\nIntermediate/high patients:",
  nrow(dat_ih),
  "\nRecurrences:",
  sum(dat_ih$rec),
  "\n"
)


results_ih <- run_analysis(
  dat_ih,
  analysis_name = "Intermediate/high",
  B = 2000
)


# ============================================================
# 10. COMBINE RESULTS
# ============================================================

results <- bind_rows(
  results_all,
  results_ih
)

# ============================================================
# 11. NESTED BOOTSTRAP CI FOR OPTIMISM-CORRECTED DELTA C
#
# Outer resampling estimates uncertainty; each outer sample
# gets its own inner bootstrap optimism correction.
# ============================================================

B_outer <- 1000
B_inner <- 1000

get_delta_c_ci <- function(d, B_outer, B_inner, seed = 123) {
  set.seed(seed)

  # Draw outer samples before functions change the random seed
  outer_indices <- replicate(
    B_outer,
    sample.int(nrow(d), size = nrow(d), replace = TRUE),
    simplify = FALSE
  )

  delta_boot <- rep(NA_real_, B_outer)
  c1_boot <- rep(NA_real_, B_outer)
  c2_boot <- rep(NA_real_, B_outer)

  for (b in seq_len(B_outer)) {
    outer_data <- d[outer_indices[[b]], , drop = FALSE]
    if (b %% 50 == 0) {
      cat("Completed", b, "of", B_outer, "outer iterations\n")
    }
    corrected <- tryCatch(
      suppressWarnings(
        get_corrected_cindex(
          outer_data,
          B = B_inner,
          seed = seed + b
        )
      ),
      error = function(e) NULL
    )

    if (!is.null(corrected) && all(is.finite(corrected$Corrected_C))) {
      c1_boot[b] <- corrected$Corrected_C[
        corrected$Model == "Leibovich only"
      ]

      c2_boot[b] <- corrected$Corrected_C[
        corrected$Model == "Leibovich + sjTREC"
      ]
      delta_boot[b] <-
        corrected$Corrected_C[corrected$Model == "Leibovich + sjTREC"] -
        corrected$Corrected_C[corrected$Model == "Leibovich only"]
    }
  }

  valid <- delta_boot[is.finite(delta_boot)]
  cat(
    "Successful outer bootstrap iterations:", length(valid),
    "of", B_outer, "\n"
  )

  if (length(valid) < 0.95 * B_outer) {
    stop("Fewer than 95% of outer bootstrap iterations succeeded.")
  }

  tibble(
    Model = c("Leibovich only", "Leibovich + sjTREC"),
    Corrected_CI_low = c(
      quantile(c1_boot, 0.025, na.rm = TRUE),
      quantile(c2_boot, 0.025, na.rm = TRUE)
    ),
    Corrected_CI_high = c(
      quantile(c1_boot, 0.975, na.rm = TRUE),
      quantile(c2_boot, 0.975, na.rm = TRUE)
    ),
    CI_low = c(
      NA_real_,
      quantile(valid, 0.025)
    ),
    CI_high = c(
      NA_real_,
      quantile(valid, 0.975)
    )
  )
}

ci_all <- get_delta_c_ci(
  dat,
  B_outer = B_outer, B_inner = B_inner, seed = 123
) %>% mutate(Analysis = "All patients")

ci_ih <- get_delta_c_ci(
  dat_ih,
  B_outer = B_outer, B_inner = B_inner, seed = 456
) %>% mutate(Analysis = "Intermediate/high")

results <- results %>%
  left_join(
    bind_rows(ci_all, ci_ih),
    by = c("Analysis", "Model")
  )

print(results)

# ============================================================
# 12. FORMAT WORD TABLE
# ============================================================

tab <- results %>%
  mutate(
    Apparent_C =
      sprintf(
        "%.4f",
        Apparent_C
      ),
    Optimism =
      sprintf(
        "%.4f",
        Optimism
      ),
    Corrected_C = sprintf(
      "%.4f (%.4f to %.4f)",
      Corrected_C, Corrected_CI_low, Corrected_CI_high
    ),
    Delta = case_when(
      Model == "Leibovich only" ~ "Reference",
      TRUE ~ sprintf(
        "%+.4f (%.4f to %.4f)",
        Delta_corrected_C, CI_low, CI_high
      )
    ),
    LRT_p =
      case_when(
        Model == "Leibovich only" ~
          "—",
        LRT_p < 0.001 ~
          "<0.001",
        TRUE ~
          sprintf(
            "%.3f",
            LRT_p
          )
      )
  )


# ============================================================
# 13. ADD POPULATION LABEL ROWS
# ============================================================

tab_list <- list()


for (a in unique(tab$Analysis)) {
  rows_a <- tab %>%
    filter(
      Analysis == a
    )


  label <- paste0(
    if_else(
      a == "Intermediate/high",
      "Intermediate/high Leibovich",
      a
    ),
    " (n = ",
    rows_a$N[1],
    "; ",
    rows_a$Recurrences[1],
    " recurrences)"
  )


  tab_list[[a]] <- bind_rows(
    tibble(
      Model = label,
      is_group = TRUE
    ),
    rows_a %>%
      mutate(
        is_group = FALSE
      )
  )
}


tab_out <- bind_rows(
  tab_list
) %>%
  mutate(
    across(
      c(
        Apparent_C,
        Optimism,
        Corrected_C,
        Delta,
        LRT_p
      ),
      ~ replace_na(
        .x,
        ""
      )
    )
  )


group_rows <- which(
  tab_out$is_group
)


# ============================================================
# 14. BUILD FLEXTABLE
# ============================================================

line <- fp_border(
  color = "black",
  width = 1
)


ft <- flextable(
  tab_out,
  col_keys = c(
    "Model",
    "Apparent_C",
    "Optimism",
    "Corrected_C",
    "Delta",
    "LRT_p"
  )
) %>%
  set_header_labels(
    Model =
      "Model",
    Apparent_C =
      "Apparent C",
    Optimism =
      "Optimism",
    Corrected_C = "Corrected C (95% CI)",
    Delta =
      "\u0394C (95% CI)",
    LRT_p =
      "LRT p"
  ) %>%
  flextable::font(
    fontname = "Arial",
    part = "all"
  ) %>%
  fontsize(
    size = 10,
    part = "all"
  ) %>%
  bold(
    part = "header"
  ) %>%
  border_remove() %>%
  hline_top(
    part = "header",
    border = line
  ) %>%
  hline_bottom(
    part = "header",
    border = line
  ) %>%
  hline_bottom(
    part = "body",
    border = line
  ) %>%
  merge_h_range(
    i = group_rows,
    j1 = "Model",
    j2 = "LRT_p"
  ) %>%
  bold(
    i = group_rows,
    part = "body"
  ) %>%
  bg(
    i = group_rows,
    bg = "#EDEDED",
    part = "body"
  ) %>%
  align(
    j = 2:6,
    align = "center",
    part = "all"
  ) %>%
  align(
    j = 1,
    align = "left",
    part = "all"
  ) %>%
  width(
    j = 1,
    width = 1.9
  ) %>%
  width(
    j = c(2, 3, 6),
    width = 0.65
  ) %>%
  width(
    j = c(4, 5),
    width = 1.65
  ) %>%
  set_table_properties(
    layout = "fixed"
  ) %>%
  padding(
    padding.top = 3,
    padding.bottom = 3,
    part = "all"
  )


# ============================================================
# 15. FOOTNOTES
# ============================================================

ft <- ft %>%
  add_footer_lines(
    values = c(
      paste0(
        "Corrected C = apparent C minus mean optimism ",
        "from 2,000 bootstrap resamples."
      )
    )
  ) %>%
  flextable::font(
    fontname = "Arial",
    part = "footer"
  ) %>%
  fontsize(
    size = 8,
    part = "footer"
  ) %>%
  align(
    align = "left",
    part = "footer"
  )

# ============================================================
# 16. SAVE WORD TABLE
# ============================================================

title <- fpar(
  ftext(
    "C-index for recurrence: Leibovich score alone and with sjTREC",
    fp_text(
      bold = TRUE,
      font.size = 11,
      font.family = "Arial"
    )
  )
)

doc <- read_docx() %>%
  body_add_fpar(title) %>%
  body_add_flextable(ft)

print(
  doc,
  target = file.path(
    out_dir,
    "C_index_sjTREC_bootstrap_CI.docx"
  )
)
