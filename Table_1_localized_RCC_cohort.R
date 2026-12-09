# ============================================================
# TABLE 1
# CHARACTERISTICS OF THE LOCALISED RCC COHORT
#
# Patient characteristics, clinical outcomes, and
# availability of sjTREC and TCRbeta repertoire data
# ============================================================


library(tidyverse)
library(gtsummary)
library(flextable)

# ============================================================
# 1. DIRECTORIES
# ============================================================

data_dir <- "data/"
out_dir <- "results/Table_1/"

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
# 3. PREPARE TABLE VARIABLES
# ============================================================

histology_labels <- c(
  ccRCC = "Clear cell",
  pRCC = "Papillary",
  chRCC = "Chromophobe"
)


patients <- dat %>%
  transmute(
    age = as.numeric(age_surgery),
    sex = factor(
      gender,
      levels = c(
        "Man",
        "Woman"
      ),
      labels = c(
        "Men",
        "Women"
      )
    ),
    histology = coalesce(
      histology_labels[subtype_PatoMcode],
      "Not recorded"
    ),
    stage = case_when(
      as.character(stadium_con) == "1" ~ "I",
      as.character(stadium_con) == "2" ~ "II",
      as.character(stadium_con) == "3" ~ "III",
      as.character(stadium_con) == "local" ~ "Localized, stage not specified"
    ),
    leibovich = case_when(
      as.character(Leibovich) == "low" ~ "Low",
      as.character(Leibovich) == "intermediate" ~ "Intermediate",
      as.character(Leibovich) == "high" ~ "High"
    ),
    follow_up = as.numeric(time_year_surgery),
    recurrence = rec == 1,
    death = death == 1,
    has_trec = has_sjTREC,
    has_trb = has_TRB,
    histology = factor(
      histology,
      levels = c(
        "Clear cell",
        "Papillary",
        "Chromophobe",
        "Not recorded"
      )
    ),
    stage = factor(
      stage,
      levels = c(
        "I",
        "II",
        "III",
        "Localized, stage not specified"
      )
    ),
    leibovich = factor(
      leibovich,
      levels = c(
        "Low",
        "Intermediate",
        "High"
      )
    )
  )


# ============================================================
# 4. CHECK NUMBERS
# ============================================================

cat(
  "Final localized RCC cohort:",
  nrow(patients),
  "\n"
)

cat(
  "sjTREC available:",
  sum(
    patients$has_trec,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "TRB available:",
  sum(
    patients$has_trb,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Both biomarkers available:",
  sum(
    patients$has_trec &
      patients$has_trb,
    na.rm = TRUE
  ),
  "\n"
)


# ============================================================
# 5. TABLE 1
# ============================================================

table1 <- patients %>%
  select(
    age,
    sex,
    histology,
    stage,
    leibovich,
    follow_up,
    recurrence,
    death,
    has_trec,
    has_trb
  ) %>%
  tbl_summary(
    label = list(
      age ~ "Age, yr",
      sex ~ "Sex",
      histology ~ "Histology",
      stage ~ "Tumor stage",
      leibovich ~ "Leibovich risk group",
      follow_up ~ "Follow-up, yr",
      recurrence ~ "Recurrence",
      death ~ "Death",
      has_trec ~ "sjTREC measurement available",
      has_trb ~ "TCRβ repertoire available"
    ),
    type = list(
      sex ~ "categorical",
      histology ~ "categorical",
      stage ~ "categorical",
      leibovich ~ "categorical",
      recurrence ~ "dichotomous",
      death ~ "dichotomous",
      has_trec ~ "dichotomous",
      has_trb ~ "dichotomous"
    ),
    value = list(
      recurrence ~ TRUE,
      death ~ TRUE,
      has_trec ~ TRUE,
      has_trb ~ TRUE
    ),
    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      age ~ 0,
      follow_up ~ 1,
      all_categorical() ~ c(0, 1)
    ),
    missing = "ifany",
    missing_text = "Not recorded"
  ) %>%
  modify_header(
    label = "**Characteristic**",
    stat_0 = "**N = {N}**"
  ) %>%
  bold_labels()


# Show table in RStudio
table1


# ============================================================
# 6. CONVERT TO FLEXTABLE
# ============================================================

table1_ft <- table1 %>%
  as_flex_table() %>%
  flextable::font(
    fontname = "Times New Roman",
    part = "all"
  ) %>%
  fontsize(
    size = 10,
    part = "all"
  ) %>%
  padding(
    padding.top = 2.5,
    padding.bottom = 2.5,
    part = "all"
  ) %>%
  line_spacing(
    space = 1,
    part = "all"
  ) %>%
  autofit()


# Show formatted flextable
table1_ft

# ============================================================
# 7. SAVE TABLE
# ============================================================

save_as_docx(
  table1_ft,
  path = file.path(
    out_dir,
    "Table_1_localized_RCC_cohort.docx"
  )
)
