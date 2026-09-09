# ==============================================================================
# Reproducible statistical analysis
# Experimental Gerontology manuscript EXG-D-26-01285
# Adjunctive neuromuscular electrical stimulation and cognitive-motor
# interference during gait in older inpatients
# ==============================================================================

command_line_arguments <- commandArgs(trailingOnly = TRUE)

if (length(command_line_arguments) >= 1L) {
  data_path <- command_line_arguments[1L]
} else {
  message("Select DTC_manuscript_dataset_v2.csv")
  data_path <- file.choose()
}

data_path <- normalizePath(data_path, mustWork = TRUE)

if (length(command_line_arguments) >= 2L) {
  output_directory <- command_line_arguments[2L]
} else {
  output_directory <- file.path(dirname(data_path), "DTC_analysis_outputs")
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
output_directory <- normalizePath(output_directory, mustWork = TRUE)

required_packages <- c(
  "lme4",
  "lmerTest",
  "pbkrtest",
  "sandwich",
  "lmtest",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before running this script: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(ggplot2)
})

options(contrasts = c("contr.treatment", "contr.poly"))

data <- read.csv(
  data_path,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)

required_variables <- c(
  "ID", "Group", "Age", "Sex", "Education", "BMI",
  "TUG_ST_PRE", "TUG_ST_POST", "TUG_DT_PRE", "TUG_DT_POST",
  "DTC_PRE", "DTC_POST", "DTC_complete"
)

missing_variables <- setdiff(required_variables, names(data))

if (length(missing_variables) > 0L) {
  stop(
    "The selected dataset does not contain: ",
    paste(missing_variables, collapse = ", ")
  )
}

if (anyDuplicated(data$ID)) {
  stop("Participant identifiers must be unique in the wide-format dataset.")
}

data$Group <- as.integer(data$Group)
data$Sex <- as.integer(data$Sex)
data$DTC_complete <- as.integer(data$DTC_complete)

if (!all(stats::na.omit(unique(data$Group)) %in% c(0L, 1L))) {
  stop("Group must be coded 0 for NMES and 1 for usual care.")
}

if (!all(stats::na.omit(unique(data$Sex)) %in% c(0L, 1L))) {
  stop("Sex must be coded 0 for female and 1 for male.")
}

data$Group_label <- factor(
  data$Group,
  levels = c(0L, 1L),
  labels = c("NMES", "Usual care")
)

data$Group_ancova <- factor(
  data$Group,
  levels = c(1L, 0L),
  labels = c("Usual care", "NMES")
)

data$Sex_label <- factor(
  data$Sex,
  levels = c(0L, 1L),
  labels = c("Female", "Male")
)

write_result <- function(object, filename, row.names = FALSE) {
  write.csv(
    object,
    file.path(output_directory, filename),
    row.names = row.names,
    na = ""
  )
}

build_long <- function(source, pre_variable, post_variable, outcome_name) {
  baseline <- source[, c("ID", "Group", "Age", "Sex", "BMI")]
  baseline$Time <- 0
  baseline[[outcome_name]] <- source[[pre_variable]]

  post_intervention <- source[, c("ID", "Group", "Age", "Sex", "BMI")]
  post_intervention$Time <- 1
  post_intervention[[outcome_name]] <- source[[post_variable]]

  long_data <- rbind(baseline, post_intervention)
  long_data <- long_data[!is.na(long_data[[outcome_name]]), , drop = FALSE]
  long_data$ID <- factor(long_data$ID)
  long_data$Group <- factor(
    long_data$Group,
    levels = c(0L, 1L),
    labels = c("NMES", "Usual care")
  )
  rownames(long_data) <- NULL
  long_data
}

extract_lmm_interaction <- function(
    model,
    analysis,
    degrees_of_freedom_method,
    n_observations,
    n_subjects) {
  coefficient_table <- summary(
    model,
    ddf = degrees_of_freedom_method
  )$coefficients

  interaction_term <- grep(
    "^Time:Group|^Group.*:Time$",
    rownames(coefficient_table),
    value = TRUE
  )

  if (length(interaction_term) != 1L) {
    stop("The Time by Group interaction could not be identified uniquely.")
  }

  result <- coefficient_table[interaction_term, ]
  critical_value <- qt(0.975, df = result["df"])

  data.frame(
    Analysis = analysis,
    Term = "Time by Group",
    Estimate = unname(result["Estimate"]),
    SE = unname(result["Std. Error"]),
    df = unname(result["df"]),
    CI_low = unname(result["Estimate"] - critical_value * result["Std. Error"]),
    CI_high = unname(result["Estimate"] + critical_value * result["Std. Error"]),
    t = unname(result["t value"]),
    p = unname(result["Pr(>|t|)"]),
    N_observations = n_observations,
    N_subjects = n_subjects,
    N_parameters = length(lme4::fixef(model)) + length(lme4::getME(model, "theta")) + 1L,
    Singular = lme4::isSingular(model),
    stringsAsFactors = FALSE
  )
}

mean_sd_ci <- function(values) {
  values <- values[!is.na(values)]
  sample_size <- length(values)
  sample_mean <- mean(values)
  sample_sd <- sd(values)
  margin <- qt(0.975, df = sample_size - 1L) * sample_sd / sqrt(sample_size)

  c(
    n = sample_size,
    mean = sample_mean,
    sd = sample_sd,
    CI_low = sample_mean - margin,
    CI_high = sample_mean + margin
  )
}

standardized_mean_difference <- function(complete_values, incomplete_values) {
  complete_values <- complete_values[!is.na(complete_values)]
  incomplete_values <- incomplete_values[!is.na(incomplete_values)]
  n_complete <- length(complete_values)
  n_incomplete <- length(incomplete_values)
  pooled_sd <- sqrt(
    ((n_complete - 1L) * var(complete_values) +
       (n_incomplete - 1L) * var(incomplete_values)) /
      (n_complete + n_incomplete - 2L)
  )
  (mean(complete_values) - mean(incomplete_values)) / pooled_sd
}

validation_checks <- data.frame(
  Check = character(),
  Observed = numeric(),
  Expected = numeric(),
  Tolerance = numeric(),
  Passed = logical(),
  stringsAsFactors = FALSE
)

add_validation_check <- function(label, observed, expected, tolerance = 1e-6) {
  validation_checks <<- rbind(
    validation_checks,
    data.frame(
      Check = label,
      Observed = as.numeric(observed),
      Expected = as.numeric(expected),
      Tolerance = tolerance,
      Passed = isTRUE(abs(observed - expected) <= tolerance),
      stringsAsFactors = FALSE
    )
  )
}

# ==============================================================================
# Dataset audit and participant flow
# ==============================================================================

data$DTC_PRE_recalculated <- with(
  data,
  ifelse(
    !is.na(TUG_ST_PRE) & !is.na(TUG_DT_PRE),
    100 * (TUG_DT_PRE - TUG_ST_PRE) / TUG_ST_PRE,
    NA_real_
  )
)

data$DTC_POST_recalculated <- with(
  data,
  ifelse(
    !is.na(TUG_ST_POST) & !is.na(TUG_DT_POST),
    100 * (TUG_DT_POST - TUG_ST_POST) / TUG_ST_POST,
    NA_real_
  )
)

maximum_dtc_difference <- max(
  abs(c(
    data$DTC_PRE - data$DTC_PRE_recalculated,
    data$DTC_POST - data$DTC_POST_recalculated
  )),
  na.rm = TRUE
)

recalculated_complete <- complete.cases(
  data[, c("TUG_ST_PRE", "TUG_DT_PRE", "TUG_ST_POST", "TUG_DT_POST")]
)

if (!all(recalculated_complete == (data$DTC_complete == 1L))) {
  stop("DTC_complete does not agree with the availability of all four TUG measurements.")
}

completion_summary <- data.frame(
  Group = c("NMES", "Usual care"),
  Total = c(sum(data$Group == 0L), sum(data$Group == 1L)),
  DTC_complete = c(
    sum(data$Group == 0L & data$DTC_complete == 1L),
    sum(data$Group == 1L & data$DTC_complete == 1L)
  ),
  stringsAsFactors = FALSE
)

completion_summary$Percent_complete <-
  100 * completion_summary$DTC_complete / completion_summary$Total

completion_table <- table(data$Group_label, data$DTC_complete)
completion_fisher_test <- fisher.test(completion_table)
completion_summary$Fisher_exact_p <- completion_fisher_test$p.value

write_result(completion_summary, "01_DTC_completeness_by_group.csv")

add_validation_check("Total sample size", nrow(data), 29, 0)
add_validation_check("NMES sample size", sum(data$Group == 0L), 14, 0)
add_validation_check("Usual-care sample size", sum(data$Group == 1L), 15, 0)
add_validation_check("Complete-case sample size", sum(data$DTC_complete == 1L), 19, 0)
add_validation_check("Maximum DTC recalculation difference", maximum_dtc_difference, 0, 1e-10)
add_validation_check("Fisher exact p value", completion_fisher_test$p.value, 0.699850074962519, 1e-12)

complete_case <- data[data$DTC_complete == 1L, , drop = FALSE]
complete_case$DTC_change <- complete_case$DTC_POST - complete_case$DTC_PRE

# ==============================================================================
# Complete-case and incomplete-case descriptors
# ==============================================================================

descriptor_variables <- c("Age", "BMI", "Education")

complete_incomplete_results <- do.call(
  rbind,
  lapply(descriptor_variables, function(variable) {
    complete_values <- data[[variable]][data$DTC_complete == 1L]
    incomplete_values <- data[[variable]][data$DTC_complete == 0L]
    complete_summary <- mean_sd_ci(complete_values)
    incomplete_summary <- mean_sd_ci(incomplete_values)

    data.frame(
      Variable = variable,
      Complete_n = complete_summary["n"],
      Complete_mean = complete_summary["mean"],
      Complete_SD = complete_summary["sd"],
      Incomplete_n = incomplete_summary["n"],
      Incomplete_mean = incomplete_summary["mean"],
      Incomplete_SD = incomplete_summary["sd"],
      Standardized_mean_difference = standardized_mean_difference(
        complete_values,
        incomplete_values
      ),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
)

write_result(complete_incomplete_results, "02_complete_vs_incomplete.csv")

table_1_continuous <- do.call(
  rbind,
  lapply(descriptor_variables, function(variable) {
    do.call(
      rbind,
      lapply(c(0L, 1L), function(group_code) {
        result <- mean_sd_ci(
          complete_case[[variable]][complete_case$Group == group_code]
        )
        data.frame(
          Variable = variable,
          Group = if (group_code == 0L) "NMES" else "Usual care",
          n = result["n"],
          Mean = result["mean"],
          SD = result["sd"],
          row.names = NULL,
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

table_1_sex <- data.frame(
  Sex = rep(c("Female", "Male"), each = 2L),
  Group = rep(c("NMES", "Usual care"), times = 2L),
  n = c(
    sum(complete_case$Group == 0L & complete_case$Sex == 0L),
    sum(complete_case$Group == 1L & complete_case$Sex == 0L),
    sum(complete_case$Group == 0L & complete_case$Sex == 1L),
    sum(complete_case$Group == 1L & complete_case$Sex == 1L)
  ),
  stringsAsFactors = FALSE
)

write_result(table_1_continuous, "03_Table1_continuous.csv")
write_result(table_1_sex, "03_Table1_sex.csv")

# Weight, height, hand preference, admission diagnoses, and comorbidity
# categories are not present in the analysis CSV and are not recalculated here.

# ==============================================================================
# Raw TUG and DTC values
# ==============================================================================

raw_variables <- c(
  "TUG_ST_PRE", "TUG_ST_POST",
  "TUG_DT_PRE", "TUG_DT_POST",
  "DTC_PRE", "DTC_POST"
)

raw_tug_dtc <- do.call(
  rbind,
  lapply(raw_variables, function(variable) {
    do.call(
      rbind,
      lapply(c(0L, 1L), function(group_code) {
        result <- mean_sd_ci(
          complete_case[[variable]][complete_case$Group == group_code]
        )
        data.frame(
          Variable = variable,
          Group = if (group_code == 0L) "NMES" else "Usual care",
          n = result["n"],
          Mean = result["mean"],
          SD = result["sd"],
          CI_low = result["CI_low"],
          CI_high = result["CI_high"],
          row.names = NULL,
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

write_result(raw_tug_dtc, "04_raw_TUG_DTC.csv")

add_validation_check(
  "Baseline DTC mean, NMES",
  mean(complete_case$DTC_PRE[complete_case$Group == 0L]),
  39.026573198104,
  1e-10
)
add_validation_check(
  "Baseline DTC mean, usual care",
  mean(complete_case$DTC_PRE[complete_case$Group == 1L]),
  16.7725736153981,
  1e-10
)

# ==============================================================================
# Change scores and Hedges' g
# ==============================================================================

change_summary <- do.call(
  rbind,
  lapply(c(0L, 1L), function(group_code) {
    result <- mean_sd_ci(
      complete_case$DTC_change[complete_case$Group == group_code]
    )
    data.frame(
      Group = if (group_code == 0L) "NMES" else "Usual care",
      n = result["n"],
      Mean_change = result["mean"],
      SD_change = result["sd"],
      CI_low = result["CI_low"],
      CI_high = result["CI_high"],
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
)

write_result(change_summary, "05_DTC_change_raw.csv")

nmes_change <- complete_case$DTC_change[complete_case$Group == 0L]
usual_care_change <- complete_case$DTC_change[complete_case$Group == 1L]
n_nmes <- length(nmes_change)
n_usual_care <- length(usual_care_change)

pooled_change_sd <- sqrt(
  ((n_nmes - 1L) * var(nmes_change) +
     (n_usual_care - 1L) * var(usual_care_change)) /
    (n_nmes + n_usual_care - 2L)
)

cohen_d <- (mean(nmes_change) - mean(usual_care_change)) / pooled_change_sd
hedges_correction <- 1 - 3 / (4 * (n_nmes + n_usual_care) - 9)
hedges_g <- hedges_correction * cohen_d

cohen_d_variance <-
  (n_nmes + n_usual_care) / (n_nmes * n_usual_care) +
  cohen_d^2 / (2 * (n_nmes + n_usual_care))

hedges_g_se <- hedges_correction * sqrt(cohen_d_variance)
hedges_g_ci <- hedges_g + c(-1, 1) * qnorm(0.975) * hedges_g_se

hedges_g_result <- data.frame(
  Effect = "Hedges' g for DTC change, NMES minus usual care",
  Estimate = hedges_g,
  SE = hedges_g_se,
  CI_low = hedges_g_ci[1L],
  CI_high = hedges_g_ci[2L],
  stringsAsFactors = FALSE
)

write_result(hedges_g_result, "06_Hedges_g.csv")

add_validation_check("Mean DTC change, NMES", mean(nmes_change), -20.2418789463024, 1e-10)
add_validation_check("Mean DTC change, usual care", mean(usual_care_change), 0.440432563655064, 1e-10)
add_validation_check("Hedges' g", hedges_g, -1.501190530622526, 1e-10)
add_validation_check("Hedges' g CI lower", hedges_g_ci[1L], -2.484954713143632, 1e-10)
add_validation_check("Hedges' g CI upper", hedges_g_ci[2L], -0.517426348101420, 1e-10)

# ==============================================================================
# Complete-case DTC mixed-effects models: REML and Kenward-Roger inference
# ==============================================================================

complete_dtc_long <- build_long(
  complete_case,
  "DTC_PRE",
  "DTC_POST",
  "DTC"
)

complete_dtc_long <- complete_dtc_long[
  complete.cases(complete_dtc_long[, c("DTC", "Age", "Sex", "BMI")]),
  ,
  drop = FALSE
]

primary_unadjusted_model <- lmerTest::lmer(
  DTC ~ Time * Group + (1 | ID),
  data = complete_dtc_long,
  REML = TRUE
)

primary_adjusted_model <- lmerTest::lmer(
  DTC ~ Time * Group + Age + Sex + BMI + (1 | ID),
  data = complete_dtc_long,
  REML = TRUE
)

primary_unadjusted_result <- extract_lmm_interaction(
  primary_unadjusted_model,
  "Unadjusted complete-case LMM, REML with Kenward-Roger inference",
  "Kenward-Roger",
  nrow(complete_dtc_long),
  length(unique(complete_dtc_long$ID))
)

primary_adjusted_result <- extract_lmm_interaction(
  primary_adjusted_model,
  "Adjusted complete-case LMM, REML with Kenward-Roger inference",
  "Kenward-Roger",
  nrow(complete_dtc_long),
  length(unique(complete_dtc_long$ID))
)

primary_unadjusted_anova <- anova(
  primary_unadjusted_model,
  ddf = "Kenward-Roger"
)

primary_adjusted_anova <- anova(
  primary_adjusted_model,
  ddf = "Kenward-Roger"
)

primary_unadjusted_result$F <- primary_unadjusted_anova["Time:Group", "F value"]
primary_adjusted_result$F <- primary_adjusted_anova["Time:Group", "F value"]

primary_lmm_results <- rbind(
  primary_unadjusted_result,
  primary_adjusted_result
)

write_result(primary_lmm_results, "07_primary_DTC_LMM.csv")
write_result(
  as.data.frame(primary_unadjusted_anova),
  "07_primary_DTC_LMM_unadjusted_KR_ANOVA.csv",
  row.names = TRUE
)
write_result(
  as.data.frame(primary_adjusted_anova),
  "07_primary_DTC_LMM_adjusted_KR_ANOVA.csv",
  row.names = TRUE
)

capture.output(
  {
    cat("Unadjusted fixed-effect coefficients: REML with Kenward-Roger inference\n")
    print(summary(primary_unadjusted_model, ddf = "Kenward-Roger")$coefficients)
    cat("\nUnadjusted Type III ANOVA: Kenward-Roger inference\n")
    print(primary_unadjusted_anova)
    cat("\nAdjusted fixed-effect coefficients: REML with Kenward-Roger inference\n")
    print(summary(primary_adjusted_model, ddf = "Kenward-Roger")$coefficients)
    cat("\nAdjusted Type III ANOVA: Kenward-Roger inference\n")
    print(primary_adjusted_anova)
  },
  file = file.path(output_directory, "07_primary_DTC_LMM_full_output.txt")
)

for (row_index in seq_len(nrow(primary_lmm_results))) {
  model_label <- if (row_index == 1L) "Unadjusted" else "Adjusted"
  add_validation_check(
    paste(model_label, "primary LMM estimate"),
    primary_lmm_results$Estimate[row_index],
    20.6823115099575,
    1e-8
  )
  add_validation_check(
    paste(model_label, "primary LMM SE"),
    primary_lmm_results$SE[row_index],
    6.046777,
    1e-5
  )
  add_validation_check(
    paste(model_label, "primary LMM df"),
    primary_lmm_results$df[row_index],
    17,
    1e-5
  )
  add_validation_check(
    paste(model_label, "primary LMM p value"),
    primary_lmm_results$p[row_index],
    0.00326066702231999,
    1e-8
  )
  add_validation_check(
    paste(model_label, "primary LMM CI lower"),
    primary_lmm_results$CI_low[row_index],
    7.924727,
    1e-5
  )
  add_validation_check(
    paste(model_label, "primary LMM CI upper"),
    primary_lmm_results$CI_high[row_index],
    33.43990,
    1e-5
  )
}

add_validation_check(
  "Adjusted primary LMM F statistic",
  primary_adjusted_result$F,
  11.6990394679502,
  1e-8
)

# ==============================================================================
# Unadjusted post-intervention comparison and ANCOVA
# ==============================================================================

post_intervention_test <- t.test(
  DTC_POST ~ Group,
  data = complete_case,
  var.equal = FALSE
)

post_intervention_result <- data.frame(
  Analysis = "Unadjusted post-intervention Welch comparison",
  Contrast = "NMES minus usual care",
  Estimate = unname(
    mean(complete_case$DTC_POST[complete_case$Group == 0L]) -
      mean(complete_case$DTC_POST[complete_case$Group == 1L])
  ),
  CI_low = unname(post_intervention_test$conf.int[1L]),
  CI_high = unname(post_intervention_test$conf.int[2L]),
  df = unname(post_intervention_test$parameter),
  p = post_intervention_test$p.value,
  stringsAsFactors = FALSE
)

write_result(post_intervention_result, "08_unadjusted_post_intervention.csv")

ancova_model <- lm(
  DTC_POST ~ Group_ancova + DTC_PRE,
  data = complete_case
)

ancova_adjusted_model <- lm(
  DTC_POST ~ Group_ancova + DTC_PRE + Age + Sex + BMI,
  data = complete_case
)

ancova_slope_model <- lm(
  DTC_POST ~ Group_ancova * DTC_PRE,
  data = complete_case
)

extract_lm_coefficient <- function(model, term, analysis) {
  coefficient <- summary(model)$coefficients[term, ]
  confidence_interval <- confint(model, term, level = 0.95)
  data.frame(
    Analysis = analysis,
    Term = term,
    Estimate = unname(coefficient["Estimate"]),
    SE = unname(coefficient["Std. Error"]),
    df = df.residual(model),
    CI_low = unname(confidence_interval[1L]),
    CI_high = unname(confidence_interval[2L]),
    t = unname(coefficient["t value"]),
    p = unname(coefficient["Pr(>|t|)"]),
    N = nobs(model),
    stringsAsFactors = FALSE
  )
}

ancova_results <- rbind(
  extract_lm_coefficient(
    ancova_model,
    "Group_ancovaNMES",
    "ANCOVA: DTC_POST by group, adjusted for DTC_PRE"
  ),
  extract_lm_coefficient(
    ancova_adjusted_model,
    "Group_ancovaNMES",
    "ANCOVA additionally adjusted for age, sex, and BMI"
  ),
  extract_lm_coefficient(
    ancova_slope_model,
    "Group_ancovaNMES:DTC_PRE",
    "ANCOVA homogeneity-of-slopes diagnostic"
  )
)

write_result(ancova_results, "09_ANCOVA_results.csv")

add_validation_check("Unadjusted post difference", post_intervention_result$Estimate, 1.57168807274845, 1e-10)
add_validation_check("Unadjusted post CI lower", post_intervention_result$CI_low, -17.3467336325797, 1e-10)
add_validation_check("Unadjusted post CI upper", post_intervention_result$CI_high, 20.4901097780766, 1e-10)
add_validation_check("Unadjusted post p value", post_intervention_result$p, 0.860560684033551, 1e-12)
add_validation_check("Baseline-adjusted ANCOVA estimate", ancova_results$Estimate[1L], -22.7486993793809, 1e-10)
add_validation_check("Baseline-adjusted ANCOVA CI lower", ancova_results$CI_low[1L], -40.1561635287303, 1e-10)
add_validation_check("Baseline-adjusted ANCOVA CI upper", ancova_results$CI_high[1L], -5.34123523003145, 1e-10)
add_validation_check("Baseline-adjusted ANCOVA p value", ancova_results$p[1L], 0.0136499509439326, 1e-12)

# ==============================================================================
# ANCOVA influence and robust-inference diagnostics
# ==============================================================================

ancova_cooks_distance <- data.frame(
  ID = complete_case$ID,
  Cooks_distance = cooks.distance(ancova_model),
  stringsAsFactors = FALSE
)

write_result(ancova_cooks_distance, "10_ANCOVA_Cooks_distance.csv")

ancova_hc3_test <- lmtest::coeftest(
  ancova_model,
  vcov. = sandwich::vcovHC(ancova_model, type = "HC3")
)

ancova_hc3_coefficient <- ancova_hc3_test["Group_ancovaNMES", ]
ancova_hc3_critical <- qt(0.975, df = df.residual(ancova_model))

ancova_hc3_result <- data.frame(
  Analysis = "Baseline-adjusted ANCOVA with HC3 robust standard error",
  Estimate = unname(ancova_hc3_coefficient["Estimate"]),
  SE_HC3 = unname(ancova_hc3_coefficient["Std. Error"]),
  CI_low = unname(
    ancova_hc3_coefficient["Estimate"] -
      ancova_hc3_critical * ancova_hc3_coefficient["Std. Error"]
  ),
  CI_high = unname(
    ancova_hc3_coefficient["Estimate"] +
      ancova_hc3_critical * ancova_hc3_coefficient["Std. Error"]
  ),
  p = unname(ancova_hc3_coefficient["Pr(>|t|)"]),
  stringsAsFactors = FALSE
)

write_result(ancova_hc3_result, "11_ANCOVA_HC3.csv")

leave_one_out_ancova <- do.call(
  rbind,
  lapply(seq_len(nrow(complete_case)), function(row_to_omit) {
    reduced_data <- complete_case[-row_to_omit, , drop = FALSE]
    reduced_model <- lm(
      DTC_POST ~ Group_ancova + DTC_PRE,
      data = reduced_data
    )
    result <- extract_lm_coefficient(
      reduced_model,
      "Group_ancovaNMES",
      "Leave-one-out ANCOVA"
    )
    data.frame(
      Omitted_ID = complete_case$ID[row_to_omit],
      result[, c("Estimate", "SE", "df", "CI_low", "CI_high", "t", "p")],
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
)

write_result(leave_one_out_ancova, "12_leave_one_out_ANCOVA.csv")

add_validation_check("ANCOVA HC3 SE", ancova_hc3_result$SE_HC3, 7.79432619367725, 1e-10)
add_validation_check("ANCOVA HC3 p value", ancova_hc3_result$p, 0.0100449508621623, 1e-12)
add_validation_check("Leave-one-out ANCOVA minimum estimate", min(leave_one_out_ancova$Estimate), -26.3320488080055, 1e-9)
add_validation_check("Leave-one-out ANCOVA maximum estimate", max(leave_one_out_ancova$Estimate), -17.9306125299588, 1e-9)

# ==============================================================================
# Participant-level permutation and stratified participant bootstrap
# ==============================================================================

observed_change_difference <- mean(nmes_change) - mean(usual_care_change)
number_of_resamples <- 10000L

RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

set.seed(20260831)

permuted_change_differences <- replicate(
  number_of_resamples,
  {
    permuted_group <- sample(complete_case$Group)
    mean(complete_case$DTC_change[permuted_group == 0L]) -
      mean(complete_case$DTC_change[permuted_group == 1L])
  }
)

permutation_p <-
  (sum(abs(permuted_change_differences) >= abs(observed_change_difference)) + 1L) /
  (number_of_resamples + 1L)

permutation_result <- data.frame(
  Analysis = "Participant-level permutation of DTC change scores",
  Contrast = "NMES minus usual care",
  Observed_difference = observed_change_difference,
  N_permutations = number_of_resamples,
  Two_sided_p = permutation_p,
  stringsAsFactors = FALSE
)

write_result(permutation_result, "13_permutation.csv")

set.seed(20260831)

bootstrap_change_differences <- replicate(
  number_of_resamples,
  {
    mean(sample(nmes_change, replace = TRUE)) -
      mean(sample(usual_care_change, replace = TRUE))
  }
)

bootstrap_interval <- unname(
  quantile(
    bootstrap_change_differences,
    probs = c(0.025, 0.975),
    type = 7
  )
)

bootstrap_result <- data.frame(
  Analysis = "Stratified participant bootstrap of DTC change",
  Contrast = "NMES minus usual care",
  Observed_difference = observed_change_difference,
  Bootstrap_CI_low = bootstrap_interval[1L],
  Bootstrap_CI_high = bootstrap_interval[2L],
  N_bootstrap = number_of_resamples,
  stringsAsFactors = FALSE
)

write_result(bootstrap_result, "14_bootstrap.csv")

add_validation_check("Permutation p value", permutation_p, 0.0046995300469953, 1e-15)
add_validation_check("Bootstrap CI lower", bootstrap_interval[1L], -31.6309461240937, 1e-10)
add_validation_check("Bootstrap CI upper", bootstrap_interval[2L], -9.598110656747, 1e-10)

# ==============================================================================
# Leave-one-out adjusted mixed-effects models
# The manuscript values were obtained with ML and Satterthwaite inference.
# ==============================================================================

leave_one_out_lmm <- do.call(
  rbind,
  lapply(unique(complete_dtc_long$ID), function(id_to_omit) {
    reduced_long <- complete_dtc_long[
      complete_dtc_long$ID != id_to_omit,
      ,
      drop = FALSE
    ]
    reduced_long$ID <- droplevels(reduced_long$ID)
    reduced_model <- lmerTest::lmer(
      DTC ~ Time * Group + Age + Sex + BMI + (1 | ID),
      data = reduced_long,
      REML = FALSE
    )
    result <- extract_lmm_interaction(
      reduced_model,
      "Leave-one-out adjusted LMM",
      "Satterthwaite",
      nrow(reduced_long),
      length(unique(reduced_long$ID))
    )
    data.frame(
      Omitted_ID = as.character(id_to_omit),
      result[, c("Estimate", "SE", "df", "CI_low", "CI_high", "t", "p", "Singular")],
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
)

write_result(leave_one_out_lmm, "15_leave_one_out_LMM.csv")

add_validation_check("Leave-one-out LMM minimum estimate", min(leave_one_out_lmm$Estimate), 18.3272670582468, 1e-8)
add_validation_check("Leave-one-out LMM maximum estimate", max(leave_one_out_lmm$Estimate), 23.2545044375372, 1e-8)

# ==============================================================================
# Available-case DTC mixed-effects models
# The manuscript values were obtained with ML and Satterthwaite inference.
# ==============================================================================

available_dtc_long <- build_long(
  data,
  "DTC_PRE",
  "DTC_POST",
  "DTC"
)

available_dtc_long <- available_dtc_long[
  complete.cases(available_dtc_long[, c("DTC", "Age", "Sex", "BMI")]),
  ,
  drop = FALSE
]
available_dtc_long$ID <- droplevels(available_dtc_long$ID)

available_unadjusted_model <- lmerTest::lmer(
  DTC ~ Time * Group + (1 | ID),
  data = available_dtc_long,
  REML = FALSE
)

available_adjusted_model <- lmerTest::lmer(
  DTC ~ Time * Group + Age + Sex + BMI + (1 | ID),
  data = available_dtc_long,
  REML = FALSE
)

available_case_results <- rbind(
  extract_lmm_interaction(
    available_unadjusted_model,
    "All available DTC observations, unadjusted LMM",
    "Satterthwaite",
    nrow(available_dtc_long),
    length(unique(available_dtc_long$ID))
  ),
  extract_lmm_interaction(
    available_adjusted_model,
    "All available DTC observations, adjusted LMM",
    "Satterthwaite",
    nrow(available_dtc_long),
    length(unique(available_dtc_long$ID))
  )
)

write_result(available_case_results, "16_all_available_DTC.csv")

add_validation_check("Available-case observations", nrow(available_dtc_long), 43, 0)
add_validation_check("Available-case participants", length(unique(available_dtc_long$ID)), 24, 0)
add_validation_check("Available-case adjusted estimate", available_case_results$Estimate[2L], 19.2931822702108, 1e-8)
add_validation_check("Available-case adjusted CI lower", available_case_results$CI_low[2L], 7.36819041565077, 1e-8)
add_validation_check("Available-case adjusted CI upper", available_case_results$CI_high[2L], 31.2181741247709, 1e-8)
add_validation_check("Available-case adjusted p value", available_case_results$p[2L], 0.00307343708644493, 1e-10)

# ==============================================================================
# Separate TUG-ST and TUG-DT mixed-effects models
# The manuscript values were obtained with ML and Satterthwaite inference.
# ==============================================================================

fit_tug_models <- function(pre_variable, post_variable, outcome_label) {
  long_data <- build_long(
    complete_case,
    pre_variable,
    post_variable,
    "TUG"
  )
  long_data <- long_data[
    complete.cases(long_data[, c("TUG", "Age", "Sex", "BMI")]),
    ,
    drop = FALSE
  ]

  unadjusted_model <- lmerTest::lmer(
    TUG ~ Time * Group + (1 | ID),
    data = long_data,
    REML = FALSE
  )

  adjusted_model <- lmerTest::lmer(
    TUG ~ Time * Group + Age + Sex + BMI + (1 | ID),
    data = long_data,
    REML = FALSE
  )

  rbind(
    extract_lmm_interaction(
      unadjusted_model,
      paste(outcome_label, "unadjusted LMM"),
      "Satterthwaite",
      nrow(long_data),
      length(unique(long_data$ID))
    ),
    extract_lmm_interaction(
      adjusted_model,
      paste(outcome_label, "adjusted LMM"),
      "Satterthwaite",
      nrow(long_data),
      length(unique(long_data$ID))
    )
  )
}

tug_interaction_results <- rbind(
  fit_tug_models("TUG_ST_PRE", "TUG_ST_POST", "TUG-ST"),
  fit_tug_models("TUG_DT_PRE", "TUG_DT_POST", "TUG-DT")
)

write_result(tug_interaction_results, "17_TUG_interactions.csv")

add_validation_check("Adjusted TUG-ST interaction estimate", tug_interaction_results$Estimate[2L], 6.015, 1e-8)
add_validation_check("Adjusted TUG-ST interaction CI lower", tug_interaction_results$CI_low[2L], -10.3261810867258, 1e-7)
add_validation_check("Adjusted TUG-ST interaction CI upper", tug_interaction_results$CI_high[2L], 22.3561810867257, 1e-7)
add_validation_check("Adjusted TUG-ST interaction p value", tug_interaction_results$p[2L], 0.450526102888435, 1e-9)
add_validation_check("Adjusted TUG-DT interaction estimate", tug_interaction_results$Estimate[4L], 13.2806666666667, 1e-8)
add_validation_check("Adjusted TUG-DT interaction CI lower", tug_interaction_results$CI_low[4L], -7.65945088245316, 1e-7)
add_validation_check("Adjusted TUG-DT interaction CI upper", tug_interaction_results$CI_high[4L], 34.2207842157865, 1e-7)
add_validation_check("Adjusted TUG-DT interaction p value", tug_interaction_results$p[4L], 0.200093391804981, 1e-9)

# ==============================================================================
# Supplementary Table S1
# ==============================================================================

supplementary_table_s1 <- data.frame(
  Analysis = c(
    "Unadjusted LMM Time by Group (complete case, n = 19)",
    "Adjusted LMM Time by Group (complete case, n = 19)",
    "Unadjusted post-intervention difference (NMES minus usual care)",
    "Baseline-adjusted ANCOVA (NMES minus usual care)",
    "Available-case LMM Time by Group (n = 24; 43 observations)"
  ),
  Estimate = c(
    primary_unadjusted_result$Estimate,
    primary_adjusted_result$Estimate,
    post_intervention_result$Estimate,
    ancova_results$Estimate[1L],
    available_case_results$Estimate[2L]
  ),
  CI_low = c(
    primary_unadjusted_result$CI_low,
    primary_adjusted_result$CI_low,
    post_intervention_result$CI_low,
    ancova_results$CI_low[1L],
    available_case_results$CI_low[2L]
  ),
  CI_high = c(
    primary_unadjusted_result$CI_high,
    primary_adjusted_result$CI_high,
    post_intervention_result$CI_high,
    ancova_results$CI_high[1L],
    available_case_results$CI_high[2L]
  ),
  p = c(
    primary_unadjusted_result$p,
    primary_adjusted_result$p,
    post_intervention_result$p,
    ancova_results$p[1L],
    available_case_results$p[2L]
  ),
  stringsAsFactors = FALSE
)

write_result(supplementary_table_s1, "18_Supplementary_Table_S1.csv")

# ==============================================================================
# Figure 1: individual DTC trajectories and group means with 95% confidence intervals
# ==============================================================================

figure_data <- complete_dtc_long[, c("ID", "Group", "Time", "DTC")]
figure_data$Assessment <- factor(
  figure_data$Time,
  levels = c(0, 1),
  labels = c("Pre", "Post")
)
figure_data$Group_panel <- factor(
  figure_data$Group,
  levels = c("NMES", "Usual care"),
  labels = c("NMES\n(n = 10)", "Usual care\n(n = 9)")
)

figure_summary <- do.call(
  rbind,
  lapply(split(figure_data, list(figure_data$Group, figure_data$Time)), function(group_time_data) {
    result <- mean_sd_ci(group_time_data$DTC)
    data.frame(
      Group = group_time_data$Group[1L],
      Group_panel = group_time_data$Group_panel[1L],
      Time = group_time_data$Time[1L],
      Assessment = group_time_data$Assessment[1L],
      Mean = result["mean"],
      CI_low = result["CI_low"],
      CI_high = result["CI_high"],
      row.names = NULL
    )
  })
)

figure_summary$Group <- factor(
  figure_summary$Group,
  levels = c("NMES", "Usual care")
)
figure_summary$Assessment <- factor(
  figure_summary$Assessment,
  levels = c("Pre", "Post")
)

figure_annotations <- data.frame(
  Group_panel = factor(
    c("NMES\n(n = 10)", "Usual care\n(n = 9)"),
    levels = c("NMES\n(n = 10)", "Usual care\n(n = 9)")
  ),
  x = 1.5,
  y = 76,
  Label = c(
    "Mean change: -20.24 percentage points\n95% CI [-30.99, -9.49]",
    "Mean change: +0.44 percentage points\n95% CI [-7.76, 8.64]"
  ),
  Group = factor(
    c("NMES", "Usual care"),
    levels = c("NMES", "Usual care")
  )
)

group_colors <- c("NMES" = "#2B6CB0", "Usual care" = "#C44536")

figure_1 <- ggplot(
  figure_data,
  aes(x = Assessment, y = DTC, group = ID, color = Group)
) +
  geom_hline(yintercept = 0, color = "grey55", linetype = "dashed", linewidth = 0.45) +
  geom_line(alpha = 0.42, linewidth = 0.55) +
  geom_point(alpha = 0.55, size = 1.9) +
  geom_line(
    data = figure_summary,
    aes(x = Assessment, y = Mean, group = Group, color = Group),
    inherit.aes = FALSE,
    linewidth = 1.45
  ) +
  geom_errorbar(
    data = figure_summary,
    aes(x = Assessment, ymin = CI_low, ymax = CI_high, color = Group),
    inherit.aes = FALSE,
    width = 0.10,
    linewidth = 0.85
  ) +
  geom_point(
    data = figure_summary,
    aes(x = Assessment, y = Mean, color = Group, fill = Group),
    inherit.aes = FALSE,
    shape = 21,
    size = 4.2,
    stroke = 0.8
  ) +
  geom_text(
    data = figure_annotations,
    aes(x = x, y = y, label = Label, color = Group),
    inherit.aes = FALSE,
    fontface = "bold",
    lineheight = 0.95,
    size = 3.2
  ) +
  facet_wrap(~Group_panel, nrow = 1, strip.position = "bottom") +
  scale_color_manual(values = group_colors) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(
    breaks = seq(-20, 70, by = 10),
    limits = c(-30, 80)
  ) +
  labs(
    title = expression(
      bold("Adjusted Time" ~ "" %*% "" ~ "Group:" ~ beta == "20.68 percentage points")
    ),
    subtitle = "95% CI [7.92, 33.44], p = 0.003",
    x = NULL,
    y = "Dual-task gait cost (%)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.margin = margin(8, 12, 8, 8),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35),
    panel.border = element_rect(color = "grey25", linewidth = 0.65),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(size = 9),
    panel.spacing = grid::unit(1.5, "lines")
  )

ggsave(
  filename = file.path(output_directory, "19_Figure_1_DTC_trajectories.png"),
  plot = figure_1,
  width = 180,
  height = 90,
  units = "mm",
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = file.path(output_directory, "19_Figure_1_DTC_trajectories.pdf"),
  plot = figure_1,
  width = 180,
  height = 90,
  units = "mm",
  device = grDevices::pdf
)

# ==============================================================================
# Validation against the values reported in the revised manuscript
# ==============================================================================

write_result(validation_checks, "20_manuscript_result_validation.csv")

capture.output(
  sessionInfo(),
  file = file.path(output_directory, "21_sessionInfo.txt")
)

if (!all(validation_checks$Passed)) {
  failed_checks <- validation_checks$Check[!validation_checks$Passed]
  stop(
    "At least one result differs from the revised manuscript: ",
    paste(failed_checks, collapse = "; "),
    ". See 20_manuscript_result_validation.csv."
  )
}

cat("\nAnalysis completed successfully.\n")
cat("Dataset:", data_path, "\n")
cat("Output directory:", output_directory, "\n")
cat("All manuscript validation checks passed.\n")
