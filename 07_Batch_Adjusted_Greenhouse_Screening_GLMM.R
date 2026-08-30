# ==============================================================================
# Script Name: 07_Batch_Adjusted_Greenhouse_Screening_GLMM.R
# Description: Batch-adjusted comparison of screening positivity between
#              framework-prioritized and non-prioritized bacterial isolates.
#
# Model: Positive ~ Prioritized + (1 | Batch), binomial family with logit link.
#
# Required input columns:
#   Batch        screening-batch identifier
#   Prioritized  1/0, yes/no, or prioritized/non-prioritized
#   Positive     1/0, yes/no, or positive/negative
#   StrainID     optional isolate identifier
#
# Usage:
#   Rscript 07_Batch_Adjusted_Greenhouse_Screening_GLMM.R batch_analysis.xlsx
# If no argument is supplied, the script looks for batch_analysis.xlsx and then
# batch_analysis.csv in the current working directory.
# ==============================================================================

options(stringsAsFactors = FALSE)

required_packages <- c("lme4", "dplyr", "readr", "readxl")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(lme4)
  library(dplyr)
  library(readr)
  library(readxl)
})

args <- commandArgs(trailingOnly = TRUE)
candidate_inputs <- c("batch_analysis.xlsx", "batch_analysis.csv")
input_path <- if (length(args) >= 1) args[[1]] else {
  hits <- candidate_inputs[file.exists(candidate_inputs)]
  if (length(hits) == 0) {
    stop(
      "Input file not found. Supply its path as the first command-line argument ",
      "or place batch_analysis.xlsx/batch_analysis.csv in the working directory."
    )
  }
  hits[[1]]
}

output_dir <- "Batch_adjusted_GLMM"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_screening_table <- function(path) {
  extension <- tolower(tools::file_ext(path))
  if (extension %in% c("xlsx", "xls")) {
    return(as.data.frame(readxl::read_excel(path), check.names = FALSE))
  }
  if (extension == "csv") {
    return(as.data.frame(
      readr::read_csv(path, show_col_types = FALSE, progress = FALSE),
      check.names = FALSE
    ))
  }
  stop("Unsupported input type: ", extension, ". Use .xlsx, .xls, or .csv.")
}

find_column <- function(data, aliases, label) {
  normalized <- tolower(gsub("[^a-z0-9]+", "", names(data)))
  alias_norm <- tolower(gsub("[^a-z0-9]+", "", aliases))
  hit <- which(normalized %in% alias_norm)
  if (length(hit) == 0) {
    stop(
      "Could not identify the ", label, " column. Accepted names include: ",
      paste(aliases, collapse = ", "), "."
    )
  }
  names(data)[hit[[1]]]
}

normalize_binary <- function(x, positive_terms, negative_terms, label) {
  if (is.logical(x)) return(as.integer(x))
  if (is.numeric(x)) {
    if (anyNA(x) || !all(x %in% c(0, 1))) {
      stop(label, " must contain only 0 and 1 when stored as numeric values.")
    }
    return(as.integer(x))
  }

  value <- tolower(trimws(as.character(x)))
  value <- gsub("[ _-]+", "", value)
  pos <- gsub("[ _-]+", "", tolower(positive_terms))
  neg <- gsub("[ _-]+", "", tolower(negative_terms))

  out <- rep(NA_integer_, length(value))
  out[value %in% pos] <- 1L
  out[value %in% neg] <- 0L

  if (anyNA(out)) {
    bad <- unique(as.character(x)[is.na(out)])
    stop(
      "Unrecognized values in ", label, ": ",
      paste(utils::head(bad, 10), collapse = ", ")
    )
  }
  out
}

raw_data <- read_screening_table(input_path)

batch_col <- find_column(
  raw_data,
  c("Batch", "ScreeningBatch", "Screening_Batch", "BatchID", "Batch_ID"),
  "batch"
)
prioritized_col <- find_column(
  raw_data,
  c("Prioritized", "Prioritised", "Priority", "FrameworkPrioritized",
    "Framework_Prioritized", "Group"),
  "prioritization"
)
positive_col <- find_column(
  raw_data,
  c("Positive", "Positivity", "Outcome", "ScreeningOutcome",
    "Screening_Outcome", "Hit"),
  "screening outcome"
)

dat <- data.frame(
  Batch = trimws(as.character(raw_data[[batch_col]])),
  Prioritized = normalize_binary(
    raw_data[[prioritized_col]],
    c("1", "yes", "true", "prioritized", "prioritised", "priority"),
    c("0", "no", "false", "nonprioritized", "nonprioritised",
      "notprioritized", "notprioritised"),
    "Prioritized"
  ),
  Positive = normalize_binary(
    raw_data[[positive_col]],
    c("1", "yes", "true", "positive", "hit"),
    c("0", "no", "false", "negative", "nonpositive", "nohit"),
    "Positive"
  ),
  stringsAsFactors = FALSE
)

if (any(dat$Batch == "" | is.na(dat$Batch))) {
  stop("Batch contains missing or empty identifiers.")
}
if (nlevels(factor(dat$Batch)) < 2) {
  stop("At least two screening batches are required for a random-intercept model.")
}
if (length(unique(dat$Prioritized)) < 2 ||
    length(unique(dat$Positive)) < 2) {
  stop("Both Prioritized and Positive must contain 0 and 1.")
}

dat$Batch <- factor(dat$Batch)
dat$Prioritized <- factor(dat$Prioritized, levels = c(0, 1))

fit <- glmer(
  Positive ~ Prioritized + (1 | Batch),
  data = dat,
  family = binomial(link = "logit"),
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000)
  )
)

coefficient_name <- "Prioritized1"
coefficient_table <- summary(fit)$coefficients
if (!coefficient_name %in% rownames(coefficient_table)) {
  stop("The expected Prioritized1 model coefficient was not generated.")
}

beta <- unname(coefficient_table[coefficient_name, "Estimate"])
standard_error <- unname(coefficient_table[coefficient_name, "Std. Error"])
z_value <- unname(coefficient_table[coefficient_name, "z value"])
p_value <- unname(coefficient_table[coefficient_name, "Pr(>|z|)"])

adjusted_or <- exp(beta)
ci_lower <- exp(beta - stats::qnorm(0.975) * standard_error)
ci_upper <- exp(beta + stats::qnorm(0.975) * standard_error)

variance_table <- as.data.frame(VarCorr(fit))
batch_sd <- variance_table$sdcor[
  variance_table$grp == "Batch" & variance_table$var1 == "(Intercept)"
][[1]]

convergence_messages <- fit@optinfo$conv$lme4$messages
converged_without_warning <- is.null(convergence_messages)
singular_fit <- isSingular(fit, tol = 1e-4)

group_summary <- dat %>%
  mutate(Prioritization = ifelse(Prioritized == "1",
                                 "Prioritized", "Non-prioritized")) %>%
  group_by(Prioritization) %>%
  summarise(
    Total_isolates = n(),
    Positive_isolates = sum(Positive),
    Negative_isolates = n() - sum(Positive),
    Positive_rate = mean(Positive),
    .groups = "drop"
  )

batch_summary <- dat %>%
  group_by(Batch) %>%
  summarise(
    Total_isolates = n(),
    Prioritized_isolates = sum(Prioritized == "1"),
    Total_positive = sum(Positive),
    Prioritized_positive = sum(Positive[Prioritized == "1"]),
    Batch_positive_rate = mean(Positive),
    .groups = "drop"
  )

prioritized_counts <- group_summary[group_summary$Prioritization == "Prioritized", ]
nonprioritized_counts <- group_summary[group_summary$Prioritization == "Non-prioritized", ]

crude_or <- (
  prioritized_counts$Positive_isolates / prioritized_counts$Negative_isolates
) / (
  nonprioritized_counts$Positive_isolates /
    nonprioritized_counts$Negative_isolates
)

fisher_matrix <- matrix(
  c(
    prioritized_counts$Positive_isolates,
    prioritized_counts$Negative_isolates,
    nonprioritized_counts$Positive_isolates,
    nonprioritized_counts$Negative_isolates
  ),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(
    Prioritization = c("Prioritized", "Non-prioritized"),
    Outcome = c("Positive", "Negative")
  )
)
fisher_result <- fisher.test(fisher_matrix)

result <- data.frame(
  Model = "Binomial GLMM",
  Formula = "Positive ~ Prioritized + (1 | Batch)",
  Log_odds_coefficient = beta,
  Standard_error = standard_error,
  Z_value = z_value,
  Adjusted_OR = adjusted_or,
  CI_lower_95 = ci_lower,
  CI_upper_95 = ci_upper,
  P_value = p_value,
  Number_of_isolates = nrow(dat),
  Number_of_batches = nlevels(dat$Batch),
  Batch_random_intercept_SD = batch_sd,
  Singular_fit = singular_fit,
  Converged_without_warning = converged_without_warning,
  stringsAsFactors = FALSE
)

readr::write_csv(
  result,
  file.path(output_dir, "batch_adjusted_GLMM_result.csv")
)
readr::write_csv(
  group_summary,
  file.path(output_dir, "screening_group_summary.csv")
)
readr::write_csv(
  batch_summary,
  file.path(output_dir, "batch_summary.csv")
)

diagnostic_lines <- c(
  "BATCH-ADJUSTED GREENHOUSE SCREENING GLMM",
  "========================================",
  paste("Input:", normalizePath(input_path, winslash = "/", mustWork = TRUE)),
  paste("Model:", "Positive ~ Prioritized + (1 | Batch)"),
  paste("Isolates:", nrow(dat)),
  paste("Screening batches:", nlevels(dat$Batch)),
  "",
  paste0("Adjusted OR: ", format(adjusted_or, digits = 6)),
  paste0(
    "95% Wald CI: ",
    format(ci_lower, digits = 6), " to ", format(ci_upper, digits = 6)
  ),
  paste0("Wald P value: ", format.pval(p_value, digits = 4)),
  paste0("Crude OR: ", format(crude_or, digits = 6)),
  paste0("Fisher exact P value: ", format.pval(fisher_result$p.value, digits = 4)),
  "",
  paste0("Singular fit: ", singular_fit),
  paste0("Batch random-intercept SD: ", format(batch_sd, digits = 6)),
  paste0("Converged without warnings: ", converged_without_warning),
  if (converged_without_warning) {
    "Convergence messages: none"
  } else {
    paste("Convergence messages:", paste(convergence_messages, collapse = " | "))
  }
)

writeLines(
  diagnostic_lines,
  file.path(output_dir, "batch_adjusted_GLMM_diagnostics.txt"),
  useBytes = TRUE
)
saveRDS(fit, file.path(output_dir, "batch_adjusted_GLMM_model.rds"))
capture.output(
  sessionInfo(),
  file = file.path(output_dir, "R_sessionInfo.txt")
)

cat(paste(diagnostic_lines, collapse = "\n"), "\n")
cat("\nAll outputs were written to: ",
    normalizePath(output_dir, winslash = "/", mustWork = TRUE), "\n", sep = "")
