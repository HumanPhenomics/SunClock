# Predict DNA methylation age from a sample-by-CpG matrix or data frame.
# See README.md for the model identifiers, imputation modes, and examples.
predict_epigenetic_age <- function(beta_matrix, model_type = c("array", "WGBS"),
                                   genome_version = c("hg38", "hg19"), coef_dir = ".",
                                   compute_accel = FALSE, pheno_df = NULL,
                                   impute = c("reference", "cohort", "zero")) {
  model_type <- match.arg(model_type)
  genome_version <- match.arg(genome_version)
  default_imputation <- missing(impute)
  impute <- match.arg(impute)

  valid_ids <- function(ids) {
    !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids)
  }
  if (!(is.matrix(beta_matrix) || is.data.frame(beta_matrix)) || !nrow(beta_matrix)) {
    stop("'beta_matrix' must be a matrix or data frame with at least one sample.")
  }
  sample_ids <- rownames(beta_matrix)
  if (is.null(sample_ids) || !valid_ids(sample_ids)) {
    stop("'beta_matrix' must have unique, nonempty sample IDs as row names.")
  }
  input_ids <- colnames(beta_matrix)
  if (length(input_ids) != ncol(beta_matrix) || !valid_ids(input_ids)) {
    stop("'beta_matrix' must have unique, nonempty CpG column names.")
  }

  is_array <- model_type == "array"
  coef_file <- if (is_array) "SunClock-CP_coef.csv" else "SunClock_coef.csv"
  id_column <- if (is_array) "CpG_name" else if (genome_version == "hg19") "CpG_pos_hg19" else "CpG_pos"
  coef_path <- file.path(coef_dir, coef_file)
  if (!file.exists(coef_path)) stop("Coefficient file not found: ", coef_path)
  coefs <- read.csv(coef_path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!all(c("CpG_pos", id_column, "Coefficient") %in% names(coefs))) {
    stop("Required columns are missing from ", coef_file, ".")
  }
  intercept_row <- which(coefs$CpG_pos == "(Intercept)")
  if (length(intercept_row) != 1L || !is.numeric(coefs$Coefficient) ||
      any(!is.finite(coefs$Coefficient))) {
    stop("Expected one intercept and finite numeric coefficients in ", coef_file, ".")
  }
  intercept <- coefs$Coefficient[intercept_row]
  model <- coefs[-intercept_row, , drop = FALSE]
  model_ids <- model[[id_column]]
  if (!valid_ids(model_ids[!is.na(model_ids)])) {
    stop("Model CpG identifiers must be unique and nonempty.")
  }

  # Missing hg19 mappings stay in the model and count as missing CpGs.
  input_columns <- match(model_ids, input_ids)
  present <- !is.na(input_columns)
  betas <- as.matrix(beta_matrix[, input_columns[present], drop = FALSE])
  observed <- !is.na(betas)
  if (any(observed) && (!is.numeric(betas) ||
      any(!is.finite(betas[observed]) | betas[observed] < 0 | betas[observed] > 1))) {
    stop("Observed model CpG beta values must be numeric, finite, and within [0, 1].")
  }
  storage.mode(betas) <- "double"
  observed_count <- rowSums(observed)

  fill <- numeric(nrow(model))
  has_reference <- FALSE
  if (is_array && impute != "zero") {
    ref_path <- file.path(coef_dir, "reference", "THPA_reference_beta_SunClock-CP.tsv")
    if (file.exists(ref_path)) {
      ref <- read.delim(ref_path, stringsAsFactors = FALSE)
      if (!all(c("cpg", "cpg_name", "reference_beta") %in% names(ref)) ||
          !valid_ids(ref$cpg_name) || !is.numeric(ref$reference_beta)) {
        stop("Invalid THPA reference beta table: ", ref_path)
      }
      ref_rows <- match(model_ids, ref$cpg_name)
      fill <- ref$reference_beta[ref_rows]
      if (anyNA(ref_rows) || !identical(ref$cpg[ref_rows], model$CpG_pos) ||
          any(!is.finite(fill) | fill < 0 | fill > 1)) {
        stop("THPA reference coordinates and beta values must cover the coefficient table.")
      }
      has_reference <- TRUE
    } else {
      warning("THPA reference beta table not found. Using zero as the fallback for missing CpGs.",
              call. = FALSE)
    }
  } else if (!is_array && impute == "reference" && !default_imputation) {
    warning("THPA reference beta imputation is available for SunClock-CP. Using zero for WGBS.",
            call. = FALSE)
  }
  if (impute == "cohort") {
    cohort_means <- colMeans(betas, na.rm = TRUE)
    modeled_columns <- which(present)[is.finite(cohort_means)]
    fill[modeled_columns] <- cohort_means[is.finite(cohort_means)]
  }

  fill_present <- fill[present]
  for (column in which(colSums(!observed) > 0L)) {
    betas[!observed[, column], column] <- fill_present[column]
  }
  ages <- drop(betas %*% model$Coefficient[present]) + intercept +
    sum(fill[!present] * model$Coefficient[!present])
  if (has_reference) ages[observed_count == 0L] <- NA_real_
  if (!any(observed_count > 0L)) {
    warning("No model CpG beta values were observed. Check the input IDs and genome build.",
            call. = FALSE)
  }

  results <- data.frame(Sample_ID = sample_ids, DNAmAge = ages, stringsAsFactors = FALSE)
  if (compute_accel && is.null(pheno_df)) {
    stop("'pheno_df' is required when 'compute_accel = TRUE'.")
  }
  if (!is.null(pheno_df)) {
    if (!is.data.frame(pheno_df) || !valid_ids(names(pheno_df)) ||
        !"Sample_ID" %in% names(pheno_df) || !valid_ids(pheno_df$Sample_ID)) {
      stop("'pheno_df' must be a data frame with unique, nonempty Sample_ID values and column names.")
    }
    rows <- match(sample_ids, pheno_df$Sample_ID)
    if (anyNA(rows)) stop("Some beta matrix sample IDs are missing from 'pheno_df'.")
    metadata <- pheno_df[rows, setdiff(names(pheno_df), "Sample_ID"), drop = FALSE]
    rownames(metadata) <- NULL
    reserved <- c("DNAmAge", "DNAm_age_accel", "Observed_CpG_Count", "Missing_CpG_Count")
    if (any(names(metadata) %in% reserved)) {
      stop("'pheno_df' contains names reserved for prediction results.")
    }
  }
  if (compute_accel) {
    if (!"Age" %in% names(metadata)) stop("'pheno_df' must contain an 'Age' column.")
    age <- metadata$Age
    if (is.factor(age)) age <- as.character(age)
    age <- suppressWarnings(as.numeric(age))
    if (any(!is.finite(age) | age <= 0)) stop("Chronological ages must be finite and positive.")
    scored <- is.finite(ages)
    results$DNAm_age_accel <- NA_real_
    if (sum(scored) >= 3L && length(unique(age[scored])) >= 2L) {
      results$DNAm_age_accel[scored] <- residuals(lm(ages[scored] ~ age[scored]))
    } else {
      warning("Age acceleration requires at least three scored samples and varying chronological ages.",
              call. = FALSE)
    }
  }
  results$Observed_CpG_Count <- observed_count
  results$Missing_CpG_Count <- nrow(model) - observed_count
  if (!is.null(pheno_df)) results <- cbind(results, metadata)
  results
}
