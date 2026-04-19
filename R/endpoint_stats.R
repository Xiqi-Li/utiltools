# Generic correlative endpoint statistics
# Applicable to any feature matrix (samples × features) × clinical endpoint

# ── Internal single-feature helpers ───────────────────────────────────────────

.ep_one_wilcox <- function(feature, dat, response_col, group_levels) {
  d <- dat[!is.na(dat[[feature]]) & dat[[response_col]] %in% group_levels, ]
  if (nrow(d) < 4) return(NULL)
  d$Group <- factor(d[[response_col]], levels = group_levels)
  res <- tryCatch(wilcox.test(d[[feature]] ~ d$Group, exact = FALSE), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  grp <- split(d[[feature]], d$Group)
  g1 <- grp[[group_levels[1]]]; g2 <- grp[[group_levels[2]]]
  tibble::tibble(
    Feature     = feature,
    N           = nrow(d),
    N_g1        = length(g1), N_g2 = length(g2),
    Mean_g1     = mean(g1, na.rm = TRUE), Mean_g2 = mean(g2, na.rm = TRUE),
    Median_g1   = median(g1, na.rm = TRUE), Median_g2 = median(g2, na.rm = TRUE),
    Delta_Mean  = mean(g2, na.rm = TRUE) - mean(g1, na.rm = TRUE),
    P_value     = res$p.value
  )
}

.ep_one_logit <- function(feature, dat, response_col, group_levels, covariates = NULL) {
  d <- dat[!is.na(dat[[feature]]) & dat[[response_col]] %in% group_levels, ]
  if (!is.null(covariates)) d <- d[stats::complete.cases(d[, covariates, drop = FALSE]), ]
  if (nrow(d) < 5) return(NULL)
  d$resp_bin <- as.integer(d[[response_col]] == group_levels[2])
  fml <- if (is.null(covariates)) {
    stats::as.formula(paste("resp_bin ~", paste0("`", feature, "`")))
  } else {
    stats::as.formula(paste("resp_bin ~", paste0("`", feature, "`"), "+",
                            paste(covariates, collapse = "+")))
  }
  fit <- tryCatch(stats::glm(fml, data = d, family = stats::binomial()), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  tdy <- tryCatch(broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE), error = function(e) NULL)
  if (is.null(tdy)) return(NULL)
  row <- tdy[tdy$term == feature | tdy$term == paste0("`", feature, "`"), ]
  if (nrow(row) == 0) return(NULL)
  tibble::tibble(
    Feature  = feature,
    N        = nrow(d),
    N_g1     = sum(d[[response_col]] == group_levels[1]),
    N_g2     = sum(d[[response_col]] == group_levels[2]),
    OR       = row$estimate[1], CI_low = row$conf.low[1], CI_high = row$conf.high[1],
    P_value  = row$p.value[1],
    Adjusted = !is.null(covariates)
  )
}

.ep_one_cor <- function(feature, dat, outcome_col, method = "spearman") {
  d <- dat[!is.na(dat[[feature]]) & !is.na(dat[[outcome_col]]), ]
  if (nrow(d) < 5) return(NULL)
  res <- tryCatch(
    rstatix::cor_test(d, vars = feature, vars2 = outcome_col, method = method),
    error = function(e) NULL)
  if (is.null(res)) return(NULL)
  tibble::tibble(
    Feature = feature, N = nrow(d),
    r = res$cor[1], CI_low = res$conf.low[1], CI_high = res$conf.high[1],
    P_value = res$p[1], Method = method
  )
}

.ep_one_cox <- function(feature, dat, time_col, status_col, covariates = NULL) {
  d <- dat[!is.na(dat[[feature]]) & !is.na(dat[[time_col]]) & !is.na(dat[[status_col]]), ]
  if (!is.null(covariates)) d <- d[stats::complete.cases(d[, covariates, drop = FALSE]), ]
  if (nrow(d) < 5) return(NULL)
  fml <- if (is.null(covariates)) {
    stats::as.formula(paste("survival::Surv(", time_col, ",", status_col, ") ~",
                            paste0("`", feature, "`")))
  } else {
    stats::as.formula(paste("survival::Surv(", time_col, ",", status_col, ") ~",
                            paste0("`", feature, "`"), "+", paste(covariates, collapse = "+")))
  }
  fit <- tryCatch(survival::coxph(fml, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  tdy <- tryCatch(broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE), error = function(e) NULL)
  if (is.null(tdy)) return(NULL)
  row <- tdy[grepl(feature, tdy$term, fixed = TRUE), ]
  if (nrow(row) == 0) return(NULL)
  tibble::tibble(
    Feature  = feature, N = nrow(d),
    HR       = row$estimate[1], CI_low = row$conf.low[1], CI_high = row$conf.high[1],
    P_value  = row$p.value[1], Adjusted = !is.null(covariates)
  )
}

# ── Public functions ───────────────────────────────────────────────────────────

#' Wilcoxon test across all features for a binary endpoint
#'
#' @param feature_matrix data.frame; rows=samples, columns=features (numeric) + sample_id_col
#' @param meta_df data.frame; rows=samples, must contain sample_id_col and response_col
#' @param sample_id_col character; column name linking feature_matrix to meta_df
#' @param response_col character; binary response column in meta_df
#' @param group_levels character(2); reference group first (e.g., c("NCB","CB"))
#' @param exclude_features character; feature names to skip
#' @return tibble with Feature, N, N_g1, N_g2, Mean_g1, Mean_g2, Delta_Mean, P_value, FDR
endpoint_wilcox_test <- function(feature_matrix, meta_df,
                                  sample_id_col = "Sample_ID",
                                  response_col,
                                  group_levels = NULL,
                                  exclude_features = NULL) {
  dat <- merge(feature_matrix, meta_df[, c(sample_id_col, response_col)], by = sample_id_col)
  numeric_cols <- names(feature_matrix)[sapply(feature_matrix, is.numeric)]
  if (!is.null(exclude_features)) numeric_cols <- setdiff(numeric_cols, exclude_features)
  if (is.null(group_levels)) {
    group_levels <- sort(unique(dat[[response_col]][!is.na(dat[[response_col]])]))
    if (length(group_levels) != 2) stop("response_col must have exactly 2 levels; set group_levels explicitly")
  }
  res <- dplyr::bind_rows(lapply(numeric_cols, .ep_one_wilcox,
                                  dat = dat, response_col = response_col,
                                  group_levels = group_levels))
  if (!is.null(res) && nrow(res) > 0)
    res$FDR <- stats::p.adjust(res$P_value, method = "BH")
  res
}

#' Logistic regression across all features for a binary endpoint
#'
#' @param feature_matrix data.frame; rows=samples, numeric feature columns + sample_id_col
#' @param meta_df data.frame; rows=samples with response_col (and optional covariates)
#' @param sample_id_col character
#' @param response_col character; binary response column
#' @param covariates character vector of covariate column names in meta_df (NULL for unadjusted)
#' @param group_levels character(2); reference group first
#' @param exclude_features character; feature names to skip
#' @return tibble with Feature, N, N_g1, N_g2, OR, CI_low, CI_high, P_value, FDR, Adjusted
endpoint_logit_test <- function(feature_matrix, meta_df,
                                 sample_id_col = "Sample_ID",
                                 response_col,
                                 covariates = NULL,
                                 group_levels = NULL,
                                 exclude_features = NULL) {
  all_cols <- c(sample_id_col, response_col, if (!is.null(covariates)) covariates)
  dat <- merge(feature_matrix, meta_df[, all_cols, drop = FALSE], by = sample_id_col)
  numeric_cols <- names(feature_matrix)[sapply(feature_matrix, is.numeric)]
  if (!is.null(exclude_features)) numeric_cols <- setdiff(numeric_cols, exclude_features)
  if (is.null(group_levels)) {
    group_levels <- sort(unique(dat[[response_col]][!is.na(dat[[response_col]])]))
    if (length(group_levels) != 2) stop("response_col must have exactly 2 levels")
  }
  res <- dplyr::bind_rows(lapply(numeric_cols, .ep_one_logit,
                                  dat = dat, response_col = response_col,
                                  group_levels = group_levels, covariates = covariates))
  if (!is.null(res) && nrow(res) > 0)
    res$FDR <- stats::p.adjust(res$P_value, method = "BH")
  res
}

#' Predicted logistic probability curves for selected features
#'
#' @param feature_matrix data.frame; rows=samples, numeric feature columns + sample_id_col
#' @param meta_df data.frame; rows=samples with response_col (and optional covariates)
#' @param features character vector of feature names to compute curves for
#' @param sample_id_col character
#' @param response_col character; binary response column
#' @param covariates character vector of covariate columns (NULL for unadjusted)
#' @param group_levels character(2)
#' @return named list: feature → list(points=df, pred=df) ready for ggplot ribbon plots
endpoint_prob_curves <- function(feature_matrix, meta_df, features,
                                  sample_id_col = "Sample_ID",
                                  response_col,
                                  covariates = NULL,
                                  group_levels = NULL) {
  all_cols <- c(sample_id_col, response_col, if (!is.null(covariates)) covariates)
  dat <- merge(feature_matrix, meta_df[, all_cols, drop = FALSE], by = sample_id_col)
  if (is.null(group_levels))
    group_levels <- sort(unique(dat[[response_col]][!is.na(dat[[response_col]])]))
  lapply(setNames(features, features), function(feat) {
    d <- dat[!is.na(dat[[feat]]) & dat[[response_col]] %in% group_levels, ]
    if (!is.null(covariates)) d <- d[stats::complete.cases(d[, covariates, drop = FALSE]), ]
    if (nrow(d) < 5) return(NULL)
    d$resp_bin <- as.integer(d[[response_col]] == group_levels[2])
    fml <- if (is.null(covariates)) {
      stats::as.formula(paste("resp_bin ~", paste0("`", feat, "`")))
    } else {
      stats::as.formula(paste("resp_bin ~", paste0("`", feat, "`"), "+",
                              paste(covariates, collapse = "+")))
    }
    fit <- tryCatch(stats::glm(fml, data = d, family = stats::binomial()), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    grid <- data.frame(x = seq(min(d[[feat]]), max(d[[feat]]), length.out = 100))
    names(grid) <- feat
    if (!is.null(covariates))
      for (cv in covariates)
        grid[[cv]] <- if (is.numeric(d[[cv]])) stats::median(d[[cv]], na.rm = TRUE) else d[[cv]][1]
    pr <- stats::predict(fit, newdata = grid, se.fit = TRUE)
    grid$fit <- stats::plogis(pr$fit)
    grid$lwr <- stats::plogis(pr$fit - 1.96 * pr$se.fit)
    grid$upr <- stats::plogis(pr$fit + 1.96 * pr$se.fit)
    d[[response_col]] <- factor(d[[response_col]], levels = group_levels)
    list(points = d, pred = grid)
  })
}

#' Spearman/Pearson correlation across all features for a continuous endpoint
#'
#' @param feature_matrix data.frame; rows=samples, numeric feature columns + sample_id_col
#' @param meta_df data.frame with sample_id_col and outcome_col
#' @param sample_id_col character
#' @param outcome_col character; continuous outcome column in meta_df
#' @param method "spearman" (default) or "pearson"
#' @param exclude_features character; feature names to skip
#' @return tibble with Feature, N, r, CI_low, CI_high, P_value, FDR, Method
endpoint_cor_test <- function(feature_matrix, meta_df,
                               sample_id_col = "Sample_ID",
                               outcome_col,
                               method = "spearman",
                               exclude_features = NULL) {
  dat <- merge(feature_matrix, meta_df[, c(sample_id_col, outcome_col)], by = sample_id_col)
  numeric_cols <- names(feature_matrix)[sapply(feature_matrix, is.numeric)]
  if (!is.null(exclude_features)) numeric_cols <- setdiff(numeric_cols, exclude_features)
  res <- dplyr::bind_rows(lapply(numeric_cols, .ep_one_cor,
                                  dat = dat, outcome_col = outcome_col, method = method))
  if (!is.null(res) && nrow(res) > 0)
    res$FDR <- stats::p.adjust(res$P_value, method = "BH")
  res
}

#' Cox proportional hazards across all features for a survival endpoint
#'
#' @param feature_matrix data.frame; rows=samples, numeric feature columns + sample_id_col
#' @param meta_df data.frame with sample_id_col, time_col, status_col (and optional covariates)
#' @param sample_id_col character
#' @param time_col character; follow-up time column
#' @param status_col character; event status column (0/1)
#' @param covariates character vector of covariate columns (NULL for unadjusted)
#' @param exclude_features character; feature names to skip
#' @return tibble with Feature, N, HR, CI_low, CI_high, P_value, FDR, Adjusted
endpoint_cox_test <- function(feature_matrix, meta_df,
                               sample_id_col = "Sample_ID",
                               time_col, status_col,
                               covariates = NULL,
                               exclude_features = NULL) {
  all_cols <- c(sample_id_col, time_col, status_col, if (!is.null(covariates)) covariates)
  dat <- merge(feature_matrix, meta_df[, all_cols, drop = FALSE], by = sample_id_col)
  numeric_cols <- names(feature_matrix)[sapply(feature_matrix, is.numeric)]
  if (!is.null(exclude_features)) numeric_cols <- setdiff(numeric_cols, exclude_features)
  res <- dplyr::bind_rows(lapply(numeric_cols, .ep_one_cox,
                                  dat = dat, time_col = time_col,
                                  status_col = status_col, covariates = covariates))
  if (!is.null(res) && nrow(res) > 0)
    res$FDR <- stats::p.adjust(res$P_value, method = "BH")
  res
}

#' Main dispatcher: run correlative endpoint stats appropriate for endpoint type
#'
#' Runs all relevant statistical tests for the specified endpoint type:
#' - binary: Wilcoxon + logistic (unadjusted) + logistic (adjusted if covariates) + prob curves for top features
#' - continuous: Spearman correlation
#' - survival: Cox PH (unadjusted + adjusted if covariates)
#'
#' @param feature_matrix data.frame; rows=samples, numeric feature columns + sample_id_col
#' @param meta_df data.frame; clinical metadata with sample_id_col and endpoint columns
#' @param sample_id_col character; join key between feature_matrix and meta_df
#' @param endpoint_spec named list: type ("binary"|"continuous"|"survival"),
#'   col (response/outcome column), optionally time_col and status_col for survival,
#'   optionally group_levels character(2) for binary
#' @param covariates character vector of covariate column names in meta_df
#' @param exclude_features character vector of feature names to exclude
#' @param n_min integer; minimum samples per group required (default 5)
#' @param top_n_curves integer; number of top features (by P_value) for prob curves (default 10)
#' @return named list with relevant result tables and prob_curves
run_endpoint_correlative_stats <- function(feature_matrix, meta_df,
                                            sample_id_col = "Sample_ID",
                                            endpoint_spec,
                                            covariates = NULL,
                                            exclude_features = NULL,
                                            n_min = 5,
                                            top_n_curves = 10) {
  type <- endpoint_spec$type
  col  <- endpoint_spec$col
  out  <- list()

  if (type == "binary") {
    gl <- endpoint_spec$group_levels
    out$wilcox   <- endpoint_wilcox_test(feature_matrix, meta_df, sample_id_col,
                                          response_col = col, group_levels = gl,
                                          exclude_features = exclude_features)
    out$logit    <- endpoint_logit_test(feature_matrix, meta_df, sample_id_col,
                                         response_col = col, covariates = NULL,
                                         group_levels = gl, exclude_features = exclude_features)
    if (!is.null(covariates))
      out$logit_adj <- endpoint_logit_test(feature_matrix, meta_df, sample_id_col,
                                            response_col = col, covariates = covariates,
                                            group_levels = gl, exclude_features = exclude_features)
    # Prob curves for top significant features
    top_feats <- if (!is.null(out$wilcox) && nrow(out$wilcox) > 0) {
      head(out$wilcox$Feature[order(out$wilcox$P_value)], top_n_curves)
    } else character(0)
    if (length(top_feats) > 0)
      out$prob_curves <- endpoint_prob_curves(feature_matrix, meta_df, top_feats,
                                               sample_id_col, response_col = col,
                                               covariates = covariates, group_levels = gl)

  } else if (type == "continuous") {
    out$cor <- endpoint_cor_test(feature_matrix, meta_df, sample_id_col,
                                  outcome_col = col,
                                  exclude_features = exclude_features)

  } else if (type == "survival") {
    out$cox      <- endpoint_cox_test(feature_matrix, meta_df, sample_id_col,
                                       time_col = endpoint_spec$time_col,
                                       status_col = endpoint_spec$status_col,
                                       covariates = NULL,
                                       exclude_features = exclude_features)
    if (!is.null(covariates))
      out$cox_adj <- endpoint_cox_test(feature_matrix, meta_df, sample_id_col,
                                        time_col = endpoint_spec$time_col,
                                        status_col = endpoint_spec$status_col,
                                        covariates = covariates,
                                        exclude_features = exclude_features)
  }
  out
}
