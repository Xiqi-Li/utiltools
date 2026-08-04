# EcoTyper recovery mode — bulk RNA carcinoma ecotype analysis
# EcoTyper is called as an external Rscript (not an R package import).
# Reference: https://github.com/digitalcytometry/ecotyper

#' Prepare mRNA assay expression matrix for EcoTyper input
#'
#' Writes a tab-delimited genes×samples matrix (HUGO gene symbols as row names)
#' suitable for EcoTyper_recovery_bulk.R.
#'
#' @param mRNA_assay DerivedAssay; processed mRNA assay (data_format="w", genes as rownames)
#' @param output_file character; path to write the expression TSV
#' @param measurement character; which expression metric to use: "TPM", "FPKM", or "log2"
#'   (if "log2", assumes assay_data is already log2-transformed counts/TPM)
#' @param log2_back_transform logical; if TRUE, back-transforms log2 values via 2^x - 1
#' @return invisible(output_file)
prepare_expression_for_ecotyper <- function(mRNA_assay, output_file,
                                             measurement = c("TPM", "FPKM", "log2"),
                                             log2_back_transform = FALSE) {
  measurement <- match.arg(measurement)
  expr <- mRNA_assay@assay_data
  if (!is.data.frame(expr) && !is.matrix(expr))
    stop("mRNA_assay@assay_data must be a matrix or data.frame with genes as rownames")
  if (log2_back_transform) expr <- 2^expr - 1
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(expr, file = output_file, sep = "\t", quote = FALSE,
                     row.names = TRUE, col.names = NA)
  invisible(output_file)
}

#' Run EcoTyper recovery mode on bulk RNA expression
#'
#' Calls EcoTyper_recovery_bulk.R via Rscript as an external process.
#' EcoTyper must be cloned from https://github.com/digitalcytometry/ecotyper.
#'
#' @param expression_file character; path to genes×samples TSV (from prepare_expression_for_ecotyper)
#' @param output_dir character; directory where EcoTyper will write results
#' @param ecotyper_dir character; path to the cloned EcoTyper repository
#' @param cancer_type character; reference dataset to use (default: "Carcinoma")
#' @param annotation_file character or NULL; optional sample annotation TSV with ID column
#' @param threads integer; number of threads (default: 4)
#' @return invisible(output_dir)
run_ecotyper_recovery <- function(expression_file, output_dir,
                                   ecotyper_dir,
                                   cancer_type = "Carcinoma",
                                   annotation_file = NULL,
                                   threads = 4) {
  script <- file.path(ecotyper_dir, "EcoTyper_recovery_bulk.R")
  if (!file.exists(script))
    stop("EcoTyper_recovery_bulk.R not found in ecotyper_dir: ", ecotyper_dir,
         "\nClone EcoTyper from https://github.com/digitalcytometry/ecotyper")
  cmd <- paste("Rscript", shQuote(script),
               "-d", shQuote(cancer_type),
               "-m", shQuote(normalizePath(expression_file)),
               "-o", shQuote(normalizePath(output_dir)),
               "-t", as.integer(threads))
  if (!is.null(annotation_file))
    cmd <- paste(cmd, "-a", shQuote(normalizePath(annotation_file)))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  status <- system(cmd)
  if (status != 0) stop("EcoTyper exited with status ", status, ". Check output above for errors.")
  invisible(output_dir)
}

#' Load EcoTyper output directory into a structured list
#'
#' Reads ecotype abundance/assignment and per-cell-type cell state tables.
#'
#' @param base_dir character; path to EcoTyper output directory
#' @param ecotype_subdir character; subdirectory name for ecotype results
#' @param cell_state_subdir character; subdirectory name for cell state results
#' @return named list:
#'   $Ecotypes$Abundance  — data.frame (samples × ecotype columns)
#'   $Ecotypes$Assignment — data.frame (sample assignments)
#'   $Cell_States$<CellType>$Abundance  — data.frame
#'   $Cell_States$<CellType>$Assignment — data.frame
load_ecotyper_outputs <- function(base_dir,
                                   ecotype_subdir    = "Carcinoma_Ecotypes",
                                   cell_state_subdir = "Carcinoma_Cell_States") {
  .read_eco_tbl <- function(path) {
    if (!file.exists(path)) return(NULL)
    tbl <- utils::read.table(path, sep = "\t", header = TRUE,
                              check.names = FALSE, stringsAsFactors = FALSE)
    if (colnames(tbl)[1] %in% c("ID","Sample","sample_id","SampleID",""))
      tbl <- tibble::column_to_rownames(tbl, var = colnames(tbl)[1])
    tbl
  }

  eco_dir <- file.path(base_dir, ecotype_subdir)
  ecotypes <- list(
    Abundance  = .read_eco_tbl(file.path(eco_dir, "Ecotype_Abundance.txt")),
    Assignment = .read_eco_tbl(file.path(eco_dir, "Ecotype_Assignment.txt"))
  )

  cs_dir <- file.path(base_dir, cell_state_subdir)
  cell_types <- if (dir.exists(cs_dir)) list.dirs(cs_dir, full.names = FALSE, recursive = FALSE) else character(0)
  cell_states <- lapply(setNames(cell_types, cell_types), function(ct) {
    list(
      Abundance  = .read_eco_tbl(file.path(cs_dir, ct, paste0(ct, "_Cell_State_Abundance.txt"))),
      Assignment = .read_eco_tbl(file.path(cs_dir, ct, paste0(ct, "_Cell_State_Assignment.txt")))
    )
  })

  list(Ecotypes = ecotypes, Cell_States = cell_states)
}

#' Run EcoTyper recovery inline (no external Rscript call)
#'
#' Replicates EcoTyper_recovery_bulk.R entirely within R using reference data
#' from the local EcoTyper installation.  Supports the presorted Carcinoma
#' reference (CE1–CE10) and the Lymphoma reference (LE1–LE9); extend by
#' pointing \code{cancer_type} at any other reference whose fractions directory
#' follows the same layout (e.g. a future Sarcoma reference).
#'
#' The NMF H-matrix is solved via multiplicative KL-divergence updates with W
#' fixed to the reference basis — numerically equivalent to EcoTyper's
#' brunet/KL strategy but without spawning an Rscript subprocess.
#'
#' @param mRNA_assay DerivedAssay; processed mRNA assay (data_format="w",
#'   genes as rownames, samples as column names)
#' @param ecotyper_dir character; path to the cloned EcoTyper repository
#' @param cancer_type character; reference to use: \code{"Carcinoma"} (default,
#'   CE1–CE10), \code{"Lymphoma"} (LE1–LE9), or \code{"SoftTissueSarcoma"}
#'   (E1–E3).  The fractions subdirectory is looked up from a built-in table
#'   (SoftTissueSarcoma uses \code{"Custom"}; others use
#'   \code{<cancer_type>_Fractions}).
#' @param measurement character; scale of \code{assay_data}.
#'   \code{"TPM"} or \code{"FPKM"}: linear-scale data — the per-cell-type
#'   auto-detect applies \code{log2(x+1)} if \code{max > 50} AND all values are
#'   non-negative, matching original EcoTyper behaviour.  Suitable for raw counts.
#'   A warning is issued if the matrix contains negative values, since batch
#'   correction on linear scale can produce negatives — use \code{"log2"} then.
#'   \code{"log2"}: already log2-transformed — auto-detect is skipped and values
#'   are z-scored directly.  Use \code{"log2"} for output from
#'   \code{updateProcessedmRNA()}.
#' @param n_iter integer; multiplicative NMF update iterations (default 2000,
#'   matching EcoTyper's brunet default)
#' @param seed integer or NULL; RNG seed for H initialisation.  NULL (default)
#'   gives non-deterministic results matching original EcoTyper behaviour.
#' @return named list matching the output of \code{load_ecotyper_outputs()}:
#'   \describe{
#'     \item{Ecotypes$Abundance}{data.frame (samples x ecotypes)}
#'     \item{Ecotypes$Assignment}{data.frame with Ecotype, AssignmentQ, etc.}
#'     \item{Cell_States$<CellType>$Abundance}{data.frame (samples x states)}
#'     \item{Cell_States$<CellType>$Assignment}{data.frame with State per sample}
#'   }
run_ecotyper_recovery_inline <- function(mRNA_assay,
                                          ecotyper_dir,
                                          cancer_type = "Carcinoma",
                                          measurement = c("TPM", "FPKM", "log2"),
                                          n_iter      = 2000L,
                                          seed        = NULL) {
  measurement    <- match.arg(measurement)
  # "log2": already on log2 scale — skip per-cell-type auto-detect; z-score directly.
  # "TPM"/"FPKM": original auto-detect fires (all(data>=0) && max>50 → log2(x+1)).
  skip_auto_log2 <- (measurement == "log2")

  expr <- as.matrix(mRNA_assay@assay_data)

  # Guard: if the user declares linear scale but the matrix contains negatives,
  # the auto-detect condition `all(data >= 0)` will silently fail and z-score
  # linear values directly — almost certainly wrong.  Warn so the user can fix it.
  if (!skip_auto_log2 && any(expr < 0, na.rm = TRUE)) {
    warning("measurement='", measurement, "' but the expression matrix contains ",
            "negative values.  The auto-detect (all(data >= 0) && max > 50) will ",
            "skip log2 transformation and z-score linear-scale values directly, ",
            "which is likely incorrect.\n",
            "  If this is batch-corrected data (e.g. from updateProcessedmRNA()), ",
            "set measurement = 'log2' instead.")
  }

  # Known fractions subdirectory per reference (SoftTissueSarcoma uses "Custom")
  .known_fractions <- c(
    Carcinoma         = "Carcinoma_Fractions",
    Lymphoma          = "Lymphoma_Fractions",
    SoftTissueSarcoma = "Custom"
  )
  fractions <- if (cancer_type %in% names(.known_fractions))
    .known_fractions[[cancer_type]]
  else
    paste0(cancer_type, "_Fractions")

  ref_base <- file.path(ecotyper_dir, "EcoTyper", cancer_type, fractions)
  if (!dir.exists(ref_base))
    stop("EcoTyper reference not found: ", ref_base,
         "\nKnown cancer_type values: Carcinoma, Lymphoma, SoftTissueSarcoma")

  rank_data <- utils::read.delim(
    file.path(ref_base, "Analysis", "rank_selection", "rank_data.txt"),
    stringsAsFactors = FALSE, check.names = FALSE)

  ecotypes_def <- utils::read.delim(
    file.path(ref_base, "Ecotypes", "discovery", "ecotypes.txt"),
    stringsAsFactors = FALSE, check.names = FALSE)

  # Sort ecotype factor — handles CE1..CE10, LE1..LE9, E1..En, or generic labels
  # (mirrors ecotype_to_factor() from EcoTyper/pipeline/lib/misc.R)
  .eco_to_factor <- function(v) {
    unq <- sort(unique(as.character(v)))
    for (pfx in c("CE", "LE", "E")) {
      nums <- suppressWarnings(as.integer(gsub(pfx, "", unq)))
      if (!any(is.na(nums))) {
        return(factor(as.character(v),
                      levels = paste0(pfx, sort(nums))))
      }
    }
    as.factor(as.character(v))
  }
  ecotypes_def$Ecotype <- .eco_to_factor(ecotypes_def$Ecotype)
  ecotypes_def <- ecotypes_def[order(ecotypes_def$Ecotype), ]

  eps <- .Machine$double.eps

  # posneg: split mixed-sign matrix into stacked [pos; neg] halves
  # equivalent to NMF::posneg() but without the NMF package dependency
  .posneg <- function(m) {
    pos <- pmax(m, 0); rownames(pos) <- paste0(rownames(m), "__pos")
    neg <- pmax(-m, 0)
    rbind(pos, neg)
  }

  # KL-divergence multiplicative H update with fixed W (Lee & Seung 2001)
  # Equivalent to EcoTyper's NMFpredict() brunet/KL strategy
  .nmf_predict <- function(W, data_scaled) {
    train_genes <- gsub("__pos", "", rownames(W)[grepl("__pos", rownames(W))])
    nd <- data_scaled[match(train_genes, rownames(data_scaled)), , drop = FALSE]
    rownames(nd) <- train_genes
    nd[is.na(nd)] <- 0
    V <- .posneg(nd)

    keep <- apply(V, 1, var) > 0          # filter constant rows (matches EcoTyper)
    V    <- V[keep,  , drop = FALSE]
    Wk   <- as.matrix(W[keep, , drop = FALSE])

    n_states <- ncol(Wk)
    if (!is.null(seed)) set.seed(seed)
    H    <- matrix(stats::runif(n_states * ncol(V)), nrow = n_states, ncol = ncol(V))
    colnames(H) <- colnames(V)
    rownames(H) <- colnames(Wk)
    Wsum <- colSums(Wk) + eps

    for (i in seq_len(as.integer(n_iter))) {
      WH <- Wk %*% H;  WH[WH < eps] <- eps
      H  <- H * (t(Wk) %*% (V / WH)) / Wsum
      if (i %% 10L == 0L) H[H < eps] <- eps
    }
    H
  }

  all_H            <- NULL
  all_classes_filt <- NULL
  cell_state_results <- list()

  for (ct in rank_data[, 1]) {
    n_states   <- rank_data[rank_data[, 1] == ct, 2]
    states_dir <- file.path(ref_base, "Cell_States", "discovery", ct, n_states)

    W              <- utils::read.delim(file.path(states_dir, "W.txt"),
                                        check.names = FALSE)
    mapping        <- utils::read.delim(
      file.path(states_dir, "mapping_to_initial_states.txt"),
      stringsAsFactors = FALSE, check.names = FALSE)
    init_gene_info <- utils::read.delim(
      file.path(states_dir, "initial_gene_info.txt"),
      stringsAsFactors = FALSE, check.names = FALSE)

    data_ct <- expr[match(init_gene_info$Gene, rownames(expr)), , drop = FALSE]
    rownames(data_ct) <- init_gene_info$Gene
    data_ct[is.na(data_ct)] <- 0

    if (!skip_auto_log2 &&
        all(data_ct >= 0, na.rm = TRUE) && max(data_ct, na.rm = TRUE) > 50)
      data_ct <- log2(data_ct + 1)

    tmp_cp  <- colnames(data_ct)
    data_ct <- t(apply(data_ct, 1, scale))
    colnames(data_ct) <- tmp_cp
    data_ct[is.na(data_ct)] <- 0

    H      <- .nmf_predict(W, data_ct)
    H_norm <- apply(H, 2, function(x) x / (sum(x) + eps))
    rownames(H_norm) <- colnames(W)

    H_mapped <- H_norm[match(mapping$InitialState, rownames(H_norm)), , drop = FALSE]
    rownames(H_mapped) <- mapping$State

    state_assign <- data.frame(
      ID    = colnames(H_mapped),
      State = apply(H_mapped, 2, function(x) rownames(H_mapped)[which.max(x)]),
      stringsAsFactors = FALSE)

    H_eco_rows           <- H_mapped
    rownames(H_eco_rows) <- paste0(ct, "_", rownames(H_mapped))
    all_H <- rbind(all_H, H_eco_rows)

    eco_states <- ecotypes_def[ecotypes_def$CellType == ct, "State"]
    ct_filt    <- state_assign[state_assign$State %in% eco_states,
                               c("ID", "State"), drop = FALSE]
    colnames(ct_filt)[2] <- ct
    all_classes_filt <- if (is.null(all_classes_filt)) ct_filt else
      merge(all_classes_filt, ct_filt, by = "ID", all = TRUE)

    cell_state_results[[ct]] <- list(
      Abundance  = as.data.frame(t(H_mapped)),
      Assignment = state_assign)
  }

  all_H <- all_H[match(ecotypes_def$ID, rownames(all_H)), , drop = FALSE]

  H_eco <- do.call(rbind, lapply(levels(ecotypes_def$Ecotype), function(eco) {
    inc <- ecotypes_def[ecotypes_def$Ecotype == eco, "ID"]
    apply(all_H[rownames(all_H) %in% inc, , drop = FALSE], 2, mean, na.rm = TRUE)
  }))
  rownames(H_eco) <- levels(ecotypes_def$Ecotype)
  H_eco <- apply(H_eco, 2, function(x) x / (sum(x) + eps))

  p_vals <- do.call(rbind, lapply(levels(ecotypes_def$Ecotype), function(eco) {
    inc <- ecotypes_def[ecotypes_def$Ecotype == eco, "ID"]
    apply(all_H, 2, function(x)
      tryCatch(stats::t.test(x[rownames(all_H) %in% inc],
                             x[!(rownames(all_H) %in% inc)])$p.value,
               error = function(e) 1))
  }))
  rownames(p_vals) <- levels(ecotypes_def$Ecotype)

  assignment <- data.frame(
    ID         = colnames(H_eco),
    MaxEcotype = apply(H_eco, 2, function(x) rownames(H_eco)[which.max(x)]),
    stringsAsFactors = FALSE)
  assignment$AssignmentP <- sapply(seq_len(ncol(H_eco)),
                                    function(i) p_vals[which.max(H_eco[, i]), i])
  assignment$AssignmentQ <- stats::p.adjust(assignment$AssignmentP, method = "BH")
  assignment$AssignedToEcotypeStates <- assignment$ID %in% all_classes_filt$ID
  assignment$Ecotype <- ifelse(
    (assignment$AssignmentQ < 0.25) & assignment$AssignedToEcotypeStates,
    as.character(assignment$MaxEcotype), "Unassigned")
  assignment$Ecotype <- factor(
    assignment$Ecotype,
    levels = c(levels(ecotypes_def$Ecotype), "Unassigned"))

  list(
    Ecotypes     = list(Abundance = as.data.frame(t(H_eco)), Assignment = assignment),
    Cell_States  = cell_state_results,
    ecotypes_def = ecotypes_def)
}

#' Prepare EcoTyper features for endpoint analysis
#'
#' Joins ecotype/cell-state abundance tables with sample metadata and optionally
#' computes TP2 - baseline delta values for paired longitudinal analysis.
#'
#' @param ecotyper_data list; output of load_ecotyper_outputs()
#' @param sample_metadata data.frame; must contain sample_id_col and timepoint_col
#' @param sample_id_col character
#' @param timepoint_col character; column in sample_metadata with timepoint labels
#' @param baseline_label character; value in timepoint_col for baseline samples
#' @param tp2_label character; value in timepoint_col for TP2 samples
#' @param biol_level character; features to include: "ecotype" (ECO_* columns),
#'   "cell_state" (CS_* columns), "ce_cellstate" (ECOCS_* CE-level cell-state mean
#'   sums, requires ecotypes_def in ecotyper_data), or "both" (all three).
#' @return list:
#'   $baseline — data.frame (samples × features) for baseline samples
#'   $delta    — data.frame (patients × delta features); NULL if no paired samples
#'   $feature_ids — character vector of feature column names
prepare_ecotyper_features <- function(ecotyper_data, sample_metadata,
                                       sample_id_col      = "Sample_ID",
                                       patient_id_col     = "Patient_ID",
                                       timepoint_col      = "Timepoint",
                                       baseline_label     = "Baseline",
                                       tp2_label          = "TP2",
                                       baseline_aliases   = c("tp1", "t1", "timepoint1",
                                                               "timepoint 1", "visit1",
                                                               "baseline"),
                                       tp2_aliases        = c("tp2", "t2", "timepoint2",
                                                               "timepoint 2", "visit2",
                                                               "on.treatment", "on treatment",
                                                               "ontreatment"),
                                       biol_level         = c("ecotype", "cell_state",
                                                               "ce_cellstate", "both")) {
  biol_level <- match.arg(biol_level)

  # Validate patient_id_col — skip delta gracefully if absent
  if (!patient_id_col %in% names(sample_metadata)) {
    warning("patient_id_col '", patient_id_col,
            "' not found in sample_metadata — delta will be skipped.")
    patient_id_col <- NULL
  }

  # Normalise timepoint values to canonical sentinels so that
  # "TP1", "tp1", "Baseline", "baseline", "T1" etc. all resolve identically.
  .norm_tp <- function(x) {
    lx     <- tolower(trimws(x))
    bl_set <- unique(tolower(trimws(c(baseline_label, baseline_aliases))))
    tp_set <- unique(tolower(trimws(c(tp2_label,      tp2_aliases))))
    ifelse(lx %in% bl_set, "__baseline__",
    ifelse(lx %in% tp_set, "__tp2__", lx))
  }

  .tbl_to_feature_df <- function(tbl, prefix) {
    if (is.null(tbl)) return(NULL)
    df <- as.data.frame(tbl)
    df[[sample_id_col]] <- rownames(df)
    rownames(df) <- NULL
    feat_cols <- setdiff(names(df), sample_id_col)
    names(df)[names(df) != sample_id_col] <- paste0(prefix, "_", feat_cols)
    df
  }

  feature_dfs <- list()
  if (biol_level %in% c("ecotype", "both"))
    feature_dfs[["ecotype"]] <- .tbl_to_feature_df(ecotyper_data$Ecotypes$Abundance, "ECO")
  if (biol_level %in% c("cell_state", "both"))
    for (ct in names(ecotyper_data$Cell_States))
      feature_dfs[[ct]] <- .tbl_to_feature_df(ecotyper_data$Cell_States[[ct]]$Abundance,
                                               paste0("CS_", ct))
  if (biol_level %in% c("ce_cellstate", "both") && !is.null(ecotyper_data$ecotypes_def)) {
    eco_def    <- ecotyper_data$ecotypes_def
    eco_levels <- levels(eco_def$Ecotype)
    # Abundance data.frames are samples × states — access state columns directly
    first_abund <- ecotyper_data$Cell_States[[1]]$Abundance
    n_samples   <- nrow(first_abund)
    ecocs_mat <- do.call(cbind, lapply(eco_levels, function(eco) {
      members <- eco_def[eco_def$Ecotype == eco, ]
      vecs <- lapply(seq_len(nrow(members)), function(i) {
        ct    <- members$CellType[i]
        st    <- members$State[i]
        abund <- ecotyper_data$Cell_States[[ct]]$Abundance
        if (is.null(abund) || !st %in% names(abund)) return(NULL)
        abund[[st]]
      })
      vecs <- Filter(Negate(is.null), vecs)
      if (length(vecs) == 0) return(rep(NA_real_, n_samples))
      rowMeans(do.call(cbind, vecs), na.rm = TRUE)
    }))
    ecocs_df <- as.data.frame(ecocs_mat)
    names(ecocs_df) <- paste0("ECOCS_", eco_levels)
    ecocs_df[[sample_id_col]] <- rownames(first_abund)
    feature_dfs[["ce_cellstate"]] <- ecocs_df
  }

  # Merge all feature tables by sample_id_col
  feat_df <- Reduce(function(a, b) merge(a, b, by = sample_id_col, all = TRUE), feature_dfs)
  if (is.null(feat_df)) return(list(baseline = NULL, delta = NULL, feature_ids = character(0)))

  feature_ids <- setdiff(names(feat_df), sample_id_col)

  # Join with metadata — include patient_id_col when available
  meta_cols <- c(sample_id_col, timepoint_col,
                 if (!is.null(patient_id_col)) patient_id_col)
  meta_sub  <- sample_metadata[, meta_cols, drop = FALSE]
  merged    <- merge(feat_df, meta_sub, by = sample_id_col)
  tp_norm   <- .norm_tp(merged[[timepoint_col]])

  baseline_df <- merged[tp_norm == "__baseline__", ]
  baseline_df <- baseline_df[, c(sample_id_col, feature_ids), drop = FALSE]

  # Delta: TP2 − baseline per patient (requires a resolved patient_id_col)
  delta_df <- NULL
  if (!is.null(patient_id_col) && "__tp2__" %in% tp_norm) {
    tp2_df   <- merged[tp_norm == "__tp2__", ]
    base_pts <- baseline_df
    base_pts[[patient_id_col]] <- merged[[patient_id_col]][
      match(base_pts[[sample_id_col]], merged[[sample_id_col]])]
    tp2_pts  <- tp2_df[, c(patient_id_col, feature_ids), drop = FALSE]
    shared   <- intersect(base_pts[[patient_id_col]], tp2_pts[[patient_id_col]])
    if (length(shared) > 0) {
      base_m <- base_pts[base_pts[[patient_id_col]] %in% shared, ]
      tp2_m  <- tp2_pts[tp2_pts[[patient_id_col]]  %in% shared, ]
      base_m <- base_m[order(base_m[[patient_id_col]]), ]
      tp2_m  <- tp2_m[order(tp2_m[[patient_id_col]]), ]
      delta_df <- base_m[, c(patient_id_col, sample_id_col), drop = FALSE]
      for (feat in feature_ids)
        delta_df[[feat]] <- tp2_m[[feat]] - base_m[[feat]]
    }
  }

  list(baseline = baseline_df, delta = delta_df, feature_ids = feature_ids)
}
