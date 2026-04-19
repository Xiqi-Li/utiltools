# TIDE (Tumor Immune Dysfunction and Exclusion) — bulk RNA analysis
# TIDEpy is called as an external Python CLI tool.
# Reference: https://tide.dfci.harvard.edu/ | https://jingxinfu.github.io/TIDEpy/

#' Prepare mRNA assay expression for TIDEpy input
#'
#' Writes a tab-delimited genes×samples matrix suitable for tidepy.
#' TIDEpy expects normalized expression (TPM/FPKM); if assay_data is log2-transformed,
#' set log2_back_transform=TRUE to back-transform before writing.
#'
#' @param mRNA_assay DerivedAssay; processed mRNA assay (data_format="w", genes as rownames)
#' @param output_file character; path to write expression TSV
#' @param log2_back_transform logical; back-transform log2 via 2^x - 1 (default TRUE for processed mRNA)
#' @return invisible(output_file)
prepare_expression_for_tidepy <- function(mRNA_assay, output_file,
                                           log2_back_transform = TRUE) {
  expr <- mRNA_assay@assay_data
  if (!is.data.frame(expr) && !is.matrix(expr))
    stop("mRNA_assay@assay_data must be a matrix or data.frame with genes as rownames")
  if (log2_back_transform) expr <- 2^expr - 1
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(expr, file = output_file, sep = "\t", quote = FALSE,
                     row.names = TRUE, col.names = NA)
  invisible(output_file)
}

#' Run TIDEpy to compute TIDE immune dysfunction/exclusion scores
#'
#' Calls tidepy as an external Python process. Install tidepy with:
#'   pip install tidepy
#'
#' Cancer types validated in tidepy: "Melanoma", "NSCLC". Other cancer types
#' are experimental — see https://jingxinfu.github.io/TIDEpy/ for details.
#'
#' @param expression_file character; path to genes×samples TSV (from prepare_expression_for_tidepy)
#' @param output_file character; path where TIDE score TSV will be written
#' @param cancer_type character; cancer type for TIDE model (default: "Melanoma")
#' @param tidepy_cmd character; command or path for tidepy (default: "tidepy" if on PATH)
#' @return invisible(output_file)
run_tidepy <- function(expression_file, output_file,
                        cancer_type = "Melanoma",
                        tidepy_cmd  = "tidepy") {
  cmd <- paste(tidepy_cmd,
               shQuote(normalizePath(expression_file)),
               "-o", shQuote(normalizePath(output_file)),
               "-c", shQuote(cancer_type))
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  status <- system(cmd)
  if (status != 0)
    stop("tidepy exited with status ", status,
         ".\nInstall with: pip install tidepy",
         "\nCommand run: ", cmd)
  invisible(output_file)
}

#' Load TIDE output TSV into a data.frame
#'
#' Reads the output of tidepy, renames the first column to sample_id_col.
#' TIDE output columns include: TIDE, Responder, IFNG, MSI Score, CD274, CD8,
#' CTL.flag, Dysfunction, Exclusion, MDSC, CAF, TAM M2.
#'
#' @param tide_file character; path to TIDE output TSV
#' @param sample_id_col character; name to assign to the sample ID column (default: "Sample_ID")
#' @return data.frame with sample_id_col + all TIDE metric columns
load_tide_output <- function(tide_file, sample_id_col = "Sample_ID") {
  if (!file.exists(tide_file))
    stop("TIDE output file not found: ", tide_file)
  tbl <- utils::read.table(tide_file, sep = "\t", header = TRUE,
                            check.names = FALSE, stringsAsFactors = FALSE)
  names(tbl)[1] <- sample_id_col
  tbl
}
