
#' readSNP
#'
#' read snps according to the provided snp assay information
#' if there are different columns,remove them, only common columns will be kept.
#'
#' @param snp_assay_info data.frame. snp assay information.
#' @param sample_id_column character. column for sample id.
#' @param directory_column character. column for directory.
#' @param file_column character. column for file name.
#' @param seperator character. separator used for reading files.
#' @param ... list. extra parameters passed to read.table
#'
#' @return data.frame. snp dataframe.
#' @export
#'

readSNP<-function(snp_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Directory"),file_column="File",seperator="\t",...){
  directory_column=match.arg(directory_column)
  stopifnot("snp_assay_info doesn't contain all columns"=all(c(sample_id_column,directory_column,file_column) %in% colnames(snp_assay_info)))
  n <- nrow(snp_assay_info)
  cat(sprintf("Reading %d SNP files...\n", n))
  cat(sprintf("%-8s %-35s %8s %8s\n", "File", "Sample_ID", "Elapsed", "Rows"))
  cat(strrep("-", 62), "\n")
  total_snps <- utils::read.csv2(file.path(snp_assay_info[1,directory_column],snp_assay_info[1,file_column]),sep=seperator,header=T,stringsAsFactors=F,check.names=F)
  total_snps <- data.frame(Sample_ID=rep(snp_assay_info[1,sample_id_column],nrow(total_snps)),total_snps)
  total_snps <- total_snps[FALSE,]
  for (i in 1:n){
    snpfile <- file.path(snp_assay_info[i,directory_column],snp_assay_info[i,file_column])
    t0 <- proc.time()[["elapsed"]]
    snps <- tryCatch(
      utils::read.csv2(snpfile,sep=seperator,header=T,stringsAsFactors=F,check.names=F,...),
      error = function(e) {
        cat(sprintf("[%d/%d] %-35s  SKIPPED (empty or unreadable: %s)\n",
                    i, n, snp_assay_info[i,sample_id_column], conditionMessage(e)))
        return(NULL)
      }
    )
    if (is.null(snps)) next
    snps <- data.frame(Sample_ID=rep(snp_assay_info[i,sample_id_column],nrow(snps)),snps)
    cat(sprintf("[%d/%d] %-35s %7.1fs %8d\n", i, n, snp_assay_info[i,sample_id_column],
                proc.time()[["elapsed"]]-t0, nrow(snps)))
    if(!all(colnames(total_snps)==colnames(snps))){
      warning("Differrent columns found in different snp files!")
      common_columns <- intersect(colnames(snps),colnames(total_snps))
      cat(sprintf("       Column mismatch — keeping %d common columns.\n", length(common_columns)))
      total_snps <- rbind(total_snps[,common_columns],snps[common_columns])
    } else {
      total_snps <- rbind(total_snps,snps)
    }
  }
  total_snps$type="SNP"
  cat(sprintf("Done. %d SNP rows across %d samples.\n", nrow(total_snps), n))
  return(total_snps)
}

#' readInDel
#'
#' read indels according to the provided indel assay information
#' if there are different columns,remove them, only common columns will be kept.
#'
#' @param indel_assay_info data.frame. indel assay information.
#' @param sample_id_column character. column for sample id.
#' @param directory_column character. column for directory.
#' @param file_column character. column for file name.
#' @param seperator character. separator used for reading files.
#' @param ... list. extra parameters passed to read.table
#'
#' @return data.frame. indel dataframe.
#' @export
#'

readInDel<-function(indel_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Directory"),file_column="File",seperator="\t",...){
  directory_column=match.arg(directory_column)
  stopifnot("indel_assay_info doesn't contain all columns"=all(c(sample_id_column,directory_column,file_column) %in% colnames(indel_assay_info)))
  n <- nrow(indel_assay_info)
  cat(sprintf("Reading %d INDEL files...\n", n))
  cat(sprintf("%-8s %-35s %8s %8s\n", "File", "Sample_ID", "Elapsed", "Rows"))
  cat(strrep("-", 62), "\n")
  total_indels <- utils::read.csv2(file.path(indel_assay_info[1,directory_column],indel_assay_info[1,file_column]),sep=seperator,header=T,stringsAsFactors=F,check.names=F)
  total_indels <- data.frame(Sample_ID=rep(indel_assay_info[1,sample_id_column],nrow(total_indels)),total_indels)
  total_indels <- total_indels[FALSE,]
  for (i in 1:n){
    indelfile <- file.path(indel_assay_info[i,directory_column],indel_assay_info[i,file_column])
    t0 <- proc.time()[["elapsed"]]
    indels <- tryCatch(
      utils::read.csv2(indelfile,sep=seperator,header=T,stringsAsFactors=F,check.names=F,...),
      error = function(e) {
        cat(sprintf("[%d/%d] %-35s  SKIPPED (empty or unreadable: %s)\n",
                    i, n, indel_assay_info[i,sample_id_column], conditionMessage(e)))
        return(NULL)
      }
    )
    if (is.null(indels)) next
    indels <- data.frame(Sample_ID=rep(indel_assay_info[i,sample_id_column],nrow(indels)),indels)
    cat(sprintf("[%d/%d] %-35s %7.1fs %8d\n", i, n, indel_assay_info[i,sample_id_column],
                proc.time()[["elapsed"]]-t0, nrow(indels)))
    if(!all(colnames(total_indels)==colnames(indels))){
      warning("Differrent columns found in different indel files!")
      common_columns <- intersect(colnames(indels),colnames(total_indels))
      cat(sprintf("       Column mismatch — keeping %d common columns.\n", length(common_columns)))
      total_indels <- rbind(total_indels[,common_columns],indels[common_columns])
    } else {
      total_indels <- rbind(total_indels,indels)
    }
  }
  total_indels$type=ifelse(total_indels$type=="I","INS",ifelse(total_indels$type=="D","DEL",total_indels$type))
  cat(sprintf("Done. %d INDEL rows across %d samples.\n", nrow(total_indels), n))
  return(total_indels)
}

# based on copynumber_assay_info, read assay data
#' readCN
#'
#' read segment data accroding to provided copynumber assay information
#'
#' @param copynumber_assay_info data.frame. copynumber assay information.
#' @param sample_id_column character. column for sample id.
#' @param directory_column character. column for directory.
#' @param file_column character. column for file name.
#' @param seperator character. separator used for reading files.
#' @param ... list. extra parameters passed to read.table
#'
#' @return data.frame. segment dataframe.
#' @export
#'

readCN<-function(copynumber_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Directory"),file_column="File",seperator="\t",...){
  directory_column=match.arg(directory_column)
  stopifnot("copynumber_assay_info doesn't contain all columns"=all(c(sample_id_column,directory_column,file_column) %in% colnames(copynumber_assay_info)))
  n <- nrow(copynumber_assay_info)
  cat(sprintf("Reading %d CN segment files [%s]...\n", n, file_column))
  cat(sprintf("%-8s %-35s %8s %8s\n", "File", "Sample_ID", "Elapsed", "Segs"))
  cat(strrep("-", 62), "\n")
  segments <- vector("list", n)
  for (i in 1:n) {
    segListfile <- file.path(copynumber_assay_info[i,directory_column],copynumber_assay_info[i,file_column])
    t0 <- proc.time()[["elapsed"]]
    segment <- tryCatch(
      utils::read.csv2(segListfile,header=T,stringsAsFactors=F,check.names=F,sep=seperator,...),
      error = function(e) {
        cat(sprintf("[%d/%d] %-35s  SKIPPED (empty or unreadable: %s)\n",
                    i, n, copynumber_assay_info[i,sample_id_column], conditionMessage(e)))
        return(NULL)
      }
    )
    if (is.null(segment)) next
    if(file_column=="SegList_File"){
      colnames(segment) <- c("Sample_ID","chromosome","start","end","probes","segmean")
      segment$segmean <- as.numeric(segment$segmean)
      segment[["Sample_ID"]] <- copynumber_assay_info[i,sample_id_column]
    }
    if(file_column=="SegLog2_File"){
      colnames(segment) <- c("chromosome","start","end","width","ref_probes","tumor_probes","log2ratio")
      segment$log2ratio <- as.numeric(segment$log2ratio)
      segment <- data.frame(Sample_ID=copynumber_assay_info[i,sample_id_column],segment)
    }
    cat(sprintf("[%d/%d] %-35s %7.1fs %8d\n", i, n, copynumber_assay_info[i,sample_id_column],
                proc.time()[["elapsed"]]-t0, nrow(segment)))
    segments[[i]] <- segment
  }
  segments <- do.call(rbind, segments)
  cat(sprintf("Done. %d segment rows across %d samples.\n", nrow(segments), n))
  return(segments)
}

#' readPurity
#'
#' read purity/ploidy data  according to provided purity assay information.
#'
#' @param purity_assay_info data.frame. purity assay information.
#' @param sample_id_column character. column for sample id.
#' @param directory_column character. column for directory.
#' @param file_column character. column for file name.
#' @param seperator character. separator used for reading files.
#' @param ... list. extra parameters passed to read.table
#'
#' @return data.frame. purity dataframe.
#' @export
#'

readPurity<-function(purity_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Directory"),file_column="File",seperator="\t",...){
  directory_column=match.arg(directory_column)
  stopifnot("purity_assay_info doesn't contain all columns"=all(c(sample_id_column,directory_column,file_column) %in% colnames(purity_assay_info)))
  n <- nrow(purity_assay_info)
  cat(sprintf("Reading %d purity files...\n", n))
  cat(sprintf("%-8s %-35s %8s %12s %8s\n", "File", "Sample_ID", "Elapsed", "Cellularity", "Ploidy"))
  cat(strrep("-", 74), "\n")
  purities <- vector("list", n)
  for (i in 1:n) {
    sample_id <- purity_assay_info[i,sample_id_column]
    t0 <- proc.time()[["elapsed"]]
    alt_sol <- utils::read.table(file.path(purity_assay_info[i,directory_column],purity_assay_info[i,file_column]),
                                 sep=seperator,header=T,stringsAsFactors=F,check.names=F,...)
    purity <- data.frame(Sample_ID=sample_id,
                         cellularity=alt_sol[1,"cellularity"],
                         ploidy=alt_sol[1,"ploidy"])
    cat(sprintf("[%d/%d] %-35s %7.1fs %11.3f %8.2f\n", i, n, sample_id,
                proc.time()[["elapsed"]]-t0, purity$cellularity, purity$ploidy))
    purities[[i]] <- purity
  }
  purities <- do.call(rbind, purities)
  cat(sprintf("Done. %d samples. Cellularity range: [%.2f, %.2f].\n",
              n, min(purities$cellularity), max(purities$cellularity)))
  return(purities)
}

#' readSequenzaDir
#'
#' Read all relevant outputs from a Sequenza output directory in a single call.
#' Discovers files by suffix pattern — no prefix or file name needs to be specified.
#' Returns allele-specific segments and purity/ploidy estimates with a fit-ambiguity flag.
#'
#' @param sequenza_assay_info data.frame. Manifest with one row per sample; must contain
#'   \code{sample_id_column} and \code{directory_column} pointing to the Sequenza output folder.
#' @param sample_id_column character. Column name for sample IDs. Default \code{"Sample_ID"}.
#' @param directory_column character. Column pointing to the Sequenza output directory for each
#'   sample. Use \code{"Remote_Directory"} for paths on a remote server/HPC/Foundry, or
#'   \code{"Directory"} for local disk paths. Consistent with all other \code{read*()} functions.
#' @param read_segments logical. Whether to read \code{_segments.txt}. Default \code{TRUE}.
#' @param read_confints logical. Whether to read \code{_confints_CP.txt} for purity CI.
#'   Default \code{TRUE}.
#' @param ambiguity_threshold numeric. Sequenza fits multiple (cellularity, ploidy) solutions
#'   ranked by SLPP (sum of log posterior probability). When
#'   \code{SLPP[2] / SLPP[1] > ambiguity_threshold}, the top solution is not decisively better
#'   than the second and \code{purity_ambiguous} is set to \code{TRUE}. Such samples should be
#'   manually inspected via \code{_CP_contours.pdf}. Default 0.01 (i.e., second solution reaches
#'   >1\% of top solution's posterior). See \code{METHODS.md §Purity ambiguity} and
#'   Favero et al. 2015 \emph{Ann Oncol} for details.
#' @param seperator character. Column separator for reading files. Default \code{"\t"}.
#' @param ... Additional arguments passed to \code{read.table}.
#'
#' @details
#' \strong{Segments (\code{$segments}):} Columns from Sequenza \code{_segments.txt} are renamed:
#' \code{start.pos -> start}, \code{end.pos -> end}; \code{segmean = log2(depth.ratio)} is
#' computed so the output is compatible with \code{isar_transform()} and \code{gggenome()}.
#' \code{A} = major allele copy number; \code{B} = minor allele copy number (B = 0 indicates LOH).
#' Non-finite \code{segmean} values (from \code{depth.ratio = 0}) are set to \code{-10}.
#'
#' \strong{Purity (\code{$purity}):} Row 1 of \code{_alternative_solutions.txt} gives the
#' maximum-likelihood (cellularity, ploidy) estimate. \code{purity_ambiguous} flags samples
#' where the second solution's SLPP is within \code{ambiguity_threshold} of the first — these
#' need manual review. \code{purity_ci_low} and \code{purity_ci_high} are the first and third
#' rows of \code{_confints_CP.txt} (lower/upper confidence bounds on cellularity).
#'
#' @return Named list with:
#'   \describe{
#'     \item{\code{$segments}}{data.frame with columns
#'       \code{Sample_ID, chromosome, start, end, segmean, CNt, A, B}. Long format.}
#'     \item{\code{$purity}}{data.frame with columns
#'       \code{Sample_ID, cellularity, ploidy, purity_ambiguous, purity_ci_low, purity_ci_high}.}
#'   }
#' @export
#'

readSequenzaDir <- function(sequenza_assay_info,
                            sample_id_column    = "Sample_ID",
                            directory_column    = c("Remote_Directory", "Directory"),
                            read_segments       = TRUE,
                            read_confints       = TRUE,
                            ambiguity_threshold = 0.01,
                            seperator           = "\t", ...) {
  directory_column <- match.arg(directory_column)
  stopifnot("sequenza_assay_info doesn't contain all required columns" =
              all(c(sample_id_column, directory_column) %in% colnames(sequenza_assay_info)))

  n <- nrow(sequenza_assay_info)
  cat(sprintf("Reading Sequenza outputs for %d samples...\n", n))
  cat(sprintf("%-8s %-35s %8s %12s %8s %8s %7s\n", "Sample", "Sample_ID", "Elapsed", "Cellularity", "Ploidy", "Segs", "SLPP"))
  cat(strrep("-", 92), "\n")
  all_segments <- NULL
  all_purity   <- NULL

  for (i in 1:n) {
    sample_id <- sequenza_assay_info[i, sample_id_column]
    seq_dir   <- sequenza_assay_info[i, directory_column]
    t0 <- proc.time()[["elapsed"]]

    # --- Purity: alternative_solutions.txt ---
    alt_sol_file <- list.files(seq_dir, pattern = "_alternative_solutions\\.txt$", full.names = TRUE)
    if (length(alt_sol_file) != 1) {
      warning(sample_id, ": _alternative_solutions.txt not found in ", seq_dir, " — skipping sample.")
      all_purity <- rbind(all_purity, data.frame(
        Sample_ID        = sample_id,
        cellularity      = NA_real_,
        ploidy           = NA_real_,
        slpp_ratio       = NA_real_,
        purity_ambiguous = NA,
        purity_ci_low    = NA_real_,
        purity_ci_high   = NA_real_,
        stringsAsFactors = FALSE
      ))
      next
    }
    alt_sol <- utils::read.table(alt_sol_file, sep = seperator, header = TRUE,
                                 stringsAsFactors = FALSE, check.names = FALSE, ...)
    slpp_ratio <- if (nrow(alt_sol) >= 2) alt_sol[2, "SLPP"] / alt_sol[1, "SLPP"] else 0
    purity_ambiguous <- slpp_ratio > ambiguity_threshold

    purity_row <- data.frame(
      Sample_ID        = sample_id,
      cellularity      = alt_sol[1, "cellularity"],
      ploidy           = alt_sol[1, "ploidy"],
      slpp_ratio       = round(slpp_ratio, 4),
      purity_ambiguous = purity_ambiguous,
      purity_ci_low    = NA_real_,
      purity_ci_high   = NA_real_,
      stringsAsFactors = FALSE
    )

    # --- Optional: confints_CP.txt ---
    if (read_confints) {
      confints_file <- list.files(seq_dir, pattern = "_confints_CP\\.txt$", full.names = TRUE)
      if (length(confints_file) == 1) {
        confints <- utils::read.table(confints_file, sep = seperator, header = TRUE,
                                      stringsAsFactors = FALSE, check.names = FALSE, ...)
        if (nrow(confints) >= 1) {
          purity_row$purity_ci_low  <- confints[1, "cellularity"]
          purity_row$purity_ci_high <- confints[nrow(confints), "cellularity"]
        }
      }
    }
    all_purity <- rbind(all_purity, purity_row)

    # --- Segments: _segments.txt ---
    n_segs <- NA_integer_
    if (read_segments) {
      seg_file <- list.files(seq_dir, pattern = "_segments\\.txt$", full.names = TRUE)
      if (length(seg_file) != 1) {
        warning(sample_id, ": _segments.txt not found in ", seq_dir, " — skipping segments for this sample.")
        next
      }
      seg <- utils::read.table(seg_file, sep = seperator, header = TRUE,
                               stringsAsFactors = FALSE, check.names = FALSE, ...)
      segmean_vals <- log2(seg[["depth.ratio"]])
      segmean_vals[!is.finite(segmean_vals)] <- -10  # depth.ratio = 0 -> -Inf -> set -10
      seg_out <- data.frame(
        Sample_ID  = sample_id,
        chromosome = seg[["chromosome"]],
        start      = seg[["start.pos"]],
        end        = seg[["end.pos"]],
        segmean    = segmean_vals,
        CNt        = seg[["CNt"]],
        A          = seg[["A"]],
        B          = seg[["B"]],
        stringsAsFactors = FALSE
      )
      all_segments <- rbind(all_segments, seg_out)
      n_segs <- nrow(seg_out)
    }
    flag <- if (isTRUE(purity_ambiguous)) "*" else " "
    cat(sprintf("[%d/%d] %-35s %7.1fs %11.3f %8.2f %8s %6.4f%s\n", i, n, sample_id,
                proc.time()[["elapsed"]]-t0,
                purity_row$cellularity, purity_row$ploidy,
                if (is.na(n_segs)) "-" else as.character(n_segs),
                slpp_ratio, flag))
  }

  cat(sprintf("Done. %d samples. Cellularity range: [%.2f, %.2f].\n",
              n, min(all_purity$cellularity), max(all_purity$cellularity)))
  result <- list(purity = all_purity)
  if (read_segments) result$segments <- all_segments
  return(result)
}

#' readRSEM
#'
#' read mRNA expression according to provided rsem assay information
#'
#' @param rsem_assay_info data.frame. rsem assay information.
#' @param sample_id_column character. column for sample id.
#' @param directory_column character. column for directory.
#' @param file_column character. column for file name.
#' @param seperator character. separator used for reading files.
#' @param measurement character. column host prefered expression data.
#' @param protein_coding_only logic. whether only keep protein coding genes.
#' @param ens2symbol data.frame. mapping table between Ensemble_ID and Gene_Symbol
#' @param protein_coding_info data.frame. protein coding gene information.
#' @param ... list. extra parameters passed to read.table
#'
#' @return data.frame. mRNA expression dataframe.
#' @export
#'

readRSEM<-function(rsem_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Directory"),file_column="File",seperator="\t",measurement=c("TPM","FPKM","expected_count"),protein_coding_only=T,ens2symbol,protein_coding_info,...){
  directory_column=match.arg(directory_column)
  stopifnot("rsem_assay_info doesn't contain all columns"=all(c(sample_id_column,directory_column,file_column) %in% colnames(rsem_assay_info)))
  measurement=match.arg(measurement)
  n <- nrow(rsem_assay_info)
  cat(sprintf("Reading %d RSEM files [%s]...\n", n, measurement))
  cat(sprintf("%-5s %-35s %8s %8s\n", "File", "Sample_ID", "Elapsed", "Genes"))
  cat(strrep("-", 60), "\n")

  # Read first file to learn gene universe, then pre-allocate matrix.
  # This avoids the O(n^2) cost of sequential pairwise merges.
  rsemfile1 <- file.path(rsem_assay_info[1, directory_column], rsem_assay_info[1, file_column])
  t0 <- proc.time()[["elapsed"]]
  first <- utils::read.csv2(rsemfile1, header=T, stringsAsFactors=F, check.names=F, sep=seperator, ...)
  gene_ids <- first[["gene_id"]]
  mat <- matrix(NA_real_, nrow=length(gene_ids), ncol=n,
                dimnames=list(gene_ids, rsem_assay_info[[sample_id_column]]))
  mat[, 1] <- as.numeric(first[[measurement]])
  cat(sprintf("%-5d %-35s %7.1fs %8d\n", 1L, rsem_assay_info[1, sample_id_column],
              proc.time()[["elapsed"]] - t0, length(gene_ids)))

  for (i in seq(2L, n)) {
    rsemfile <- file.path(rsem_assay_info[i, directory_column], rsem_assay_info[i, file_column])
    t0 <- proc.time()[["elapsed"]]
    expr <- utils::read.csv2(rsemfile, header=T, stringsAsFactors=F, check.names=F, sep=seperator, ...)
    vals <- as.numeric(expr[[measurement]])
    if (!identical(expr[["gene_id"]], gene_ids)) vals <- vals[match(gene_ids, expr[["gene_id"]])]
    mat[, i] <- vals
    cat(sprintf("%-5d %-35s %7.1fs %8d\n", i, rsem_assay_info[i, sample_id_column],
                proc.time()[["elapsed"]] - t0, nrow(expr)))
  }

  expressions <- data.frame(gene_id=gene_ids, mat, check.names=F, stringsAsFactors=F)
  expressions[["Gene_Symbol"]] <- ens2symbol$Gene_Symbol[match(expressions[["gene_id"]], ens2symbol$Gene_ID)]
  expressions <- expressions[expressions[["Gene_Symbol"]] %in% protein_coding_info[["Gene_name"]], ]
  expressions <- expressions[, c("Gene_Symbol", rsem_assay_info[[sample_id_column]])]
  expressions <- expressions[!is.na(expressions[["Gene_Symbol"]]), ]
  expressions <- expressions[!duplicated(expressions[["Gene_Symbol"]]), ]
  expressions <- set_column_as_rownames(expressions, "Gene_Symbol")
  cat(sprintf("Done. %d protein-coding genes × %d samples.\n", nrow(expressions), ncol(expressions)))
  return(expressions)
}


#' readFusion
#'
#' @param fusion_assay_info data.frame. rsem assay information.
#' @param sample_id_column character. column for sample id.
#' @param directory_pattern character. pattern for directory columns.
#' @param file_pattern character. patternfor file column.
#' @param seperator character. separator used for reading files.
#' @param ... list. extra parameters passed to read.table
#'
#' @return data.frame. gene fusion dataframe.
#' @export
#'

readFusion<-function(fusion_assay_info,sample_id_column="Sample_ID",directory_pattern="Remote_caller_Directory",file_pattern="caller_File",seperator="\t",...){
  #  columns<-colnames(fusion_assay_info)[-1]
  directory_pattern<-gsub("caller","[a-zA-Z0-9]+?",directory_pattern)
  file_pattern<-gsub("caller",".*",file_pattern)
  directory_columns<-colnames(fusion_assay_info)[gsub(directory_pattern,"",colnames(fusion_assay_info),ignore.case = T,perl=T)==""]
  file_columns<-colnames(fusion_assay_info)[grepl(file_pattern,colnames(fusion_assay_info),ignore.case = T,perl = T)]
  algorithms<-unique(c(unlist(regmatches(directory_columns,gregexpr("(?<=_).+(?=_)",directory_columns,perl=T))),unlist(regmatches(file_columns,gregexpr(".+(?=_)",file_columns,perl=T)))))

  #  algorithms<-unique(gsub("(remote_)|(_Directory)|(_File)","",columns,perl=T,ignore.case = T))
  fusions_<-list()
  for(algorithm in algorithms){
    directory_column<-directory_columns[grepl(algorithm,directory_columns)]
    file_column<-file_columns[grepl(algorithm,file_columns)]
    fusions<-lapply(1:nrow(fusion_assay_info),function(i){
      cat(fusion_assay_info[i,sample_id_column]);
      cat("\n");
      cat("1.\t");
      cat(algorithm);
      cat("\n");
      if(any(is.na(c(fusion_assay_info[[directory_column]][i],fusion_assay_info[[file_column]][i])))){return(NULL)}
      fusion<-utils::read.csv(file.path(fusion_assay_info[[directory_column]][i],fusion_assay_info[[file_column]][i]),header=T,stringsAsFactors=F,check.names=F,sep=seperator,...);
      if(nrow(fusion)!=0){
        fusion<-data.frame(Sample_ID=fusion_assay_info[i,sample_id_column],Fusion_Method=algorithm,fusion);
      }
    })
    fusions_<-c(fusions_,fusions)
  }
  fusions_<-do.call(rbind,fusions_)
  fusions_[["Fusion_Method"]]<-toupper(fusions_[["Fusion_Method"]])
  return(fusions_)
}
