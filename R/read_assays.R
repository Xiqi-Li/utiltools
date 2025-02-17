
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
  cat("reading snp files...\n")
  cat("-----------------------------------------------------------------------------------------\n")
  total_snps<-utils::read.csv2(file.path(snp_assay_info[1,directory_column],snp_assay_info[1,file_column]),sep=seperator,header=T,stringsAsFactors = F,check.names = F)
  total_snps<-data.frame(Sample_ID=rep(snp_assay_info[1,sample_id_column],nrow(total_snps)),total_snps)
  total_snps<-total_snps[FALSE,]
  for (i in 1:nrow(snp_assay_info)){
    cat("Read raw snps for ",snp_assay_info[i,sample_id_column],".\n")
    snpfile<-file.path(snp_assay_info[i,directory_column],snp_assay_info[i,file_column])
    cat(i," : ",snpfile,"\n\n")
    snps<-utils::read.csv2(snpfile,sep=seperator,header=T,stringsAsFactors = F,check.names = F,...)
    snps<-data.frame(Sample_ID=rep(snp_assay_info[i,sample_id_column],nrow(snps)),snps)
    if(!all(colnames(total_snps)==colnames(snps))){
      warning("Differrent columns found in different snp files!")
      cat("\n")
      cat("common column names gona be used!\n")
      common_columns<-intersect(colnames(snps),colnames(total_snps))
      total_snps<-rbind(total_snps[,common_columns],snps[common_columns])
    } else {
      total_snps<-rbind(total_snps,snps)
    }
  }
  total_snps$type="SNP"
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
  cat("reading indel files...\n")
  cat("-----------------------------------------------------------------------------------------\n")
  total_indels<-utils::read.csv2(file.path(indel_assay_info[1,directory_column],indel_assay_info[1,file_column]),sep=seperator,header=T,stringsAsFactors = F,check.names = F)
  total_indels<-data.frame(Sample_ID=rep(indel_assay_info[1,sample_id_column],nrow(total_indels)),total_indels)
  total_indels<-total_indels[FALSE,]

  for (i in 1:nrow(indel_assay_info)){
    cat("Read raw indels for ",indel_assay_info[i,sample_id_column],".\n")
    indelfile<-file.path(indel_assay_info[i,directory_column],indel_assay_info[i,file_column])
    cat(i," : ",indelfile,"\n\n")
    indels<-utils::read.csv2(indelfile,sep=seperator,header=T,stringsAsFactors = F,check.names = F,...)
    indels<-data.frame(Sample_ID=rep(indel_assay_info[i,sample_id_column],nrow(indels)),indels)
    if(!all(colnames(total_indels)==colnames(indels))){
      warning("Differrent columns found in different indel files!")
      cat("\n")
      cat("common column names gona be used!\n")
      common_columns<-intersect(colnames(indels),colnames(total_indels))
      total_indels<-rbind(total_indels[,common_columns],indels[common_columns])
    } else {
      total_indels<-rbind(total_indels,indels)
    }
  }
  total_indels$type=ifelse(total_indels$type=="I","INS",ifelse(total_indels$type=="D","DEL",total_indels$type))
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
  segments<-lapply(1:nrow(copynumber_assay_info),function(i){
    segListfile<-file.path(copynumber_assay_info[i,directory_column],copynumber_assay_info[i,file_column]);
    segment<-utils::read.csv2(segListfile,header=T,stringsAsFactors = F,check.names = F,sep=seperator,...);
    if(file_column=="SegList_File"){
      colnames(segment)<-c("Sample_ID","chromosome", "start", "end", "probes", "segmean");
      segment$segmean<-as.numeric(segment$segmean)
      segment[["Sample_ID"]]=copynumber_assay_info[i,sample_id_column];
    }
    if(file_column=="SegLog2_File"){
      colnames(segment)<-c("chromosome", "start", "end","width", "ref_probes","tumor_probes", "log2ratio");
      segment$log2ratio<-as.numeric(segment$log2ratio)
      segment<-data.frame(Sample_ID=copynumber_assay_info[i,sample_id_column],segment)
    }
    return(segment)
  })
  segments<-do.call(rbind,segments)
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
  purities<-lapply(1:nrow(purity_assay_info),function(i){
    sample_id=purity_assay_info[i,sample_id_column]
    test_alternative_solutions<-utils::read.table(file.path(purity_assay_info[i,directory_column],purity_assay_info[i,file_column]),sep=seperator,header=T,stringsAsFactors = F,check.names = F,...)
    purity=test_alternative_solutions[1,c("cellularity","ploidy"),drop=F]
    purity=data.frame(Sample_ID=sample_id,cellularity=purity[["cellularity"]],ploidy=purity[["ploidy"]])
  })
  purities<-do.call(rbind,purities)
  return(purities)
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
  expressions<-lapply(1:nrow(rsem_assay_info),function(i){
    rsemfile<-file.path(rsem_assay_info[i,directory_column],rsem_assay_info[i,file_column]);
    expression<-utils::read.csv2(rsemfile,header=T,stringsAsFactors = F,check.names = F,sep=seperator,...);
    expression<-data.frame(gene_id=expression[["gene_id"]],measurement=as.numeric(expression[[measurement]]))
    colnames(expression)<-c("gene_id",rsem_assay_info[i,sample_id_column])
    return(expression)
  })
  #browser()
  expressions<-purrr::reduce(expressions,merge,by="gene_id")
  expressions<-expressions[,c("gene_id",rsem_assay_info$Sample_ID)]
  expressions[["Gene_Symbol"]]<-ens2symbol$Gene_Symbol[match(expressions[["gene_id"]],ens2symbol$Gene_ID)]
  expressions<-expressions[expressions[["Gene_Symbol"]] %in% protein_coding_info[["Gene_name"]],]
  expressions<-expressions[,c("Gene_Symbol",rsem_assay_info$Sample_ID)]
  expressions<-expressions[!is.na(expressions[["Gene_Symbol"]]),]
  expressions<-expressions[!duplicated(expressions[["Gene_Symbol"]]),]
  expressions<-set_column_as_rownames(expressions,"Gene_Symbol")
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
