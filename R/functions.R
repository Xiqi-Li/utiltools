
#' is.empty.data.frame
#'
#' tell whether it is a empty dataframe.
#'
#' @param df data.frame.
#'
#' @return logic. TRUE or FALSE.
#'

is.empty.data.frame<-function(df){
  return (nrow(df)==0)
}


#' getmode
#'
#' get mode number
#'
#' @param v numeric. a numeric vector
#'
#' @return numeric. a mode numer from the numeric vector.
#' @export
#'

getmode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}

#' chisq_dist
#'
#' calculate chisq distance
#'
#' @param df data.frame.
#'
#' @return matrix. chisq distance.
#' @export
#'

chisq_dist<-function(df){
  statistics<-apply(df,2,function(col_1){apply(df,2,function(col_2){p<-stats::chisq.test(col_1,col_2,correct = T);return(p$statistic)})})
  return(stats::as.dist(statistics))
}

#' removeoutlier
#'
#' @param data numeric.a numeric vector
#'
#' @return numeric. a numeric vector with outlier removed
#' @export
#'

removeoutlier<-function(data){
  quartiles<-stats::quantile(data,probs=c(0.25,0.75),na.rm=T)
  IQR<-stats::IQR(data)
  Lower <- quartiles[1] - 1.5*IQR
  Upper <- quartiles[2] + 1.5*IQR
  data_wo_outlier <- subset(data, data > Lower & data < Upper)
  return(data_wo_outlier)
}

#' set_column_as_rownames
#'
#' set columns as rowname
#'
#' @param df data.frame. target data.frame
#' @param columns characters. columns need to combine and set as rowname
#'
#' @return data.frame. data.frame removed specified columns how ever with them as rowname
#' @export
#'

set_column_as_rownames<-function(df,columns){
  if(length(columns)>1){
    rn=apply(df[,columns],1,function(row){paste(row,collapse = "_")})
  } else {
    rn=df[,columns]
  }
  target_df<-df[,-match(columns,colnames(df)),drop=F]
  rownames(target_df)<-rn
  return(target_df)
}
#' discrete_quantile
#'
#' discrete quantile normalization of data
#'
#' @param counts matrix.A matrix representing count data.
#' @param sample_info data.frame. A data frame containing information about samples. The column "Sample_ID" should match the column names of the counts matrix.
#' @param class_factors character. A character vector specifying the factors for grouping samples. If there’s more than one factor, they are concatenated with underscores.
#' @param batch_factors character.A character vector specifying the factors for batch grouping. Similar to class_factors, if there’s more than one factor, they are concatenated with underscores.
#'
#' @return data.frame. normalized data.frame
#' @export
#'

discrete_quantile<-function(counts,sample_info,class_factors,batch_factors){
  assertthat::are_equal(colnames(counts),sample_info[["Sample_ID"]])
  if(length(batch_factors)>1){
    batchfactors<-apply(sample_info[,batch_factors],1,function(row){paste(row,collapse = "_")})
  } else {
    batchfactors=sample_info[,batch_factors]
  }
  if(length(class_factors)>1){
    classfactors<-apply(sample_info[,class_factors],1,function(row){paste(row,collapse = "_")})
  } else {
    classfactors<-sample_info[,class_factors]
  }
  groups=paste(classfactors,batch_factors,sep="_")

  results<-lapply(unique(groups),function(group){sub_counts<-counts[,groups==group];return(limma::normalizeQuantiles(sub_counts))})
  results<-do.call(cbind,results)
  results<-results[,colnames(counts)]
  return(results)
}

#' align_df
#'
#' align data.frame according to referred data.frame
#'
#' @param aligned_df data.frame. data.frame need to be aligned
#' @param aligned_name character. based on what from aligned data.frame alignment was conducted.
#' @param keep_names character. what columns will be kept.
#' @param refered_df data.frame. data.frame used for template of alignment
#' @param refered_name character. based on what from referred data.frame alignment was conducted.
#'
#' @return data.frame. aligned data.frame
#' @export
#'

align_df<-function(aligned_df,aligned_name,keep_names=NULL,refered_df,refered_name){
  if(refered_name=="rownames"){
    refered_=rownames(refered_df)
  } else  if(refered_name=="colnames"){
    refered_=colnames(refered_df)
  } else{
    refered_=refered_df[[refered_name]]
  }
  stopifnot(length(refered_)==length(unique(refered_)))
  if(aligned_name=='rownames'){
    if(is.numeric(keep_names)){
      keep_df<-aligned_df[keep_names,,drop=F]
      aligned_df<-aligned_df[-keep_names,,drop=F]
    } else if(is.character(keep_names)){
      keep_df<-aligned_df[rownames(aligned_df) %in% keep_names,,drop=F]
      aligned_df<-aligned_df[!rownames(aligned_df) %in% keep_names,,drop=F]
    } else {
      keep_df<-NULL
    }
    aligned_<-rbind(aligned_df[refered_,,drop=F],keep_df)
  } else if(aligned_name=="colnames"){
    if(is.numeric(keep_names)){
      keep_df<-aligned_df[,keep_names,drop=F]
      aligned_df<-aligned_df[,-keep_names,drop=F]
    } else if(is.character(keep_names)){
      keep_df<-aligned_df[,colnames(aligned_df) %in% keep_names,drop=F]
      aligned_df<-aligned_df[,!colnames(aligned_df) %in% keep_names,drop=F]
    } else {
      keep_df<-NULL
    }
    aligned_<-cbind(aligned_df[,refered_],keep_df)
  } else {
    if(is.numeric(keep_names)){
      keep_df<-aligned_df[,keep_names,drop=F]
      aligned_df<-aligned_df[,-keep_names,drop=F]
    } else if(is.character(keep_names)){
      keep_df<-aligned_df[,aligned_df[[aligned_name]] %in% keep_names,drop=F]
      aligned_df<-aligned_df[,!aligned_df[[aligned_name]] %in% keep_names,drop=F]
    } else {
      keep_df<-NULL
    }
    aligned_<-rbind(aligned_df[match(refered_,aligned_df[[aligned_name]]),,drop=F],keep_df)
  }
  return(aligned_)
}

#' column2namedVector
#'
#' convert column as named vector
#'
#' @param df data.frame.
#' @param column character. column need to be convert into named vector ,with rownames as names.
#'
#' @return vector. named vector
#' @export
#'

column2namedVector<-function(df,column){
  vec<-df[[column]]
  names(vec)<-rownames(df)
  return(vec)
}





#' df2granges
#'
#' convert data.frame into genomic ranges
#'
#' @param df data.frame. data in data.frame format
#' @param genome character. genomoe name.
#' @param seqlevelsStyle character. sequencing level style, like "NCBI","UCSC".
#' @param simplified logic. if TRUE, just keep chromosome 1:22,X and Y.
#' @param xy logic. if FALSE, remove X and Y.
#' @param seqnames_col character. column as seqnames.
#' @param start_col character. column as start.
#' @param end_col  character. column as end.
#' @param strand_col  character. column as strand. if NULL, set strand as "*"
#' @param meta_cols  character. columns as meta data.
#'
#' @return granges. a genomic ranges object.
#' @export
#'

df2granges<-function(df,genome=c("hg19","hg38"),seqlevelsStyle=c("NCBI","UCSC"),simplified=TRUE,xy=FALSE,seqnames_col="chromosome",start_col="start",end_col="end",strand_col=NULL,meta_cols=NULL){
  genome=match.arg(genome)
  if(genome=='hg19'){
    txdb<-BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
  } else {
    txdb<-BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
  }
  seqinfo_<-GenomeInfoDb::seqinfo(txdb)
  seqs=GenomeInfoDb::seqlevels(txdb)
  if(simplified){
    seqs=GenomeInfoDb::seqlevels(txdb)[1:24]
    if(!xy){
      seqs=GenomeInfoDb::seqlevels(txdb)[1:22]
    }
    seqinfo_<-seqinfo_[seqs]
  }
  df[[seqnames_col]]<-paste("chr",df[[seqnames_col]],sep="")
  df<-df[df[[seqnames_col]] %in% seqs,]
  if(is.null(strand_col)){
    strand="*"
  } else {
    strand=df[[strand_col]]
  }
  if(is.null(meta_cols)) {
    mcols=NULL
  } else {
    mcols=df[,meta_cols,drop=F]
  }
  granges<-GenomicRanges::GRanges(seqnames=df[[seqnames_col]],ranges=IRanges::IRanges(start=df[[start_col]],end=df[[end_col]]),strand = strand,mcols=mcols,seqinfo=seqinfo_)
  colnames(S4Vectors::mcols(granges))=meta_cols
  return(granges)
}

#' df2grangelist
#'
#' convert data.frame into genomic ranges list
#'
#' @param df data.frame. data in data.frame format
#' @param genome character. genomoe name.
#' @param seqlevelsStyle character. sequencing level style, like "NCBI","UCSC".
#' @param simplified logic. if TRUE, just keep chromosome 1:22,X and Y.
#' @param xy logic. if FALSE, remove X and Y.
#' @param sample_col character. column as sample id.
#' @param seqnames_col character. column as seqnames.
#' @param start_col character. column as start.
#' @param end_col  character. column as end.
#' @param strand_col  character. column as strand. if NULL, set strand as "*"
#' @param meta_cols  character. columns as meta data.
#'
#' @return granges list. a genomic ranges list object.
#' @export
#'

df2grangelist<-function(df,genome=c("hg19","hg38"),seqlevelsStyle=c("NCBI","UCSC"),simplified=TRUE,xy=FALSE,sample_col="sample",seqnames_col="chromosome",start_col="start",end_col="end",strand_col=NULL,meta_cols=NULL){
  genome=match.arg(genome)
  seqlevelsStyle=match.arg(seqlevelsStyle)
  samples<-unique(df[[sample_col]])
  grl<-list()
  grl<-lapply(samples,function(samp){print(samp);sub_df=df[df[[sample_col]]==samp,];
  gr=df2granges(sub_df,genome = genome,seqlevelsStyle = seqlevelsStyle,simplified = simplified,xy=xy,seqnames_col = seqnames_col,start_col = start_col,end_col = end_col,strand_col = strand_col,meta_cols = meta_cols);
  #  gr$REF<-DNAStringSet(mcols(gr)[[meta_cols[1]]],start=1,width=nchar(mcols(gr)[[meta_cols[1]]]));
  #  ALT_l<-lapply(mcols(gr)[[meta_cols[2]]],function(alt){DNAStringSet(x=alt,start=1,width=nchar(alt))});
  #  gr$ALT<-DNAStringSetList(ALT_l);
  return(gr)})
  grl<-GenomicRanges::GRangesList(grl)
  names(grl)<-samples
  return(grl)
}


#' bingranges
#'
#' split granges into bins with defined length(window)
#'
#' @param gr granges. genomic ranges object.
#' @param window numeric. genomic bins length(window)
#'
#' @return granges. binned genomic ranges.
#' @export

bingranges<-function(gr,window=500000){
  seqinfo_<-GenomeInfoDb::seqinfo(gr)
  bingenome<-lapply(1:length(seqinfo_),function(i){chromosome=seqinfo_@seqnames[i];
    start=seq(1,seqinfo_@seqlengths[i],by=window);
    end=start+window-1;
    end[length(end)]=seqinfo_@seqlengths[i];
    return(GenomicRanges::GRanges(seqnames=chromosome,ranges = IRanges::IRanges(start=start,end=end),strand="*",seqinfo = seqinfo_))}
    )
  bingenome<-do.call(c,bingenome)
  default_dict<-list("character"="","logical"=NA,"integer"=0L,"numeric"=0)
  for (col in colnames(S4Vectors::mcols(gr))){
    S4Vectors::mcols(bingenome)[[col]]<-default_dict[[class(S4Vectors::mcols(gr)[[col]])]]
  }
  ind<-GenomicRanges::findOverlaps(bingenome,gr,select="first")
  S4Vectors::mcols(bingenome)[!is.na(ind),]<-S4Vectors::mcols(gr)[ind[!is.na(ind)],]
  return(bingenome)
}
#' gr2linear
#'
#' convert granges into linear data.frame
#'
#' @param gr granges. a greanges object
#' @param genome character. genomoe name.
#' @param seqlevelsStyle character. sequencing level style, like "NCBI","UCSC".
#' @param simplified logic. if TRUE, just keep chromosome 1:22,X and Y.
#' @param xy logic. if FALSE, remove X and Y.
#'
#' @return data.frame. a linear ordered data.frame.
#' @export
#'

gr2linear<-function(gr,genome=c("hg19",'hg38'),seqlevelsStyle=c("NCBI","UCSC"),simplified=T,xy=F){
  genome_=match.arg(genome)
  seqlevelsStyle_=match.arg(seqlevelsStyle)
  if((!is.null(gr)) & (!any(is.na(GenomeInfoDb::seqlengths(gr))))){
    seqinfo_=GenomeInfoDb::seqinfo(gr)
  } else {
    if(genome=='hg19'){
      txdb<-TxDb.Hsapiens.UCSC.hg19.knownGene::TxDb.Hsapiens.UCSC.hg19.knownGene
    } else {
      txdb<-TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    }
    GenomeInfoDb::seqlevelsStyle(txdb)<-seqlevelsStyle
    seqinfo_<-GenomeInfoDb::seqinfo(txdb)
    seqs=GenomeInfoDb::seqlevels(txdb)
    if(simplified){
      seqs=GenomeInfoDb::seqlevels(txdb)[1:24]
      if(!xy){
        seqs=GenomeInfoDb::seqlevels(txdb)[1:22]
      }
      seqinfo_<-seqinfo_[seqs]
    }
  }
  linear_genome<-as.data.frame(seqinfo_)[,"seqlengths",drop=F]
  linear_genome$End<-cumsum(as.numeric(linear_genome$seqlengths))
  linear_genome$Start<-c(1,linear_genome[["End"]][-nrow(linear_genome)]+1)
  linear_genome<-linear_genome[,c("Start","End")]

  linear_df<-cbind(data.frame(Chromosome=GenomeInfoDb::seqnames(gr),Start=BiocGenerics::start(gr),End=BiocGenerics::end(gr)),S4Vectors::mcols(gr))
  linear_df$Start<-linear_df$Start+linear_genome$Start[match(linear_df$Chromosome,rownames(linear_genome))]-1
  linear_df$End<-linear_df$End+linear_genome$Start[match(linear_df$Chromosome,rownames(linear_genome))]-1
  return(linear_df)
}

#' filter_assay_info
#'
#' filter assay information that is not listed in sample information.
#'
#' @param assay_info data.frame. assay information, column "Sample_ID" is required.
#' @param sample_info data.frame. sample information, column "Sample_ID" is required.
#'
#' @return data.frame. filtered assay information.
#'

filter_assay_info<-function(assay_info,sample_info){
  return(assay_info[assay_info$Sample_ID %in% sample_info$Sample_ID,])
}


#' format_infotable
#'
#' format information table
#'
#' @param infotable data.frame. information table.
#' @param nchar_ABBV numeric. words with length less than(or equal to) will be regared as abbreviation
#' @param feature_dictionary character. a named character, use to transform old column names into new column names.
#' @param convert_terms logic. tell whether to convert terms in character/factor columns
#' @param column_content_operation list. use column name as list name, containing word_format("original","camel","upper","lower") and word_connector("None",others)
#' @param check_rownames logic. tell whether transform row names.
#'
#' @return data.frame. formatted infomation table.
#' @export
#'

format_infotable<-function(infotable,nchar_ABBV=5,feature_dictionary=NULL,convert_terms=F,column_content_operation=list(),check_rownames=F){
  # no duplicate column names were allowed
  # check and format column names
  # trim starting and ending blank
  # squeeze multiple continuous blank into one inside of a word
  # only letters, digits and _ are allowed
  # column names should be in Camel ways if those are already abbv (less than nchar_ABBV and upper letter)
  column_names<-colnames(infotable)
  if(!is.null(feature_dictionary)){
    column_names[column_names %in% feature_dictionary[["Other_Term"]]]<-feature_dictionary[["Official_Term"]][match(column_names[column_names %in% feature_dictionary[["Other_Term"]]],feature_dictionary[["Other_Term"]])]
  }
  column_name_dict<-data.frame(original_column_name=column_names,squeezed_column_name=toupper(gsub("[^A-Za-z0-9]","",column_names,perl = T)))
  if(any(duplicated(column_name_dict[["squeezed_column_name"]]))){
    message("duplicated columns detected!")
    duplicated_squeeze_column_names=names(table(column_name_dict[["squeezed_column_name"]])[table(column_name_dict[["squeezed_column_name"]])>1])
    for(duplicated_squeeze_column_name in duplicated_squeeze_column_names){
      cat("Columns:",paste(paste(column_name_dict[["original_column_name"]][which(column_name_dict[["squeezed_column_name"]]==duplicated_squeeze_column_name)],collapse=", ")," ---may be same columns!\n\n",sep=""))
    }
    cat("Please verify the column title!\n")
    stop()
  }

  column_names<-gsub("[^A-Za-z0-9]"," ",column_names,perl = T)
  column_names<-stringr::str_trim(column_names)
  column_names<-gsub(" +","_",column_names)
  column_names<-sapply(column_names,function(column_name){
    if(grepl("_",column_name)){
      words<-unlist(stringr::str_split(column_name,"_"))
      words<-ifelse(nchar(words)<=nchar_ABBV & useful::upper.case(words),words,snakecase::to_upper_camel_case(words))
      paste(words,collapse = "_")
    } else{
      if(nchar(column_name)<=nchar_ABBV){
        ifelse(useful::upper.case(column_name),column_name,snakecase::to_upper_camel_case(column_name))
      } else{
        snakecase::to_upper_camel_case(column_name)
      }
    }
  })
  colnames(infotable)<-column_names
  #check character, factor column
  character_factor_column_names<-column_names[sapply(infotable,class) %in% c("character","factor")]
  for(col in character_factor_column_names){
    column_contents<-infotable[[col]]
    column_content_dict<-data.frame(original_column_contents=column_contents,squeezed_column_contents=toupper(gsub("[^A-Za-z0-9]","",column_contents,perl = T)))
    column_content_table<-table(column_content_dict[["original_column_contents"]],column_content_dict[["squeezed_column_contents"]])
    if(any(colSums(column_content_table!=0)>1)){
      cat("Column ",col," may have wrong labels.\n")
      for(j in (1:ncol(column_content_table))[colSums(column_content_table!=0)>1]){
        wrong_labels<-names(column_content_table[,j][column_content_table[,j]!=0])
        cat(paste(wrong_labels,collapse=", ")," may be same but wrongly labeled.\n")
        base_label<-names(which.max(column_content_table[,j][column_content_table[,j]!=0]))
        if(convert_terms){
          cat("convert terms",paste(setdiff(wrong_labels,base_label),collapse=', '), "into ", base_label,".\n")
          for(other_label in setdiff(wrong_labels,base_label)){column_contents[column_contents==other_label]<-base_label}
        }
      }
    }
    infotable[[col]]<-column_contents

    if(col %in% names(column_content_operation)){
      connector=ifelse(column_content_operation[[col]][2]=="None","_",column_content_operation[[col]][2])
      word_format=column_content_operation[[col]][1]
      transform_word<-c("original"=as.character,"camel"=snakecase::to_upper_camel_case,"upper"=toupper,"lower"=tolower)
      column_contents<-gsub("[^A-Za-z0-9]"," ",column_contents,perl = T)
      column_contents<-stringr::str_trim(column_contents)
      column_contents<-gsub(" +",connector,column_contents)
      column_contents[!is.na(column_contents)]<-sapply(column_contents[!is.na(column_contents)],function(column_content){
        if(grepl(connector,column_content)){
          words<-unlist(stringr::str_split(column_content,connector))
          words<-transform_word[[word_format]](words)
          paste(words,collapse = connector)
        } else{
          transform_word[[word_format]](column_content)
        }
      })
      infotable[[col]]<-column_contents
    }

  }


  # check row names
  if(check_rownames){
    row_names<-rownames(infotable)
    row_name_dict<-data.frame(original_row_name=row_names,squeezed_row_name=toupper(gsub("[^A-Za-z0-9]","",row_names,perl = T)))
    if(any(duplicated(row_name_dict[["squeezed_row_name"]]))){
      message("duplicated columns detected!")
      duplicated_squeeze_row_names=names(table(row_name_dict[["squeezed_row_name"]])[table(row_name_dict[["squeezed_row_name"]])>1])
      for(duplicated_squeeze_row_name in duplicated_squeeze_row_names){
        cat("Columns:",paste(paste(row_name_dict[["original_row_name"]][which(row_name_dict[["squeezed_row_name"]]==duplicated_squeeze_row_name)],collapse=", ")," ---may be same columns!\n",sep=""))
      }
    }

    row_names<-gsub("[^A-Za-z0-9]"," ",row_names,perl = T)
    row_names<-stringr::str_trim(row_names)
    row_names<-gsub(" +","_",row_names)
    row_names<-sapply(row_names,function(row_name){
      if(grepl("_",row_name)){
        words<-unlist(stringr::str_split(row_name,"_"))
        words<-ifelse(nchar(words)<=nchar_ABBV & useful::upper.case(words),words,snakecase::to_upper_camel_case(words))
        paste(words,collapse = "_")
      } else{
        if(nchar(row_name)<=nchar_ABBV){
          ifelse(useful::upper.case(row_name),row_name,snakecase::to_upper_camel_case(row_name))
        } else{
          snakecase::to_upper_camel_case(row_name)
        }
      }
    })
    rownames(infotable)<-row_names
  }

  return(infotable)
}

#' extract_paired_sample_info
#'
#' extract paired samples information
#'
#' @param sample_info data.frame. sample information.
#' @param assay_col character. column for assay type.
#' @param patient_id_col character. column for patient id.
#' @param sample_id_col character. column for sample id.
#' @param timepoint_col character. column for timepoint.
#' @param timepoint_terms character. paired terms required from timepoint column.
#' @param compact logic. if TRUE, only samples contain all assay were recruited.
#'
#' @return data.frame. paired sample information.
#'

extract_paired_sample_info<-function(sample_info,assay_col="Assay",patient_id_col="Patient_ID",sample_id_col="Sample_ID",timepoint_col="Timepoint",timepoint_terms=c("Baseline","TP2"),compact=F){
  sample_info<-sample_info[sample_info[[timepoint_col]] %in% timepoint_terms,]
  paired_samples<-NULL
  paired_patients<-NULL
  for(assay in unique(sample_info[[assay_col]])){
    assay_sample_info<-sample_info[sample_info[[assay_col]]==assay,]
    assay_sample_info_<-data.frame(Patient_ID=assay_sample_info[[patient_id_col]],Sample_ID=assay_sample_info[[sample_id_col]],Timepoint=assay_sample_info[[timepoint_col]])
    assay_sample_info_w<-tidyr::pivot_wider(assay_sample_info_,id_cols="Patient_ID",names_from = "Timepoint",values_from = "Sample_ID",values_fill = NA,values_fn = function(l){paste(l, collapse=";")})
    if(any(rowSums(!is.na(assay_sample_info_w[,-1]))==2)){
      assay_sample_info_w<-assay_sample_info_w[rowSums(!is.na(assay_sample_info_w[,-1]))==2,]
      assay_paired_samples<-unname(unlist(assay_sample_info_w[,timepoint_terms]))
      assay_paired_patients<-unique(assay_sample_info_w[[patient_id_col]])
      paired_samples<-c(paired_samples,assay_paired_samples)
      paired_patients<-c(paired_patients,assay_paired_patients)
    }
  }
  paired_sample_info<-sample_info[sample_info[[sample_id_col]] %in% paired_samples,]
  if(compact){
    paired_patients<-names(table(paired_patients)==length(unique(sample_info[[assay_col]])))
  } else {
    paired_patients<-unique(paired_patients)
  }

  return(paired_sample_info[paired_sample_info[[patient_id_col]] %in% paired_patients,])
}

#' read_info
#' read infomation table
#' @param origin_dir character. original directory.
#' @param origin_info_file character. original file.
#' @param origin_sep character. seperator used for read origin information file.
#' @param destination_dir character. destination directory.
#' @param destination_info_file character. destination file.
#' @param destination_sep character. seperator used for read destination information file.
#' @param ... list. parameters passed to format_infotable.
#'
#' @return data.frame. infomation table.
#' @export
#'

read_info<-function(origin_dir,origin_info_file,origin_sep,destination_dir,destination_info_file,destination_sep,...){
  if(!dir.exists(destination_dir)){
    message("No destination directory exists!\n")
    message(paste(destination_dir," will be created!",sep=""))
    dir.create(destination_dir,recursive = T)
  }
  if(!file.exists(file.path(destination_dir,destination_info_file))){
    if(missing(origin_sep)){
      if(endsWith(origin_info_file,".csv")){
        origin_info<-read.csv(file.path(origin_dir,origin_info_file),header=T,stringsAsFactors = F,check.names = F)
      } else{
        origin_info<-read.table(file.path(origin_dir,origin_info_file),sep=origin_sep,header = T,stringsAsFactors = F,check.names = F)
      }
    } else{
      if(endsWith(origin_info_file,".csv")){
        origin_info<-read.csv(file.path(origin_dir,origin_info_file),header=T,sep=origin_sep,stringsAsFactors = F,check.names = F)
      } else{
        origin_info<-read.table(file.path(origin_dir,origin_info_file),sep=origin_sep,header = T,stringsAsFactors = F,check.names = F)
      }
    }

    origin_info<-format_infotable(infotable = origin_info,...)
    if(missing(destination_sep)){
      write.csv(origin_info,file = file.path(destination_dir,destination_info_file),row.names = F,quote = F)
    } else {
      write.table(origin_info,file = file.path(destination_dir,destination_info_file),sep=destination_sep,row.names = F,quote = F)
    }
    destination_info<-origin_info
  } else {
    if(missing(destination_sep)){
      if(endsWith(destination_info_file,".csv")){
        destination_info<-read.csv(file.path(destination_dir,destination_info_file),header=T,stringsAsFactors = F,check.names = F)
      } else {
        destination_info<-read.table(file.path(destination_dir,destination_info_file),header=T,stringsAsFactors = F,sep=destination_sep,check.names = F)
      }
    } else{
      if(endsWith(destination_info_file,".csv")){
        destination_info<-read.csv(file.path(destination_dir,destination_info_file),header=T,sep=destination_sep,stringsAsFactors = F,check.names = F)
      } else {
        destination_info<-read.table(file.path(destination_dir,destination_info_file),header=T,stringsAsFactors = F,sep=destination_sep,check.names = F)
      }
    }
  }
  return(destination_info)
}



#' uni_cox
#' univariate cox test
#' @param time numeric. survival time.
#' @param status nmeric. survival status
#' @param covariate numeric. covariate assay vector.
#' @param returnvalue character. value will be returned, like pvalue , coefficient, or both.
#'
#' @return matrix.
#' @export
#'

uni_cox<-function(time,status,covariate,returnvalue=c("pvalue","coef","both")){
  #run univariate cox model, and return p value , coefficient(log of hazard ratio),or both
  if(is.null(returnvalue)){
    returnvalue="pvalue"} else{
      returnvalue<-match.arg(returnvalue)
    }
  fit<-survival::coxph(survival::Surv(time,status)~covariate)
  if(returnvalue=="pvalue"){
    values=summary(fit)$logtest["pvalue"]
  } else  if(returnvalue=="coef"){
    values=summary(fit)$coefficients[1,"coef"]
  } else{
    values=c(summary(fit)$coefficients[1,"coef"],summary(fit)$logtest["pvalue"])
    names(values)=c("coef",'pvalue')
  }
  return(values)
}

#' cal_riskscore
#' calculate risk score for each sample
#' @param selected_betas numeric. selected beta coefficient values.
#' @param covariates matrix. covariate assay matrix.
#'
#' @return numeric. risk score.
#' @export
#'
cal_riskscore<-function(selected_betas,covariates){
  #riskscore=sum(beta(gene)*(x(gene)-mean(x(gene))))
  selected_covariates<-covariates[names(selected_betas),]
  risk_scores<-colSums((selected_covariates-apply(selected_covariates,1,mean))*selected_betas)
  return(risk_scores)
}

#' survivalSignatures
#' extract assay signatures correlated with survival using glmnet
#' @param time numeric. survival time.
#' @param status nmeric. survival status
#' @param covariates matrix. covariate assay matrix.
#' @param uni_ret character. keep coefficient or pvalue from unicox test.
#' @param beta_filter numeric. beta coefficient filter.
#' @param uni_cox_pvalue_cutoff numeric. pvalue cutoff from unicox test.
#' @param uni_cox_coef_cutoff numeric. coefficient cutoff from unicox test.
#' @param glmnet_alpha numeric. alpha parameter passed to glmnet
#' @param scale logic. whether to scale covariates before glmnet
#'
#' @return list. contains unicox test result, selected beta value, selected covariates, ROC, opotimal cut based on ROC, and heatmap
#' @export
#'
survivalSignatures<-function(time,status,covariates,uni_ret="pvalue",beta_filter=0,uni_cox_pvalue_cutoff =0.1,uni_cox_coef_cutoff=0,glmnet_alpha = 0,scale=T){
  #firstly, using univariate cox model to get significant genes list
  uni_cox_results_<-apply(covariates,1,function(row){uni_cox(time=time,status=status,covariate=row,returnvalue = uni_ret)})
  uni_cox_results<-as.data.frame(matrix(uni_cox_results_,nrow=nrow(covariates),byrow=T))
  rownames(uni_cox_results)<-rownames(covariates)
  if(uni_ret=="both"){
    coln_uni_cox_results<-c("coef","pvalue")
  } else{
    coln_uni_cox_results<-uni_ret
  }
  colnames(uni_cox_results)<-coln_uni_cox_results

  if("pvalue" %in% colnames(uni_cox_results)){
    uni_cox_results<-uni_cox_results[uni_cox_results[,"pvalue"]<=uni_cox_pvalue_cutoff,,drop=F]
  }
  if("coef" %in% colnames(uni_cox_results)){
    uni_cox_results<-uni_cox_results[abs(uni_cox_results[,"coef"])>uni_cox_coef_cutoff,,drop=F]
  }

  # using lasso cox model and get signature genes whose beta is not 0
  sub_covariates<-t(covariates[rownames(uni_cox_results),])
  survival_mat<-as.matrix(data.frame(time=time,status=status))
  fit<-glmnet::cv.glmnet(x=sub_covariates,y=survival_mat,family="cox",alpha=glmnet_alpha)
  betas<-stats::coef(fit,s="lambda.min")[,1]
  selected_betas<-betas[abs(betas)>beta_filter]
  names(selected_betas)<-names(betas)[abs(betas)>beta_filter]

  #using signature genes and risk score was calulated riskscore=sum(beta(gene)*(x(gene)-mean(x(gene)))),see paper:Gene-Expression Signature Predicts Postoperative Recurrence in Stage I Non-Small Cell Lung Cancer Patients
  selected_covariates<-covariates[names(selected_betas),]
  risk_scores<-colSums((selected_covariates-apply(selected_covariates,1,mean))*selected_betas)

  #using time dependent roc curve and determine the optimal cutpoint, see paper:Time-dependent ROC curve analysis in medical research: current methods and applications
  #for optimal cutpoint of single roc,see package cutpointr
  #for time dependent roc, the general optimal cutpoint is the value which get greatest total sum of sensitivity and specificity across all times
  require(survival)
  roc<-timeROC::timeROC(T=time,delta = status,marker=risk_scores,cause=1,weighting = "marginal",times=quantile(time,seq(0.1,0.9,0.1)),iid=TRUE)

  sen_and_spe<-roc$TP+(1-roc$FP)
  optimal_cut<-c(sort(unique(risk_scores)),Inf)[which.max(rowSums(sen_and_spe))]

  #heatmap
  risk_order<-order(risk_scores)
  beta_order<-order(selected_betas)
  top_anno<-ComplexHeatmap::HeatmapAnnotation(status=status[risk_order],time=anno_barplot(time[risk_order]),riskscore=anno_barplot(risk_scores[risk_order]))
  right_anno<-rowAnnotation(beta=anno_barplot(selected_betas[beta_order]))
  if(scale){
    heatmap_data<-t(scale(t(selected_covariates[beta_order,risk_order])))
  } else{
    heatmap_data<-selected_covariates[beta_order,risk_order]
  }

  h_map<-ComplexHeatmap::Heatmap(heatmap_data,name="expression",cluster_rows = F,cluster_columns = F,top_annotation = top_anno,right_annotation = right_anno)
  return(list(uni_cox_results=uni_cox_results_,selected_betas=selected_betas,selected_covariates=selected_covariates,risk_scores=risk_scores,roc=roc,optimal_cut=optimal_cut,heatmap=h_map))
}



#' predictGroup
#' predict group for each unknown sample
#' @param sample_feature data.frame. sample assay features
#' @param group1_features data.frame. group1 sample assay features
#' @param group2_features  data.frame. group2 sample assay features
#' @param sample_groups character. groups of known samples.
#' @param dist_method character. distance method.
#' @param aggregate_method character. how to aggregate the distances.
#' @param permutation logic. permutate or not?
#' @param resample_size numeric. resampling size for each permutation.
#' @param repeats numeric. repeat number for permutation
#'
#' @return list. contain predicted groups and corresponding pvalue.
#' @export
#'

predictGroup<-function(sample_feature,group1_features,group2_features,sample_groups=c("Group1","Group2"),dist_method="euclidean",aggregate_method="average",permutation=F,resample_size=0.8,repeats=100){
  cat("make sure predicted sample is not in the group1 nor the group2!\n\n")
  cat("make sure all data normalized at same scale!\n\n")
  groups=c()
  if(!permutation) {
    dist1<- dist(rbind(sample_feature,t(group1_features)),method = dist_method)
    dist1_<-switch (aggregate_method,"average"=mean(dist1[1:ncol(group1_features)]),"max"=max(dist1[1:ncol(group1_features)]),"min"=min(dist1[1:ncol(group1_features)]))
    dist2<- dist(rbind(sample_feature,t(group2_features)),method = dist_method)
    dist2_<-switch (aggregate_method,"average"=mean(dist2[1:ncol(group2_features)]),"max"=max(dist2[1:ncol(group2_features)]),"min"=min(dist2[1:ncol(group2_features)]))
    if(dist1_>=dist2_){
      groups<-c(groups,"Group2")
    }  else {
      groups<-c(groups,"Group1")
    }
    return(groups)
  } else {
    for(i in 1:repeats){
      n_sample<-min(round(ncol(group1_features)*resample_size,0),round(ncol(group2_features)*resample_size,0))
      if(ncol(group1_features)<=3){
        group1_features_<-group1_features
      } else {
        group1_features_<-group1_features[,sample(1:ncol(group1_features),n_sample,replace = T)]
      }
      if(ncol(group2_features)<=3){
        group2_features_<-group2_features
      } else {
        group2_features_<-group2_features[,sample(1:ncol(group2_features),n_sample,replace = T)]
      }
      dist1<- dist(rbind(sample_feature,t(group1_features_)),method = dist_method)
      dist1_<-switch (aggregate_method,"average"=mean(dist1[1:ncol(group1_features_)]),"max"=max(dist1[1:ncol(group1_features_)]),"min"=min(dist1[1:ncol(group1_features_)]))
      dist2<- dist(rbind(sample_feature,t(group2_features_)),method = dist_method)
      dist2_<-switch (aggregate_method,"average"=mean(dist2[1:ncol(group2_features_)]),"max"=max(dist2[1:ncol(group2_features_)]),"min"=min(dist2[1:ncol(group2_features_)]))
      if(dist1_>=dist2_){
        groups<-c(groups,sample_groups[2])
      }  else {
        groups<-c(groups,sample_groups[1])
      }
    }
    group=names(table(groups))[which.max(table(groups))]
    p=binom.test(x=table(groups)[group],n=repeats,p=0.5)$p.value
    return(list(Group=group,pval=unname(p)))
  }
}

#' read_foundry_datasets
#' read datasets from foundry
#' @param foundry.hostname character. http for foundry webseite
#' @param foundry.token character. token used for downloading dataset from foundry. create at https://foundry.mdanderson.edu/workspace/settings/tokens
#' @param rid character. dataset id.
#' @param aliases.yml character.  yml file contain RID information of datasets
#'
#' @return list. list of datasets
#' @export
#'
read_foundry_datasets<-function(foundry.hostname="foundry.mdanderson.edu",foundry.token,rid,aliases.yml="~/.foundry/aliases.yml"){
  stopifnot("token missing!"=!missing(foundry.token))
  options(foundry.hostname = foundry.hostname,foundry.token = foundry.token)

  if(!dir.exists("~/.foundry")){
    dir.create("~/.foundry",recursive = T)
    file.create("~/.foundry/aliases.yml")
  }

  if(!missing(rid)){
    content=paste("foundry_data:\n    rid: ",rid,sep="")
    cat(content,file="~/.foundry/aliases.yml")
  } else {
    if(!file.exists("~/.foundry/aliases.yml")){
      file.copy(aliases.yml,"~/.foundry/aliases.yml")
    }
  }

  aliases<-yaml::read_yaml("~/.foundry/aliases.yml")
  datasets<-lapply(names(aliases), function(aliase){
    df<-as.data.frame(foundry::datasets.read_table(aliase))
    df
  })
  names(datasets)<-names(aliases)
  return(datasets)
}


#' svmsurvivalSignatures
#' extract assay signatures correlated with survival using svm
#' @param time numeric. survival time.
#' @param status nmeric. survival status
#' @param covariates matrix. covariate assay matrix.
#' @param survival_cat character. survival category.
#' @param uni_ret character. keep coefficient or pvalue from unicox test.
#' @param uni_cox_pvalue_cutoff numeric. pvalue cutoff from unicox test.
#' @param uni_cox_coef_cutoff numeric. coefficient cutoff from unicox test.
#' @param alphas numeric. alpha parameter passed to cv.sparseSVM
#' @param scale logic. whether to scale covariates for heatmap
#' @param ... list. extra parameters passed to cv.sparseSVM
#'
#' @return list. contains unicox test result, selected beta value, selected covariates, ROC, opotimal cut based on ROC, and heatmap
#' @export
#'
svmsurvivalSignatures<-function(time,status,covariates,survival_cat,uni_ret="pvalue",uni_cox_pvalue_cutoff =0.1,uni_cox_coef_cutoff=0,alphas,scale=T,...){
  #firstly, using univariate cox model to get significant genes list

  uni_cox_results_<-apply(covariates,1,function(row){uni_cox(time=time,status=status,covariate=row,returnvalue = uni_ret)})
  uni_cox_results<-as.data.frame(matrix(uni_cox_results_,nrow=nrow(covariates),byrow=T))
  rownames(uni_cox_results)<-rownames(covariates)
  if(uni_ret=="both"){
    coln_uni_cox_results<-c("coef","pvalue")
  } else{
    coln_uni_cox_results<-uni_ret
  }
  colnames(uni_cox_results)<-coln_uni_cox_results

  if("pvalue" %in% colnames(uni_cox_results)){
    uni_cox_results<-uni_cox_results[uni_cox_results[,"pvalue"]<=uni_cox_pvalue_cutoff,,drop=F]
  }
  if("coef" %in% colnames(uni_cox_results)){
    uni_cox_results<-uni_cox_results[abs(uni_cox_results[,"coef"])>uni_cox_coef_cutoff,,drop=F]
  }

  # using lasso cox model and get signature genes whose beta is not 0
  sub_covariates<-t(covariates[rownames(uni_cox_results),])
  assertthat::are_equal(nrow(sub_covariates),length(survival_cat))
  cv.fits<-lapply(alphas,function(alpha){
    cv.fit <- sparseSVM::cv.sparseSVM(sub_covariates, survival_cat, alpha=alpha,...)
    return(cv.fit)
  })
  best.fit<-cv.fits[[which.min(apply(sapply(cv.fits, function(cv.fit){c(min(cv.fit$cve),min(cv.fit0$cvse))}),2,prod))]]
  selected_coef<-coef(best.fit)[coef(best.fit)!=0][-1]
  selected_covariates<-t(covariates[names(selected_coef),])

  survival_df<-data.frame(time=time,status=status,selected_covariates)
  cox_res<-survival::coxph(as.formula(paste("Surv(time,status)~",paste(colnames(selected_covariates),collapse = "+"),sep="")),data=survival_df)
  selected_betas<-cox_res$coefficients
  #using signature genes and risk score was calulated riskscore=sum(beta(gene)*(x(gene)-mean(x(gene)))),see paper:Gene-Expression Signature Predicts Postoperative Recurrence in Stage I Non-Small Cell Lung Cancer Patients
  selected_covariates<-covariates[names(selected_betas),]
  risk_scores<-colSums((selected_covariates-apply(selected_covariates,1,mean))*selected_betas)

  #using time dependent roc curve and determine the optimal cutpoint, see paper:Time-dependent ROC curve analysis in medical research: current methods and applications
  #for optimal cutpoint of single roc,see package cutpointr
  #for time dependent roc, the general optimal cutpoint is the value which get greatest total sum of sensitivity and specificity across all times
  require(survival)
  roc<-timeROC::timeROC(T=time,delta = status,marker=risk_scores,cause=1,weighting = "marginal",times=quantile(time,seq(0.1,0.9,0.1)),iid=TRUE)

  sen_and_spe<-roc$TP+(1-roc$FP)
  optimal_cut<-c(sort(unique(risk_scores)),Inf)[which.max(rowSums(sen_and_spe))]

  #heatmap
  risk_order<-order(risk_scores)
  beta_order<-order(selected_betas)
  top_anno<-ComplexHeatmap::HeatmapAnnotation(time=ComplexHeatmap::anno_barplot(time[risk_order],gp=grid::gpar(col=ifelse(status[risk_order]==1,"red","blue"))),riskscore=ComplexHeatmap::anno_barplot(risk_scores[risk_order]))
  right_anno<-ComplexHeatmap::rowAnnotation(beta=ComplexHeatmap::anno_barplot(selected_betas[beta_order]))
  if(scale){
    heatmap_data<-t(scale(t(selected_covariates[beta_order,risk_order])))
  } else{
    heatmap_data<-selected_covariates[beta_order,risk_order]
  }

  h_map<-ComplexHeatmap::Heatmap(heatmap_data,name="expression",cluster_rows = F,cluster_columns = F,top_annotation = top_anno,right_annotation = right_anno)
  return(list(uni_cox_results=uni_cox_results_,selected_betas=selected_betas,selected_covariates=selected_covariates,risk_scores=risk_scores,roc=roc,optimal_cut=optimal_cut,heatmap=h_map))
}



#' title_case_smart
#'
#' Convert a character vector to title case with smart rules:
#' \itemize{
#'   \item Underscores, dots, and whitespace runs (controlled by \code{sep_pattern})
#'     are treated as word boundaries and replaced with spaces before casing.
#'   \item Small/function words ("and", "of", "the", etc.) are kept lowercase
#'     unless they are the first or last word.
#'   \item Hyphenated tokens are title-cased part by part
#'     (e.g. "soft-tissue" -> "Soft-Tissue").
#'   \item Tokens containing two or more consecutive uppercase letters in the
#'     \emph{input} are treated as acronyms and returned unchanged
#'     (e.g. "TNF", "irRECIST", "CAR-T").
#'   \item A leading numeric prefix followed by a separator is stripped
#'     (e.g. "1_cohort_name" -> "Cohort Name").
#'   \item NA and blank strings pass through unchanged.
#' }
#'
#' @param x character vector.
#' @param sep_pattern character. Regex treated as a word-boundary separator.
#'   Default \code{"[_. ]+"} handles underscores, dots, and whitespace runs.
#' @param small_words character vector of function words kept lowercase mid-string.
#'
#' @return character vector the same length as \code{x}.
#' @export
title_case_smart <- function(
    x,
    sep_pattern = "[_. ]+",
    small_words = c(
      "a", "an", "and", "as", "at", "but", "by", "for", "in", "nor", "of",
      "on", "or", "per", "so", "the", "to", "via", "with"
    )
) {
  x[is.na(x)] <- NA_character_
  vapply(x, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return(s)

    # Strip leading numeric prefix ("1_" / "01 " etc.)
    s <- sub("^[0-9]+[_. -]+", "", s)

    # Collapse separator runs to single space
    s <- gsub(sep_pattern, " ", s)
    s <- trimws(s)

    tokens <- strsplit(s, " ", fixed = TRUE)[[1L]]
    tokens <- tokens[nzchar(tokens)]
    if (length(tokens) == 0L) return(s)

    orig <- tokens  # preserved for acronym detection

    # Base title-case
    tc <- tools::toTitleCase(tolower(tokens))

    # Title-case each side of a hyphen independently
    tc <- vapply(seq_along(tc), function(i) {
      tok <- tc[i]
      if (grepl("-", tok, fixed = TRUE)) {
        parts <- strsplit(tok, "-", fixed = TRUE)[[1L]]
        paste(tools::toTitleCase(tolower(parts)), collapse = "-")
      } else {
        tok
      }
    }, character(1L))

    # Small-words rule: lowercase when neither first nor last
    n <- length(tc)
    for (i in seq_len(n)) {
      if (tolower(tc[i]) %in% small_words && i != 1L && i != n)
        tc[i] <- tolower(tc[i])
    }

    # Acronym preservation: if the original token had 2+ consecutive uppercase
    # letters, restore it verbatim (TNF, irRECIST, CAR-T, etc.)
    for (i in seq_len(n)) {
      if (grepl("[A-Z]{2,}", orig[i]))
        tc[i] <- orig[i]
    }

    paste(tc, collapse = " ")
  }, character(1L))
}

#' col_label
#'
#' Convert a programmatic column name to a human-readable display label.
#' Replaces underscores and dots with spaces then applies \code{title_case_smart}.
#' Useful for deriving axis titles or legend names from column name arguments.
#'
#' @examples
#' col_label("best_response_by_irRECIST")  # "Best Response by irRECIST"
#' col_label("tumor_category")             # "Tumor Category"
#' col_label("OS_days")                    # "OS Days"
#'
#' @param x character vector of column names.
#' @param ... additional arguments forwarded to \code{title_case_smart}.
#' @return character vector of display labels.
#' @export
col_label <- function(x, ...) {
  title_case_smart(gsub("[_.]+", " ", as.character(x)), ...)
}
