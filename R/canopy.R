
#' get_WM_and_Wm_for_canopy
#'
#' prepare WM and Wm for canopy (M:major;m:minor)
#'
#' @param segment_assay_info data.frame. sequenza segment assay information.if no segment provided, read segment according to the provided segment assay information
#' @param sample_id_column character. column for sample id.
#' @param directory_column character.column for directory.
#' @param file_column character. column for segment file.
#' @param  seperator character. seperator used for read segment file.
#' @param segments data.frame. segment data.frame.
#' @param level character. annotation level, such as "chromosome","arm","cytoband","gband"
#'
#' @return list. a list contains WM and Wm.
#' @export
#'
get_WM_and_Wm_for_canopy<-function(segment_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Direcotry"),file_column="File",seperator="\t",segments,level="chromosome"){
  if(level=="chromosome"){
    boundaries<-as.data.frame(cytoGeno %>% dplyr::filter(genome=="hg19") %>% dplyr::group_by(chromosome=chrom) %>% dplyr::summarise(start=min(chromStart),end=max(chromEnd),pq_split=max(chromEnd[grepl("p",name)])))
    boundaries$chromosome<-factor(gsub("chr","",boundaries$chromosome),levels=c(as.character(1:22),"X","Y"))
    boundaries<-boundaries[order(boundaries$chromosome),]
    boundaries$name<-paste("chr",boundaries$chromosome,sep="")
  }
  if(level=="arm"){
    boundaries<-as.data.frame(cytoGeno %>% dplyr::filter(genome=="hg19") %>% dplyr::group_by(chromosome=chrom,arm=substring(name,1,1)) %>% dplyr::summarise(start=min(chromStart),end=max(chromEnd)))
    boundaries$chromosome<-factor(gsub("chr","",boundaries$chromosome),levels=c(as.character(1:22),"X","Y"))
    boundaries<-boundaries[order(boundaries$chromosome),]
    boundaries$name=paste(paste("chr",boundaries$chromosome,sep=""),boundaries$arm,sep=":")
  }
  if(level=="cytoband"){
    boundaries<-as.data.frame(cytoGeno %>% dplyr::filter(genome=="hg19") %>% dplyr::group_by(chromosome=chrom,cytoband=gsub("\\..*","",name)) %>% dplyr::summarise(start=min(chromStart),end=max(chromEnd)))
    boundaries$chromosome<-factor(gsub("chr","",boundaries$chromosome),levels=c(as.character(1:22),"X","Y"))
    boundaries<-boundaries[order(boundaries$chromosome),]
    boundaries$name=paste(paste("chr",boundaries$chromosome,sep=""),boundaries$cytoband,sep=":")
  }
  if(level=="gband"){
    boundaries<-as.data.frame(cytoGeno %>% dplyr::filter(genome=="hg19"))
    boundaries<-boundaries[,1:4]
    colnames(boundaries)<-c("chromosome","start","end","gband")
    boundaries$chromosome<-factor(gsub("chr","",boundaries$chromosome),levels=c(as.character(1:22),"X","Y"))
    boundaries<-boundaries[order(boundaries$chromosome),]
    boundaries$name=paste(paste("chr",boundaries$chromosome,sep=""),boundaries$gband,sep=":")
  }
  if(missing(segments)){
    segments<-lapply(1:nrow(segment_assay_info),function(i){
      sample_id=segment_assay_info[i,sample_id_column]
      segment_file<-file.path(segment_assay_info[i,directory_column],segment_assay_info[i,file_column])
      segment<-read.table(segment_file,header=T,stringsAsFactors = F,sep=seperator,check.names = F)
      segment<-data.frame(Sample_ID=sample_id,segment)
      return(segment)
    })
    segments<-do.call(rbind,segments)
  }
  segments$Wm<-2*segments$Bf*segments$depth.ratio
  segments$WM<-2*segments$depth.ratio-segments$Wm
  segments<-segments[segments$CNt<6,]
  segments<-segments[segments$N.ratio>=100,]
  segments<-segments[(segments$end.pos-segments$start.pos)>5000000,]

  res<-NULL
  for(sample in unique(segments[[sample_id_column]])){
    segment=segments[segments[[sample_id_column]]==sample,]
    for(seq_id in boundaries$name){
      sub_boundary<-boundaries[boundaries$name==seq_id,]
      sub_segment<-segment[((as.character(segment$chromosome)==as.character(sub_boundary$chromosome)) & (!segment$start.pos<sub_boundary$start) & (!segment$start.pos>sub_boundary$end)),]
      if(nrow(sub_segment)==0){
        Wm<-1
        WM<-1

      } else {
        sub_segment[nrow(sub_segment),"end"]<-min(sub_boundary$end,sub_segment[nrow(sub_segment),"end"])
        Wm<-sum(sub_segment$Wm*(sub_segment$end.pos-sub_segment$start.pos))/sum(sub_segment$end.pos-sub_segment$start.pos)
        WM<-sum(sub_segment$WM*(sub_segment$end.pos-sub_segment$start.pos))/sum(sub_segment$end.pos-sub_segment$start.pos)
      }
      res<-rbind(res,data.frame(Sample_ID=sample,seq_id=seq_id,chrom=sub_boundary$chromosome,start=sub_boundary$start,end=sub_boundary$end,WM=WM,Wm=Wm))
    }
  }
  WM<-as.data.frame(tidyr::pivot_wider(res,id_cols = "seq_id",names_from = "Sample_ID",values_from = "WM"))
  WM<-set_column_as_rownames(WM,"seq_id")
  Wm<-as.data.frame(tidyr::pivot_wider(res,id_cols = "seq_id",names_from = "Sample_ID",values_from = "Wm"))
  Wm<-set_column_as_rownames(Wm,"seq_id")
  return(list(WM=WM,Wm=Wm))
}


#' get_snps_for_canopy
#'
#' prepare snp for canopy
#'
#' @param snp_assay_info data.frame. snp assay information. f no snps provided, read snps according to the provided snp assay information
#' @param sample_id_column character. column for sample id.
#' @param directory_column character.column for directory.
#' @param file_column character. column for file.
#' @param snps data.frame. snp data.frame.
#' @param gene_locs data.frame. gene information.
#' @param cancer_genes character. cancer genes vector.
#' @param driver_genes character. driver genes vector.
#'
#' @return data.frame. annotated snps for canopy.
#' @export
#'
get_snps_for_canopy<-function(snp_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Direcotry"),file_column="File",snps,gene_locs,cancer_genes,driver_genes){
  #browser()
  if(missing(snps)){
    samples<-snp_assay_info[[sample_id_column]]
    snps<-lapply(1:nrow(snp_assay_info),function(i){
      sample_id=samples[i]
      snp_file<-file.path(snp_assay_info[i,directory_column],snp_assay_info[i,file_column])
      snp<-read.table(snp_file,header=T,stringsAsFactors = F,check.names = F,sep="\t")
      snp<-data.frame(Sample_ID=sample_id,snp)
      return(snp)
    })
    snps<-do.call(rbind,snps)
  } else {
    samples<-unique(snps[[sample_id_column]])
  }

  snps$gene<-gsub(";.*","",snps$gene)
  snps<-snps[snps$func.knowngene=="exonic" & snps$exonicfunc.knowngene!="synonymous SNV",]
  snps<-snps[!duplicated(paste(snps$Sample_ID,snps$gene,sep=":")),]
  snps<-data.frame(Sample_ID=snps$Sample_ID,gene_id=snps$gene,chrom=snps$chrom,pos=snps$start,mutant_count=snps$t_alt_count,total_count=snps$t_ref_count+snps$t_alt_count)

  #return(snps)
  mutant_counts<-tidyr::pivot_wider(snps,id_cols = "gene_id",names_from = "Sample_ID",values_from = "mutant_count",values_fill = 0)
  mutant_counts<-set_column_as_rownames(as.data.frame(mutant_counts),"gene_id")
  mutant_counts<-mutant_counts[,samples]
  mutant_counts<-mutant_counts[rownames(mutant_counts) %in% gene_locs$Gene_name,]
  mutant_counts<-mutant_counts[rownames(mutant_counts) %in% cancer_genes,]
  mutant_counts<-mutant_counts[rownames(mutant_counts) %in% driver_genes,]
  total_counts<-tidyr::pivot_wider(snps,id_cols = "gene_id",names_from = "Sample_ID",values_from = "total_count",values_fill = 0)
  total_counts<-set_column_as_rownames(as.data.frame(total_counts),"gene_id")
  total_counts<-total_counts[rownames(mutant_counts),samples]
  assertthat::are_equal(rownames(mutant_counts),rownames(total_counts))
  assertthat::are_equal(colnames(mutant_counts),colnames(total_counts))
  return(list(mutant_counts=mutant_counts,total_counts=total_counts))
}

#' prepare_SNA_CNA_table
#'
#' prepare snp and copynumber for canopy
#'
#' @param WM matrix. WM matrix from get_WM_and_Wm_for_canopy
#' @param Wm matrix. Wm matrix from get_WM_and_Wm_for_canopy
#' @param mutant_counts matrix. mutation counts.
#' @param total_counts matrix. total counts.
#' @param gene_locs data.frame. gene information.
#' @param level character. annotation level, such as "chromosome","arm","cytoband","gband", consistent with get_WM_and_Wm_for_canopy.
#'
#' @return list. conatining SNA_CNA_table and CNA_overlapping_table
#' @export
#'
prepare_SNA_CNA_table<-function(WM,Wm,mutant_counts,total_counts,gene_locs,level="chromosome"){
  assertthat::are_equal(colnames(WM),colnames(mutant_counts))
  gene_locs<-gene_locs[match(rownames(mutant_counts),gene_locs$Gene_name),]
  if(level=="chromosome"){
    gene_locs[["seq_id"]]<-paste("chr",gene_locs$chromosome,sep="")
  }
  if(level=="arm"){
    gene_locs[["seq_id"]]<-paste("chr",gsub("(?<=[pq]).*","",gene_locs$band,perl=T),sep="")
  }
  if(level=="cytoband"){
    gene_locs[["seq_id"]]<-paste("chr",gene_locs$band,sep="")
  }
  assertthat::are_equal(sort(unique(gene_locs[["seq_id"]])),sort(rownames(WM)))
  gene_locs[["is_present"]]<-1
  SNA_CNA_table<-as.data.frame(tidyr::pivot_wider(gene_locs,id_cols = "Gene_name",names_from = "seq_id",values_from = "is_present",values_fill = 0))
  SNA_CNA_table<-set_column_as_rownames(as.data.frame(SNA_CNA_table),"Gene_name")

  for(seq_id in setdiff(rownames(WM),colnames(SNA_CNA_table))){
    SNA_CNA_table[[seq_id]]<-0
  }
  SNA_CNA_table<-SNA_CNA_table[,rownames(WM)]
  SNA_CNA_table<-SNA_CNA_table[rownames(mutant_counts),rownames(WM)]
  SNA_CNA_table<-cbind(non_cna=0,SNA_CNA_table)


  CNA_overlapping_table<-matrix(rep(0,(ncol(SNA_CNA_table)-1)^2),nrow=ncol(SNA_CNA_table)-1)
  rownames(CNA_overlapping_table)<-rownames(WM)
  colnames(CNA_overlapping_table)<-rownames(WM)
  return(list(SNA_CNA_table=SNA_CNA_table,CNA_overlapping_table=CNA_overlapping_table))
}


#' canopy_tree
#'
#' Canopy tree analysis
#'
#' @param snps data.frame. snp mutations
#' @param sequenza_segments data.frame. segments from sequenza.
#' @param gene_locs data.frame. gene information.
#' @param cancer_genes character. cancer genes vector.
#' @param driver_genes driver genes vector.
#' @param level character. annotation level, such as "chromosome","arm","cytoband","gband", consistent with get_WM_and_Wm_for_canopy.
#' @param projectname character. project name, use for directoty.
#' @param save_analysis logic. if TRUE,save all output in defined output_dir
#' @param output_dir character. output directory
#'
#' @return list. contains tree and other information.
#' @export
#'
canopy_tree<-function(snps,sequenza_segments,gene_locs,cancer_genes,driver_genes,level="arm",projectname="canopy",save_analysis=F,output_dir){
  canopy_snps<-get_snps_for_canopy(snps=snps,gene_locs=gene_locs,cancer_genes = cancer_genes,driver_genes = driver_genes)
  WM_Wm<-get_WM_and_Wm_for_canopy(segments=sequenza_segments,level=level)
  SNA_CNA<-prepare_SNA_CNA_table(WM=WM_Wm$WM,Wm=WM_Wm$Wm,mutant_counts = canopy_snps$mutant_counts,total_counts = canopy_snps$total_counts,gene_locs=gene_locs,level = "arm")
  assertthat::are_equal(rownames(canopy_snps$mutant_counts),rownames(SNA_CNA$SNA_CNA_table))
  assertthat::are_equal(rownames(WM_Wm$WM),colnames(SNA_CNA$SNA_CNA_table)[-1])
  cur_dir<-getwd()
  if(save_analysis){setwd(output_dir)}
  R=as.matrix(canopy_snps$mutant_counts)
  X=as.matrix(canopy_snps$total_counts)
  WM=as.matrix(WM_Wm$WM)
  Wm=as.matrix(WM_Wm$Wm)
  Y=as.matrix(SNA_CNA$SNA_CNA_table)
  epsilonM=0.02
  epsilonm =0.02
  K = 3:6
  numchain = 10
  sampchain =Canopy::canopy.sample(R = R, X = X, WM = WM, Wm = Wm, epsilonM = epsilonM,
                                   epsilonm = epsilonm, C = NULL, Y = Y, K = K,
                                   numchain = numchain, max.simrun = 100000,
                                   min.simrun = 10000, writeskip = 200,
                                   projectname = projectname, cell.line = FALSE,
                                   plot.likelihood = TRUE)
  burnin=100
  thin=5
  bic = Canopy::canopy.BIC(sampchain = sampchain, projectname = projectname, K = K,
                   numchain = numchain, burnin = burnin, thin = thin, pdf = TRUE)
  optK = K[which.max(bic)]
  post = Canopy::canopy.post(sampchain = sampchain, projectname = projectname, K = K,
                     numchain = numchain, burnin = burnin, thin = thin,
                     optK = optK, C = NULL, post.config.cutoff = 0.01)
  samptreethin = post[[1]]   # list of all post-burnin and thinning trees
  samptreethin.lik = post[[2]]   # likelihoods of trees in samptree
  config = post[[3]]
  config.summary = post[[4]]
  print(config.summary)
  config.i = config.summary[which.max(config.summary[,3]),1]
  cat('Configuration', config.i, 'has the highest posterior likelihood.\n')
  output.tree = Canopy::canopy.output(post, config.i, NULL)
  pdf.name ='_config_highest_likelihood.pdf'
  Canopy::canopy.plottree(output.tree, pdf = TRUE, pdf.name = pdf.name)

  # plot posterior tree with third configuration
  output.tree = Canopy::canopy.output(post, 3, NULL)
  Canopy::canopy.plottree(output.tree, pdf=TRUE, pdf.name = paste(projectname, '_third_config.pdf', sep = ''))
  setwd(cur_dir)
  return(list(output.tree=output.tree,sampchain=sampchain,post=post,R=R,X=X,WM=WM,Wm=Wm,Y=Y))
}

