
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
    boundaries<-as.data.frame(GenVisR::cytoGeno %>% dplyr::filter(genome=="hg19") %>% dplyr::group_by(chromosome=chrom) %>% dplyr::summarise(start=min(chromStart),end=max(chromEnd),pq_split=max(chromEnd[grepl("p",name)])))
    boundaries$chromosome<-factor(gsub("chr","",boundaries$chromosome),levels=c(as.character(1:22),"X","Y"))
    boundaries<-boundaries[order(boundaries$chromosome),]
    boundaries$name<-paste("chr",boundaries$chromosome,sep="")
  }
  if(level=="arm"){
    boundaries<-as.data.frame(GenVisR::cytoGeno %>% dplyr::filter(genome=="hg19") %>% dplyr::group_by(chromosome=chrom,arm=substring(name,1,1)) %>% dplyr::summarise(start=min(chromStart),end=max(chromEnd)))
    boundaries$chromosome<-factor(gsub("chr","",boundaries$chromosome),levels=c(as.character(1:22),"X","Y"))
    boundaries<-boundaries[order(boundaries$chromosome),]
    boundaries$name=paste(paste("chr",boundaries$chromosome,sep=""),boundaries$arm,sep=":")
  }
  if(level=="cytoband"){
    boundaries<-as.data.frame(GenVisR::cytoGeno %>% dplyr::filter(genome=="hg19") %>% dplyr::group_by(chromosome=chrom,cytoband=gsub("\\..*","",name)) %>% dplyr::summarise(start=min(chromStart),end=max(chromEnd)))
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
  segments<-segments[!is.na(segments[[sample_id_column]]),]
  #browser()

  res<-NULL
  for(sample in unique(segments[[sample_id_column]])){
    segment=segments[segments[[sample_id_column]]==sample,]
    for(seq_id in boundaries$name){
      sub_boundary<-boundaries[boundaries$name==seq_id,]
      sub_segment<-segment[((as.character(segment$chromosome)==as.character(sub_boundary$chromosome)) & (!segment$start.pos<sub_boundary$start) & (!segment$start.pos>sub_boundary$end)),]
      sub_segment<-sub_segment[!is.na(sub_segment$Sample_ID),]
      if(nrow(sub_segment)==0){
        Wm<-1
        WM<-1

      } else {
        sub_segment[nrow(sub_segment),"end"]<-min(sub_boundary$end,sub_segment[nrow(sub_segment),"end"],na.rm = T)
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
#' @param n_genes_per_sample_cluster numeric. number of genes per cluster (Mclust) in a sample
#'
#' @return data.frame. annotated snps for canopy.
#' @export
#'
get_snps_for_canopy<-function(snp_assay_info,sample_id_column="Sample_ID",directory_column=c("Remote_Directory","Direcotry"),file_column="File",snps,gene_locs,cancer_genes,driver_genes,literated_oncogenes,n_genes_per_sample_cluster=3){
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

  snps<-snps[snps$func.knowngene=="exonic",]

  snp_gene_statistics<-snps %>% dplyr::group_by(gene) %>% dplyr::summarise(sample_freq=dplyr::n_distinct(Sample_ID),mean_tumor_f=mean(tumor_f,na.rm=T))
  snp_gene_statistics$is_cancergene<-snp_gene_statistics$gene %in% cancer_genes
  snp_gene_statistics$is_drivergene<-snp_gene_statistics$gene %in% driver_genes
  snp_gene_statistics$is_cancerdrivergene<-snp_gene_statistics$gene %in% driver_genes & snp_gene_statistics$gene %in% cancer_genes
  snp_gene_statistics$is_pmoncogene<-snp_gene_statistics$gene %in% literated_oncogenes

#browser()
  selected_canopy_genes<-c()
  for(sample in unique(snps$Sample_ID)){
    print(sample)
    sample_canopy_genes<-c()
    sample_snps<-snps[snps$Sample_ID==sample,]
    sample_snps<-merge(sample_snps,snp_gene_statistics,by="gene")
    if(nrow(sample_snps)<3){
      sample_snps$tumor_f_clusters<-1
    } else{
      sample_snps$tumor_f_clusters<-mclust::Mclust(sample_snps$tumor_f)$classification
    }
    sample_snps<-sample_snps %>% dplyr::group_by(tumor_f_clusters) %>% dplyr::mutate(cluster_dist=abs(tumor_f-mean(tumor_f,na.rm=T)))
    for(cluster in unique(sample_snps$tumor_f_clusters)){
      cluster_sample_canopy_genes<-c()
      cluster_sample_snps<-sample_snps[sample_snps$tumor_f_clusters==cluster,]
      cluster_sample_snps<-cluster_sample_snps[order(cluster_sample_snps$cluster_dist,decreasing = F),]
      cluster_sample_canopy_genes<-c(cluster_sample_canopy_genes,cluster_sample_snps$gene[cluster_sample_snps$is_pmoncogene])
      cluster_sample_canopy_genes<-unique(c(cluster_sample_canopy_genes,cluster_sample_snps$gene[cluster_sample_snps$is_cancerdrivergene]))

      if(length(cluster_sample_canopy_genes)<n_genes_per_sample_cluster){
        cluster_sample_canopy_genes<-unique(c(cluster_sample_canopy_genes,cluster_sample_snps$gene[(cluster_sample_snps$is_drivergene |  cluster_sample_snps$is_cancergene) & cluster_sample_snps$sample_freq>=2][1:(n_genes_per_sample_cluster-length(cluster_sample_canopy_genes))]))
      }
      if(length(cluster_sample_canopy_genes)<n_genes_per_sample_cluster){
        cluster_sample_canopy_genes<-unique(c(cluster_sample_canopy_genes,cluster_sample_snps$gene[1:(n_genes_per_sample_cluster-length(cluster_sample_canopy_genes))]))
      }
      sample_canopy_genes<-unique(c(sample_canopy_genes,cluster_sample_canopy_genes))
    }
    print(stats::na.omit(sample_canopy_genes))
    selected_canopy_genes<-na.omit(unique(c(selected_canopy_genes,sample_canopy_genes)))
  }
  snps<-snps[snps$gene %in% selected_canopy_genes,]

  snps$gene<-gsub(";.*","",snps$gene)
  snps<-snps[snps$func.knowngene=="exonic" & snps$exonicfunc.knowngene!="synonymous SNV",]
  snps<-snps[!duplicated(paste(snps$Sample_ID,snps$gene,sep=":")),]
  snps<-data.frame(Sample_ID=snps$Sample_ID,gene_id=snps$gene,chrom=snps$chrom,pos=snps$start,mutant_count=snps$t_alt_count,total_count=snps$t_ref_count+snps$t_alt_count)

  #return(snps)
  mutant_counts<-tidyr::pivot_wider(snps,id_cols = "gene_id",names_from = "Sample_ID",values_from = "mutant_count",values_fill = 0)
  mutant_counts<-set_column_as_rownames(as.data.frame(mutant_counts),"gene_id")
  mutant_counts<-mutant_counts[,samples]
  mutant_counts<-mutant_counts[rownames(mutant_counts) %in% gene_locs$Gene_Name,]
  #if(!missing(cancer_genes)){
  #  mutant_counts<-mutant_counts[rownames(mutant_counts) %in% cancer_genes,]
  #}
  #if(!missing(driver_genes)){
  #  mutant_counts<-mutant_counts[rownames(mutant_counts) %in% driver_genes,]
  #}
  #mutant_counts<-mutant_counts[rowSums(mutant_counts!=0)>=2,] #remove nonoverlapping mutation among samples
  total_counts<-tidyr::pivot_wider(snps,id_cols = "gene_id",names_from = "Sample_ID",values_from = "total_count",values_fill = NA)
  total_counts<-set_column_as_rownames(as.data.frame(total_counts),"gene_id")
  total_counts<-total_counts[rownames(mutant_counts),samples]
  total_counts<-round(zoo::na.aggregate(total_counts),0)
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
  #browser()
  assertthat::are_equal(colnames(WM),colnames(mutant_counts))
  gene_locs<-gene_locs[match(rownames(mutant_counts),gene_locs$Gene_Name),]
  if(level=="chromosome"){
    gene_locs[["seq_id"]]<-paste("chr",gene_locs$Chromosome,sep="")
  }
  if(level=="arm"){
    gene_locs[["seq_id"]]<-paste("chr",gsub("(?<=[pq]).*","",gene_locs$Cytoband,perl=T),sep="")
  }
  if(level=="cytoband"){
    gene_locs[["seq_id"]]<-paste("chr",gene_locs$Cytoband,sep="")
  }
  assertthat::are_equal(sort(unique(gene_locs[["seq_id"]])),sort(rownames(WM)))
  gene_locs[["is_present"]]<-1
  SNA_CNA_table<-as.data.frame(tidyr::pivot_wider(gene_locs,id_cols = "Gene_Name",names_from = "seq_id",values_from = "is_present",values_fill = 0))
  SNA_CNA_table<-set_column_as_rownames(as.data.frame(SNA_CNA_table),"Gene_Name")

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

#' plotcanopytree
#' plot canopy derived tree
#'
#' @param tree phylo or list. a canopy derived phylo tree.
#' @param selected_samples character. select samples to be shown in the plot.
#' @param pdf logic. save plot in a pdf file.
#' @param pdf.name character. pdf file path.
#' @param txt logic. whether a txt file should be generated with information on mutations along the tree branches.
#' @param txt.name character. name of txt to be generated, has to be provided if txt is to be generated.
#' @param  plot_sna=F logic. whether to plot mutation.
#' @param sna_term_width numeric. term width for mutation term.
#' @param plot_cna logic. whether to plot copynumber.
#' @param cna_term_width numeric. term width for copynumber term.
#' @param height numeric. plot height.
#' @param width numeric. plot width.
#'
#' @return NULL.
#' @export
#'
plotcanopytree<-function (canopy_tree, selected_samples,pdf = NULL, pdf.name = NULL, txt = NULL, txt.name = NULL,plot_sna=F,sna_term_width=20,plot_cna=F,cna_term_width=20,height=15,width=15)
{
  if(class(canopy_tree)!="phylo"){
    tree<-canopy_tree$output.tree
  } else {
    tree<-output.tree
    plot_sna=F
    plot_cna=F
  }
  if(plot_sna){
    driver_sna_genes<-rownames(tree$sna)
    driver_sna<-data.frame(Hugo_Symbol=driver_sna_genes,canopy_tree$R[driver_sna_genes,,drop=F],check.names = F)
    driver_sna<-driver_sna %>% tidyr::pivot_longer(cols=-1,names_to = "Sample_ID",values_to = "Alt_Count") %>% dplyr::filter(Alt_Count!=0) %>% dplyr::group_by(Sample_ID) %>% dplyr::summarise(SNV=paste(Hugo_Symbol,collapse = ";")) %>% dplyr::right_join(data.frame(Sample_ID=colnames(tree$P)))
    driver_sna<-driver_sna[match(colnames(tree$P),driver_sna$Sample_ID),]
    driver_sna$SNV[is.na(driver_sna$SNV)]<-" "
    driver_sna$SNV<-sapply(driver_sna$SNV,function(snv){sprintf(paste("%-",sna_term_width*2-nchar(snv),"s",sep=""),stringr::str_trunc(snv,sna_term_width))})
  }
  if(plot_cna){
    driver_cna<-tree$cna
    WM<-data.frame(arm=rownames(driver_cna),canopy_tree$WM[gsub("_.*","",rownames(driver_cna)),,drop=F],check.names=F)
    WM<-WM %>% tidyr::pivot_longer(cols=!arm,names_to = "Sample_ID",values_to = "WM")
    Wm<-data.frame(arm=rownames(driver_cna),canopy_tree$Wm[gsub("_.*","",rownames(driver_cna)),,drop=F],check.names=F)
    Wm<-Wm %>% tidyr::pivot_longer(cols=!arm,names_to = "Sample_ID",values_to = "Wm",names_repair = "minimal")
    driver_cna<-merge(WM,Wm,by=c("Sample_ID","arm"),all=T)
    driver_cna$cna_event<-with(driver_cna,ifelse(WM+Wm<1.4 & abs(WM/Wm)>5,paste(arm,"del",sep="_"),
                                                 ifelse(WM+Wm>2.3 & abs(WM/Wm)>1.5 & abs(WM/Wm)<5,paste(arm,"dup",sep="_"),
                                                        ifelse((WM>1.5 | Wm<0.5) & abs(WM/Wm)>3,paste(arm,"LOH",sep="_"),"Neutral"))))
    driver_cna<-driver_cna[driver_cna$cna_event!="Neutral",]
    driver_cna <- driver_cna %>% group_by(Sample_ID) %>% summarize(CNV=paste(cna_event,collapse = ";")) %>% dplyr::right_join(data.frame(Sample_ID=colnames(tree$P)))
    driver_cna<-driver_cna[match(colnames(tree$P),driver_cna$Sample_ID),]
    driver_cna$CNV[is.na(driver_cna$CNV)]<-" "
    driver_cna$CNV<-sprintf(paste("%-",cna_term_width,"s",sep=""),stringr::str_trunc(driver_cna$CNV,cna_term_width))
  }


  if (is.null(pdf)) {
    pdf = FALSE
  }
  if (is.null(txt)) {
    txt = FALSE
  }
  if (pdf & is.null(pdf.name)) {
    stop("pdf.name has to be provided if pdf = TRUE!")
  }
  if (txt & is.null(txt.name)) {
    stop("txt.name has to be provided if txt = TRUE")
  }
  if (!is.null(pdf.name)) {
    pdf.split = strsplit(pdf.name, "\\.")[[1]]
    if (length(pdf.split) < 2 | pdf.split[2] != "pdf") {
      stop("pdf.name has to end with .pdf!")
    }
  }
  if (pdf) {
    pdf(file = pdf.name, height = height, width = width)
  }
  nf <- layout(matrix(c(1, 2, 3), 3, 1, byrow = TRUE),widths=c(2,1), heights = c(1.2, 2, 1), respect = TRUE)
  par(mar = c(1, 2, 1, 10))
  K = ncol(tree$Z)
  plot(tree, label.offset = 0.5, type = "cladogram", direction = "d", show.tip.label = FALSE)
  ape::nodelabels()
  ape::tiplabels()
  snaedge = rep(NA, nrow(tree$sna))
  for (k in 1:nrow(tree$sna)) {
    snaedge[k] = intersect(which(tree$edge[, 1] == tree$sna[k,
                                                            2]), which(tree$edge[, 2] == tree$sna[k, 3]))
  }
  if (!is.null(tree$cna)) {
    cnaedge = rep(NA, nrow(tree$cna))
    for (k in 1:nrow(tree$cna)) {
      cnaedge[k] = intersect(which(tree$edge[, 1] == tree$cna[k,
                                                              2]), which(tree$edge[, 2] == tree$cna[k, 3]))
    }
  } else {
    cnaedge = NULL
  }
  edge.label = sort(unique(c(snaedge, cnaedge)))
  ape::edgelabels(paste("mut", 1:length(edge.label), sep = ""),
                  edge.label, frame = "n", col = 2, cex = 1.2)
  #ape::tiplabels("Normal", 1, adj = c(0.2, 1.5), frame = "n", cex = 1.2,
  #              col = 4)
  #ape::tiplabels(paste("Clone", 1:(K - 2), sep = ""), 2:(K - 1),
  #               adj = c(0.5, 1.5), frame = "n", cex = 1.2, col = 4)
  #ape::tiplabels(paste("Clone", (K - 1), sep = ""), K, adj = c(0.8,
  #                                                             1.5), frame = "n", cex = 1.2, col = 4)
  par(mar = c(1, 1, 0.5, 9.5))
  P = tree$P
  if(!missing(selected_samples)){
    P=P[,selected_samples,drop=F]
    driver_sna<-driver_sna[match(selected_samples,driver_sna$Sample_ID),,drop=F]
    driver_cna<-driver_cna[match(selected_samples,driver_cna$Sample_ID),,drop=F]
  }
  driver_snv_cnv<-paste(driver_sna$SNV,driver_cna$CNV)
  breaks<-seq(0,max(P),by=0.01)
  image(1:nrow(P), 1:ncol(P), axes = FALSE, ylab = "", xlab = "",
        P, breaks = breaks, col = circlize::colorRamp2(breaks=c(0,0.1,max(breaks)),colors=c("blue","white","red"))(breaks)[-1])
  axis(2, at = 1:ncol(P), colnames(P), cex.axis = 0.8, las = 1,tick = FALSE)
  axis(4, at = 1:ncol(P), driver_snv_cnv, cex.axis = 1, las = 1,tick = FALSE)
  abline(h = seq(0.5, ncol(P) + 0.5, 1), v = seq(0.5, nrow(P) +
                                                   0.5, 1), col = "grey")
  for (i in 1:nrow(P)) {
    for (j in 1:ncol(P)) {
      txt.temp <- sprintf("%0.3f", P[i, j])
      if (P[i, j] <= 0.05 | P[i, j] >= 0.95) {
        text(i, j, txt.temp, cex = 0.7, col = "white")
      }
      else {
        text(i, j, txt.temp, cex = 0.7)
      }
    }
  }
  sna.name = rownames(tree$sna)
  cna.name = rownames(tree$cna)
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
  txt.output = matrix(nrow = length(edge.label), ncol = 1)
  num_<-0
  for (i in 1:length(edge.label)) {
    y_step=1/2/length(edge.label)
    txt.temp = strwrap(paste("mut", i, ": ", paste(c(sna.name[which(snaedge ==
                                                                      edge.label[i])], cna.name[which(cnaedge == edge.label[i])]),
                                                   collapse = ", "), sep = ""),width=50)
    print(txt.temp)
    if(length(txt.temp)==1){
      text(x = 0, y = 1 - (i+num_-1)*y_step, txt.temp, pos = 4, cex = 1,offset=-1)
    } else {
      for(i_ in 1:length(txt.temp)){
        if(i_!=1){txt.temp[i_]<-paste("          ",txt.temp[i_],sep="")}
        text(x = 0, y = 1 - (i+num_+i_-2)*y_step, txt.temp[i_], pos = 4, cex = 1,offset=-1)
      }
      num_<-num_+i_-1
    }
    txt.output[i, 1] = paste(txt.temp,collapse = " ")
  }
  if (txt) {
    write.table(txt.output, file = txt.name, col.names = FALSE,
                row.names = FALSE, quote = FALSE, sep = "\t")
  }

  if (pdf) {
    dev.off()
  }
  par(mfrow = c(1, 1))
}



#' preparecanopytree
#' combine key snps with copynumber to prepare cohort level evolution tree for tumor intraheterogenous clones
#'
#' @param project_name character. project name.
#' @param output_dir character. output directory.
#' @param snps  data.frame. snp mutations.
#' @param gene_locs data.frame. protein coding gene information.
#' @param cancer_genes character. cancer gene list.
#' @param driver_genes character. driver gene list.
#' @param special_oncogenes character. special cancer gene list, usually from literature.
#' @param segments data.frame. segments.
#' @param level character. annotation level, such as "chromosome","arm","cytoband","gband", consistent with get_WM_and_Wm_for_canopy.
#' @param significant_levels character. significantly change level of segments.
#' @param epsilonM numeric. parameter passed to Canopy::canopy.sample.
#' @param epsilonm numeric. parameter passed to Canopy::canopy.sample.
#' @param K numeric. cluster parameter passed to Canopy::canopy.sample.
#' @param numchain numeric. number of chain, parameter passed to Canopy::canopy.sample.
#' @param burnin numeric. parameter passed to Canopy::canopy.post.
#' @param thin numeric. parameter passed to Canopy::canopy.post.
#' @param pdf logic. whether save as pdf file.
#' @param pdf_name character. pdf file name.
#'
#' @return list. containing tree and mediate outputs.
#' @export
#'
preparecanopytree<-function(project_name,output_dir,snps,gene_locs,cancer_genes=NULL,driver_genes=NULL,special_oncogenes=NULL,segments,level="arm",significant_levels,
                            epsilonM=0.02,epsilonm =0.02,K = 5:10,numchain = 5,burnin=10,thin=5,pdf=TRUE,pdf_name="config_highest_likelihood.pdf"){
  canopy_snps<-get_snps_for_canopy(snps=snps,gene_locs=gene_locs,cancer_genes = cancer_genes,driver_genes = driver_genes,literated_oncogenes = special_oncogenes)
  canopy_snps$mutant_counts<-canopy_snps$mutant_counts[rownames(canopy_snps$mutant_counts)%in% c(cancer_genes,driver_genes,special_oncogenes),]
  canopy_snps$total_counts<-canopy_snps$total_counts[rownames(canopy_snps$mutant_counts),]
  testthat::expect_true(all(colSums(canopy_snps$mutant_counts)>0))
  WM_Wm<-get_WM_and_Wm_for_canopy(segments=segments,level=level)
  assertthat::are_equal(colnames(canopy_snps$mutant_counts),colnames(WM_Wm$WM))
  if(!all(sort(colnames(canopy_snps$mutant_counts))==sort(colnames(WM_Wm$WM)))){
    qualified_samples<-intersect(colnames(canopy_snps$mutant_counts),colnames(WM_Wm$WM))
    canopy_snps$mutant_counts<-canopy_snps$mutant_counts[,qualified_samples]
    canopy_snps$total_counts<-canopy_snps$total_counts[,qualified_samples]
    WM_Wm$WM<-WM_Wm$WM[,qualified_samples]
    WM_Wm$Wm<-WM_Wm$Wm[,qualified_samples]
  }
  assertthat::are_equal(colnames(canopy_snps$mutant_counts),colnames(WM_Wm$WM))
  SNA_CNA<-prepare_SNA_CNA_table(WM=WM_Wm$WM,Wm=WM_Wm$Wm,mutant_counts = canopy_snps$mutant_counts,total_counts = canopy_snps$total_counts,gene_locs=gene_locs,level = level)
  assertthat::are_equal(rownames(canopy_snps$mutant_counts),rownames(SNA_CNA$SNA_CNA_table))
  assertthat::are_equal(rownames(WM_Wm$WM),colnames(SNA_CNA$SNA_CNA_table)[-1])
  R=as.matrix(canopy_snps$mutant_counts)
  X=as.matrix(canopy_snps$total_counts)
  assertthat::are_equal(rownames(R),rownames(X))
  assertthat::are_equal(colnames(R),colnames(X))
  WM=as.matrix(WM_Wm$WM[significant_levels,])
  Wm=as.matrix(WM_Wm$Wm[significant_levels,])
  assertthat::are_equal(rownames(WM),rownames(Wm))
  assertthat::are_equal(colnames(WM),colnames(Wm))
  assertthat::are_equal(colnames(R),colnames(WM))
  Y=as.matrix(SNA_CNA$SNA_CNA_table)[,c("non_cna",significant_levels)]

  sampchain =Canopy::canopy.sample(R = R, X = X, WM = WM, Wm = Wm, epsilonM = epsilonM,
                                   epsilonm = epsilonm, C = NULL, Y = Y, K = K,
                                   numchain = numchain, max.simrun = 10000,
                                   min.simrun = 1000, writeskip = 200,
                                   projectname = project_name, cell.line = FALSE,
                                   plot.likelihood = TRUE)

  bic = Canopy::canopy.BIC(sampchain = sampchain, projectname = project_name, K = K,
                           numchain = numchain, burnin = burnin, thin = thin, pdf = TRUE)
  optK = K[which.max(bic)]
  post = Canopy::canopy.post(sampchain = sampchain, projectname = projectname, K = K,
                             numchain = numchain, burnin = burnin, thin = thin,
                             optK = optK, C = NULL, post.config.cutoff = 0.01)
  config.summary = post[[4]]
  config.i = config.summary[which.max(config.summary[,3]),1]
  cat('Configuration', config.i, 'has the highest posterior likelihood.\n')
  output.tree = Canopy::canopy.output(post, config.i, NULL)

  snp_gene_statistics<-snps %>% filter(Sample_ID %in% qualified_samples,func.knowngene=="exonic") %>% group_by(gene) %>% summarise(sample_freq=n_distinct(Sample_ID),mean_tumor_f=mean(tumor_f))
  snp_gene_statistics$is_cancergene<-snp_gene_statistics$gene %in% cancer_genes
  snp_gene_statistics$is_drivergene<-snp_gene_statistics$gene %in% driver_genes
  snp_gene_statistics$is_cancerdrivergene<-snp_gene_statistics$gene %in% driver_genes & snp_gene_statistics$gene %in% cancer_genes
  snp_gene_statistics$is_oncogene<-snp_gene_statistics$gene %in% special_oncogenes

  sna<-as.data.frame(output.tree$sna)
  sna$edge<-paste(as.character(sna$sna.st.node),as.character(sna$sna.ed.node),sep="_")
  sna<-cbind(sna,snp_gene_statistics[match(rownames(sna),snp_gene_statistics$gene),])
  n_edge_sna<-3
  edges_sna_genes<-c()
  for(edge in unique(sna$edge)){
    edge_sna_genes<-c()
    edge_sna<-sna[sna$edge==edge,]
    edge_sna<-edge_sna[order(edge_sna$sample_freq,decreasing = T),]
    edge_sna_genes<-c(edge_sna_genes,edge_sna$gene[edge_sna$is_pmoncogene])
    edge_sna_genes<-unique(c(edge_sna_genes,edge_sna$gene[edge_sna$is_cancerdrivergene]))

    if(length(edge_sna_genes)<=n_edge_sna){
      edge_sna_genes<-unique(c(edge_sna_genes,edge_sna$gene[(edge_sna$is_drivergene |  edge_sna$is_cancergene) & edge_sna$sample_freq>=2][1:(n_edge_sna-length(edge_sna_genes))]))
    }
    edge_sna_genes<-na.omit(edge_sna_genes)
    edges_sna_genes<-c(edges_sna_genes,edge_sna_genes)
  }

  output.tree$sna<- output.tree$sna[edges_sna_genes,]

  pdf.name = paste(project_name, pdf_name, sep='')
  plotcanopytree(output.tree, pdf = pdf, pdf.name = pdf.name)

  canopy_clone_fraction<-as.data.frame(output.tree$P)
  nontipnodes<-unique(output.tree$edge[,1])
  tipnodes<-setdiff(unique(as.vector(output.tree$edge)),nontipnodes)
  nontipnode_ccf<-lapply(nontipnodes,function(nontipnode){
    subt<-TreeTools::Subtree(TreeTools::Preorder(output.tree),nontipnode)
    subtipnodes<-paste("clone",subt$tip.label,sep="")
    sub_ccf<-colSums(output.tree$P[subtipnodes,])
    return(sub_ccf)
  })
  names(nontipnode_ccf)<-paste("clone",nontipnodes,sep="")
  nontipnode_ccf<-do.call(rbind,nontipnode_ccf)
  nontipnode_ccf<-nontipnode_ccf[rowSums(nontipnode_ccf)!=ncol(nontipnode_ccf),]
  assertthat::are_equal(colnames(canopy_clone_fraction),colnames(nontipnode_ccf))
  canopy_clone_fraction<-rbind(canopy_clone_fraction,nontipnode_ccf)
  write.csv(canopy_clone_fraction,file.path(output_dir,"canopy_clone_fraction.csv"),row.names = T,quote=F)
  output<-list(output.tree=output.tree,sampchain=sampchain,bic=bic,post=post,R=R,X=X,WM=WM,Wm=Wm,Y=Y)
  save(output,file=file.path(output_dir,"canopy_tree.rds"))
  return(output)
}
