
#' isar_transform
#'
#' @param segmean numeric. mean of segment (log2)
#' @param purity numeric. tumor purity.
#' @param ploidy numeric. tumor ploidy.
#'
#' @return numeric. isar transformed mean of segment.
#' @export
#'

isar_transform<-function(segmean,purity,ploidy){
  #ref: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3966983/#R75
  # the formula R’(x) = q(x)/τ = R(x)/α − 2(1 − α)/(ατ) is wrong.
  # suggested parameters: noise threshold of 0.3, a broad length cutoff of 0.5 chromosome arms, a confidence level of 95%, and a copy-ratio cap of 1.5
  ratio<-2^segmean
  ratio_=(purity*ploidy*ratio+2*(1-purity)*ratio-2*(1-purity))/(purity*ploidy)
  segmean_<-log2(ratio_)
  segmean_[is.na(segmean_)]<--10 #very low coverage set as -10
  return(segmean_)
}

#' gggenome
#'
#' plot genome segment using ggplot2
#'
#' @param segments data.frame. segment data.frame.
#' @param sample_col character. column for sample id.
#' @param seqnames_col character. column for seqnames.
#' @param start_col character. column for start.
#' @param end_col character. column for end.
#' @param meta_cols character. columns for meta data.
#' @param sample_order character. sample order.
#' @param segments_anno_df data.frame. data used for annotation of segments, usually mutations.
#' @param anno_sample_col character. segemnt annotation column for sample id.
#' @param anno_seqnames_col character. segemnt annotation column for seqnames.
#' @param anno_start_col character.segemnt annotation column for start.
#' @param anno_end_col character. segemnt annotation column for end.
#' @param anno_meta_cols character. segemnt annotation columns for meta data.
#' @param anno_gene_text_size numeric. text size for segemnt annotation gene annotation.
#' @param scores_df data.frame. scores data.frame used for annotation.
#' @param score_seqnames_col character. score column for seqnames.
#' @param score_start_col character.score column for start.
#' @param score_end_col character. score column for end.
#' @param score_meta_cols character. score columns for meta data.
#' @param type_colors character. names character vector, colors for "AMP" and "DEL"
#' @param threshold numeric. threshold used to determine AMP/DEL
#' @param scores_anno_df data.frame. data used for annotation of scores, usually mutations
#' @param score_anno_seqnames_col character. score annotation column for seqnames.
#' @param score_anno_start_col character. score annotation column for start
#' @param score_anno_end_col character. score annotation column for end
#' @param score_anno_meta_cols character. score annotation columns for meta data
#' @param anno_score_text_size numeric. text size for score annotation gene annotation.
#' @param genome character. genome used for sequencing data.
#' @param seqlevelsStyle character. sequencing level style.
#' @param simplified logic. if TRUE, just keep chromosome 1:22,X and Y.
#' @param xy logic. if FALSE, remove X and Y.
#' @param chromosome_colors character. colors used for plot chromosomes.
#'
#' @return ggplot. genome plot
#' @export
#'

gggenome<-function(segments,sample_col="Sample_ID",seqnames_col = "chromosome",start_col = "start",end_col = "end",meta_cols = c("Sample_ID","probes","segmean"),sample_order=NULL,
                   segments_anno_df=NULL,anno_sample_col="Tumor_Sample_Barcode",anno_seqnames_col = "Chromosome",anno_start_col = "Start_position",anno_end_col = "End_position",anno_meta_cols = c("Hugo_Symbol","Variant_Classification","Variant_Type"),anno_gene_text_size=2,
                   scores_df=NULL,score_seqnames_col = "Chromosome",score_start_col = "Start",score_end_col = "End",score_meta_cols = c("Type","neg_log10_q"),type_colors=c("Amp"="red","Del"="blue"),threshold=1,
                   scores_anno_df=NULL,score_anno_seqnames_col = "Chromosome",score_anno_start_col = "Start",score_anno_end_col = "End",score_anno_meta_cols = "Symbol",anno_score_text_size=2,
                   genome=c("hg19","hg38"),seqlevelsStyle=c("NCBI","UCSC"),simplified=T,xy=F,chromosome_colors=c("grey","black")){
  # prepare linear genome data
  #stopifnot(all(seqlengths(scores_gr)==seqlengths(scores_anno_gr)))
  genome_=match.arg(genome)
  seqlevelsStyle_=match.arg(seqlevelsStyle)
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

  linear_genome<-as.data.frame(seqinfo_)[,"seqlengths",drop=F]
  linear_genome$End<-cumsum(as.numeric(linear_genome$seqlengths))
  linear_genome$Start<-c(1,linear_genome[["End"]][-nrow(linear_genome)]+1)
  linear_genome<-linear_genome[,c("Start","End")]
  linear_genome$Mid<-(linear_genome$Start+linear_genome$End)/2
  linear_genome$nudge<-c(-0.5,-0.8)
  linear_genome$fill<-chromosome_colors

  segments_l<-lapply(unique(segments[[sample_col]]),function(samp){
    seg<-segments[segments[[sample_col]]==samp,]
    seg_gr<-df2granges(seg,genome=genome,seqlevelsStyle = seqlevelsStyle,simplified = simplified,xy=xy,seqnames_col = seqnames_col,start_col = start_col,end_col = end_col,meta_cols = meta_cols)
    seg_ldf<-gr2linear(seg_gr)
    return(seg_ldf)
  })
  segments_ldf<-do.call(rbind,segments_l)
  colnames(segments_ldf)[colnames(segments_ldf)=="segmean"]="copynumber"
  if(is.null(sample_order)){
    sample_order=sort(unique(segments_ldf[[sample_col]]),decreasing = T)
  }
  if((!is.factor(segments[[sample_col]])) | (!is.ordered(segments[[sample_col]]))){
    segments[[sample_col]]<-factor(segments[[sample_col]],levels=sort(unique(segments[[sample_col]]),decreasing = T),ordered=T)
  }
  segments_ldf[[sample_col]]<-factor(segments_ldf[[sample_col]],levels=sample_order,ordered = T)
  xmin_=-length(unique(segments_ldf$Sample_ID))/20
  if(!is.null(segments_anno_df)){
    segments_anno_ldf<-lapply(unique(segments_anno_df[[anno_sample_col]]),function(samp){data=segments_anno_df[segments_anno_df[[anno_sample_col]]==samp,];
    gr=df2granges(df=data,genome = genome,seqlevelsStyle = seqlevelsStyle,simplified = simplified,xy=xy,seqnames_col = anno_seqnames_col,start_col = anno_start_col,end_col = anno_end_col,meta_cols = anno_meta_cols);
    ldf<-gr2linear(gr)
    ldf[[anno_sample_col]]<-samp
    return(ldf)})
    segments_anno_ldf<-do.call(rbind,segments_anno_ldf)


    segments_anno_ldf$Sample_ID<-factor(segments_anno_ldf[[anno_sample_col]],levels=sample_order,ordered = T)
    segments_anno_ldf<-as.data.frame(segments_anno_ldf %>% dplyr::group_by(Sample_ID,Hugo_Symbol) %>% dplyr::mutate(hits=dplyr::n()))
    segments_anno_ldf<-segments_anno_ldf[!duplicated(segments_anno_ldf[,c("Sample_ID","Hugo_Symbol")]),]
    segments_anno_ldf[["Variant_Classification"]]<-ifelse(segments_anno_ldf[["hits"]]==1,segments_anno_ldf[["Variant_Classification"]],"Multi_Hits")

    gene_segments_anno_ldf<-as.data.frame(segments_anno_ldf %>% dplyr::group_by(Hugo_Symbol) %>% dplyr::mutate(mut_rate=round(dplyr::n_distinct(Sample_ID)/length(unique(segments_ldf[["Sample_ID"]]))*100)))
    gene_segments_anno_ldf<-gene_segments_anno_ldf[!duplicated(gene_segments_anno_ldf[["Hugo_Symbol"]]),]
    gene_segments_anno_ldf[["Label"]]<-paste(gene_segments_anno_ldf[["Hugo_Symbol"]],paste(as.character(gene_segments_anno_ldf[["mut_rate"]]),"%)",sep=""),sep="(")
    gene_segments_anno_ldf$Sample_ID<-factor(gene_segments_anno_ldf$Sample_ID,levels=sample_order,ordered = T)

    CN_p<-ggplot2::ggplot()+ggplot2::geom_rect(data=segments_ldf,ggplot2::aes(ymin=Start,ymax=End,xmin=as.numeric(Sample_ID)-1,xmax=as.numeric(Sample_ID),fill=copynumber))+
      ggplot2::scale_fill_gradientn(colours = c("blue","#FBFCFE","white","#FEFBFB","red"),values = c(0,0.4,0.5,0.6,1),limits=c(-1.5,1.5),oob=scales::squish)+
      ggplot2::coord_cartesian(ylim=c(max(linear_genome$End),1),xlim=c(xmin_*5,max(as.numeric(segments_ldf[["Sample_ID"]]))+4),clip="on")+
      ggplot2::scale_y_reverse()+
      ggplot2::scale_x_continuous(limits=c(xmin_*5,max(as.numeric(segments_ldf[["Sample_ID"]]))+4),expand=c(0,0))+
      ggplot2::scale_y_continuous(limits=c(1,max(linear_genome$End)),expand=c(0,0))+
      ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=0,xmax=max(as.numeric(segments_ldf[["Sample_ID"]]))),fill=NA,color='black')+
      ggplot2::geom_rect(data=linear_genome,ggplot2::aes(ymin=Start,ymax=End,xmin=xmin_,xmax=-0.1),fill=linear_genome[["fill"]],alpha=0.2)+
      ggplot2::geom_text(data=linear_genome,ggplot2::aes(y=Mid,x=nudge+xmin_-1,label=rownames(linear_genome)))+
      ggplot2::geom_jitter(data=segments_anno_ldf,ggplot2::aes(x=as.numeric(Sample_ID)-0.5,y=Start),position=ggplot2::position_jitter(width=0,height=0.1),color="black",shape=4,size=1)+
      ggrepel::geom_text_repel(data=gene_segments_anno_ldf,ggplot2::aes(y=Start,label=Label),size=anno_gene_text_size,segment.inflect=T,x=ceiling(max(as.numeric(segments_ldf[["Sample_ID"]])))+0.1,xlim=c(ceiling(max(as.numeric(segments_ldf[["Sample_ID"]])))+1,NA),force=0.9,direction = "y",hjust="left",segment.size =0.2,segment.curvature = 0,segment.ncp=3,segment.angle=20,max.iter = 100000,max.overlaps = Inf)+
      ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            panel.background = ggplot2::element_blank(),
            axis.title.x.bottom = ggplot2::element_blank(),
            axis.text.y=ggplot2::element_blank(),
            axis.ticks.y=ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank(),
            axis.text.x=ggplot2::element_blank(),
            axis.ticks.x=ggplot2::element_blank(),
            axis.title.x = ggplot2::element_blank(),
            legend.position = "left")

  } else {
    CN_p<-ggplot2::ggplot()+ggplot2::geom_rect(data=segments_ldf,ggplot2::aes(ymin=Start,ymax=End,xmin=as.numeric(Sample_ID)-1,xmax=as.numeric(Sample_ID),fill=copynumber))+
      ggplot2::scale_fill_gradientn(colours = c("blue","#FBFCFE","white","#FEFBFB","red"),values = c(0,0.4,0.5,0.6,1),limits=c(-1.5,1.5),oob=scales::squish)+
      ggplot2::coord_cartesian(ylim=c(max(linear_genome$End),1),xlim=c(xmin_*5,max(as.numeric(segments_ldf[["Sample_ID"]]))),clip="on")+
      ggplot2::scale_y_reverse()+
      ggplot2::scale_x_continuous(limits=c(xmin_*5,max(as.numeric(segments_ldf[["Sample_ID"]]))),expand=c(0,0))+
      ggplot2::scale_y_continuous(limits=c(1,max(linear_genome$End)),expand=c(0,0))+
      ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=0,xmax=max(as.numeric(segments_ldf[["Sample_ID"]]))),fill=NA,color='black')+
      ggplot2::geom_rect(data=linear_genome,ggplot2::aes(ymin=Start,ymax=End,xmin=xmin_,xmax=-0.1),fill=linear_genome[["fill"]],alpha=0.2)+
      ggplot2::geom_text(data=linear_genome,ggplot2::aes(y=Mid,x=nudge+xmin_-1,label=rownames(linear_genome)))+
      ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            panel.background = ggplot2::element_blank(),
            axis.title.x.bottom = ggplot2::element_blank(),
            axis.text.y=ggplot2::element_blank(),
            axis.ticks.y=ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank(),
            axis.text.x=ggplot2::element_blank(),
            axis.ticks.x=ggplot2::element_blank(),
            axis.title.x = ggplot2::element_blank(),
            legend.position = "left")
  }




  #prepare Amp data
  colnames(scores_df)[5]<-"neg_log10_q"
  scores_gr<-df2granges(scores_df,genome=genome,seqlevelsStyle = seqlevelsStyle,seqnames_col = score_seqnames_col,start_col = score_start_col,end_col = score_end_col,meta_cols = score_meta_cols)
  scores_anno_gr<-df2granges(scores_anno_df,genome=genome,seqlevelsStyle = seqlevelsStyle,seqnames_col = score_anno_seqnames_col,start_col = score_anno_start_col,end_col = score_anno_end_col,meta_cols = score_anno_meta_cols)

  Amp_scores_gr<-scores_gr[scores_gr$Type=="Amp"]
  Amp_scores_ldf<-gr2linear(Amp_scores_gr)
  Amp_scores_ldf$color<-ifelse(Amp_scores_ldf$neg_log10_q>threshold,type_colors["Amp"],"grey")
  #prepare cosmic genes located in sequence with significant q value with Amp linear genome
  Amp_sig_scores_gr<-Amp_scores_gr[Amp_scores_gr$neg_log10_q>=threshold]
  Amp_sig_scores_anno_gr<-scores_anno_gr[unique(S4Vectors::queryHits(GenomicAlignments::findOverlaps(scores_anno_gr,Amp_sig_scores_gr)))]
  Amp_sig_anno_ldf<-gr2linear(Amp_sig_scores_anno_gr)
  # plot Amp scores with cosmic genes
  Amp_p<-ggplot2::ggplot()+
    ggplot2::geom_segment(data=Amp_scores_ldf,ggplot2::aes(y=Start,x=0,yend=End,xend=neg_log10_q,color=I(color)))+
    ggplot2::coord_cartesian(xlim=c(0,max(Amp_scores_ldf$neg_log10_q)+4),ylim=c(max(linear_genome$End),1),clip="on")+
    ggplot2::scale_y_reverse()+
    ggplot2::scale_x_continuous(limits=c(0,ceiling(max(Amp_scores_ldf$neg_log10_q))),expand=c(0,0),breaks=c(0,1,2,5,10))+
    ggplot2::scale_y_continuous(limits=c(1,max(linear_genome$End)),expand=c(0,0))+
    ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=-Inf,xmax=ceiling(max(Amp_scores_ldf$neg_log10_q))),fill=NA,color='black')+
    ggplot2::geom_rect(data=linear_genome,ggplot2::aes(xmin=0,xmax=ceiling(max(Amp_scores_ldf$neg_log10_q)),ymin=Start,ymax=End,fill=I(fill)),alpha=0.2)+
    ggplot2::geom_vline(xintercept=threshold,linetype="dashed",color=type_colors["Amp"])+
    ggrepel::geom_text_repel(data=Amp_sig_anno_ldf,ggplot2::aes(y=(Start+End)/2,label=Symbol),size=anno_score_text_size,segment.inflect=T,x=ceiling(max(Amp_scores_ldf$neg_log10_q))+0.1,xlim=c(ceiling(max(Amp_scores_ldf$neg_log10_q))+1,NA),force=0.9,direction = "y",hjust="left",segment.size =0.2,segment.curvature = 0,segment.ncp=3,segment.angle=20,max.iter = 100000,max.overlaps = Inf)+
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank(),
          axis.title.x.bottom = ggplot2::element_blank(),
          axis.text.y=ggplot2::element_blank(),
          axis.ticks.y=ggplot2::element_blank(),
          axis.title.y = ggplot2::element_blank())

  #prepare Del data
  Del_scores_gr<-scores_gr[scores_gr$Type=="Del"]
  Del_scores_ldf<-gr2linear(Del_scores_gr)
  Del_scores_ldf$color<-ifelse(Del_scores_ldf$neg_log10_q>threshold,type_colors["Del"],"grey")
  #prepare cosmic genes located in sequence with significant q value with Del linear genome
  Del_sig_scores_gr<-Del_scores_gr[Del_scores_gr$neg_log10_q>=threshold]
  Del_sig_scores_anno_gr<-scores_anno_gr[unique(S4Vectors::queryHits(GenomicAlignments::findOverlaps(scores_anno_gr,Del_sig_scores_gr)))]
  Del_sig_anno_ldf<-gr2linear(Del_sig_scores_anno_gr)
  #plot Del scores with cosmic gene
  Del_p<-ggplot2::ggplot()+
    ggplot2::geom_segment(data=Del_scores_ldf,ggplot2::aes(y=Start,x=0,yend=End,xend=neg_log10_q,color=I(color)))+
    ggplot2::coord_cartesian(xlim=c(max(Del_scores_ldf$neg_log10_q)+3,-1),ylim=c(max(linear_genome$End),1),clip="on")+
    ggplot2::scale_y_reverse()+
    ggplot2::scale_x_reverse()+
    ggplot2::scale_x_continuous(limits=c(-1,ceiling(max(Del_scores_ldf$neg_log10_q))),expand=c(0,0),breaks=c(0,1,2,5,10))+
    ggplot2::scale_y_continuous(limits=c(1,max(linear_genome$End)),expand=c(0,0))+
    ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=0,xmax=ceiling(max(Del_scores_ldf$neg_log10_q))),fill=NA,color='black')+
    ggplot2::geom_rect(data=linear_genome,ggplot2::aes(xmin=0,xmax=ceiling(max(Del_scores_ldf$neg_log10_q)),ymin=Start,ymax=End,fill=I(fill)),alpha=0.2)+
    ggplot2::geom_vline(xintercept=threshold,linetype="dashed",color=type_colors["Del"])+
    ggplot2::geom_text(data=linear_genome,ggplot2::aes(y=Mid,x=nudge,label=rownames(linear_genome)))+
    ggrepel::geom_text_repel(data=Del_sig_anno_ldf,ggplot2::aes(y=(Start+End)/2,label=Symbol),size=anno_score_text_size,segment.inflect=T,x=ceiling(max(Del_scores_ldf$neg_log10_q))+0.1,xlim=c(NA,ceiling(max(Del_scores_ldf$neg_log10_q))+1),force=0.9,direction = "y",hjust="right",segment.size =0.2,segment.curvature = 0,segment.ncp=3,segment.angle=20,max.iter = 100000,max.overlaps = Inf)+
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank(),
          axis.title.x.bottom = ggplot2::element_blank(),
          axis.text.y=ggplot2::element_blank(),
          axis.ticks.y=ggplot2::element_blank(),
          axis.title.y = ggplot2::element_blank())

  return(ggpubr::ggarrange(CN_p,Del_p,Amp_p,nrow = 1,align = "h",widths = c(1.5,1.2,1)))
}




#' ggarms
#'
#' plot arms using ggplot
#'
#' @param arms data.frame. arms data.frame.
#' @param arm_significance data.frame. arm signidicance data.frame.
#' @param sample_order character. sample order.
#' @param threshold numeric. threshold used to determine AMP/DEL
#' @param genome character. genome used for sequencing data.
#' @param seqlevelsStyle character. sequencing level style.
#' @param simplified logic. if TRUE, just keep chromosome 1:22,X and Y.
#' @param xy logic. if FALSE, remove X and Y.
#' @param type_colors character. names character vector, colors for "AMP" and "DEL"
#' @param arm_colors character. colors used for plot arm.
#'
#' @return ggplot. arm plot
#' @export
#'

ggarms<-function(arms,arm_significance,sample_order=NULL,threshold=1,genome=c("hg19","hg38"),seqlevelsStyle=c("NCBI","UCSC"),simplified=T,xy=F,type_colors=c("Amp"="red","Del"="blue"),arm_colors=c("grey","black")){
  genome_=match.arg(genome)
  seqlevelsStyle_=match.arg(seqlevelsStyle)
  arms_<-GenVisR::cytoGeno %>% dplyr::filter(genome==genome_)
  arms_[["arm"]]<-paste(gsub("chr","",arms_[["chrom"]]),substr(arms_[["name"]],1,1),sep="")
  arms_<-as.data.frame(arms_ %>% dplyr::group_by(arm) %>% dplyr::summarise(chromosome=unique(gsub("chr","",chrom)),start=min(chromStart)+1,end=max(chromEnd)))
  arms_gr=sort(df2granges(arms_,genome = genome_,seqlevelsStyle = seqlevelsStyle_,simplified = simplified,xy=xy,seqnames_col = "chromosome",start_col = "start",end_col = "end",meta_cols = "arm"))
  linear_arms<-gr2linear(arms_gr)
  linear_arms$Mid<-(linear_arms$Start+linear_arms$End)/2
  linear_arms$nudge<-c(-0.5,-2)
  linear_arms$fill<-arm_colors

  arms<-tidyr::pivot_longer(arms,cols=!arm,names_to = "Sample_ID",values_to = "copynumber")
  arms_ldf<-merge(arms,linear_arms,by="arm")

  if(is.null(sample_order)){
    sample_order=sort(unique(arms_ldf[["Sample_ID"]]),decreasing = T)
  }
  arms_ldf$Sample_ID<-factor(arms_ldf[["Sample_ID"]],levels=sample_order,ordered = T)
  xmin_=-length(unique(arms_ldf$Sample_ID))/20
  arm_p<-ggplot2::ggplot()+ggplot2::geom_rect(data=arms_ldf,ggplot2::aes(ymin=Start,ymax=End,xmin=as.numeric(Sample_ID)-1,xmax=as.numeric(Sample_ID),fill=copynumber))+
    ggplot2::scale_fill_gradientn(colours = c("blue","#FBFCFE","white","#FEFBFB","red"),values = c(0,0.4,0.5,0.6,1),limits=c(-1.5,1.5),oob=scales::squish)+
    ggplot2::coord_cartesian(ylim=c(max(linear_arms$End),1),xlim=c(xmin_*5,max(as.numeric(arms_ldf[["Sample_ID"]]))),clip="on")+
    ggplot2::scale_y_reverse()+
    ggplot2::scale_x_continuous(limits=c(xmin_*5,max(as.numeric(arms_ldf[["Sample_ID"]]))),expand=c(0,0))+
    ggplot2::scale_y_continuous(limits=c(1,max(linear_arms$End)),expand=c(0,0))+
    ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=0,xmax=max(as.numeric(arms_ldf[["Sample_ID"]]))),fill=NA,color='black')+
    ggplot2::geom_rect(data=linear_arms,ggplot2::aes(ymin=Start,ymax=End,xmin=xmin_,xmax=-0.1),fill=linear_arms[["fill"]],alpha=0.2)+
    ggplot2::geom_text(data=linear_arms,ggplot2::aes(y=Mid,x=nudge+xmin_-1,label=arm))+
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank(),
          axis.title.x.bottom = ggplot2::element_blank(),
          axis.text.y=ggplot2::element_blank(),
          axis.ticks.y=ggplot2::element_blank(),
          axis.title.y = ggplot2::element_blank(),
          axis.text.x=ggplot2::element_blank(),
          axis.ticks.x=ggplot2::element_blank(),
          axis.title.x = ggplot2::element_blank(),
          legend.position = "left")


  Amp_arm_significance=data.frame(arm=arm_significance[["Arm"]],neg_log10_q=-log10(arm_significance[["Amp q-value"]]+1e-20))
  Amp_arm_significance_ldf<-merge(Amp_arm_significance,linear_arms,by="arm")
  Amp_arm_significance_ldf$sig_color<-ifelse(Amp_arm_significance_ldf$neg_log10_q>threshold,type_colors["Amp"],"black")
  Amp_arm_significance_p<-ggplot2::ggplot()+
    ggplot2::geom_rect(data=Amp_arm_significance_ldf,ggplot2::aes(ymin=Start,xmin=0,ymax=End,xmax=neg_log10_q,fill=I(sig_color)))+
    ggplot2::coord_cartesian(xlim=c(0,max(Amp_arm_significance_ldf$neg_log10_q)+4),ylim=c(max(linear_arms$End),1),clip="on")+
    ggplot2::scale_y_reverse()+
    ggplot2::scale_x_continuous(limits=c(0,ceiling(max(Amp_arm_significance_ldf$neg_log10_q))),expand=c(0,0),breaks=c(0,1,2,3))+
    ggplot2::scale_y_continuous(limits=c(1,max(linear_arms$End)),expand=c(0,0))+
    ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=-Inf,xmax=ceiling(max(Amp_arm_significance_ldf$neg_log10_q))),fill=NA,color='black')+
    ggplot2::geom_rect(data=linear_arms,ggplot2::aes(xmin=0,xmax=ceiling(max(Amp_arm_significance_ldf$neg_log10_q)),ymin=Start,ymax=End,fill=I(fill)),alpha=0.2)+
    ggplot2::geom_vline(xintercept=threshold,linetype="dashed",color=type_colors["Amp"])+
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank(),
          axis.title.x.bottom = ggplot2::element_blank(),
          axis.text.y=ggplot2::element_blank(),
          axis.ticks.y=ggplot2::element_blank(),
          axis.title.y = ggplot2::element_blank())

  Del_arm_significance=data.frame(arm=arm_significance[["Arm"]],neg_log10_q=-log10(arm_significance[["Del q-value"]]+1e-20))
  Del_arm_significance_ldf<-merge(Del_arm_significance,linear_arms,by="arm")
  Del_arm_significance_ldf$sig_color<-ifelse(Del_arm_significance_ldf$neg_log10_q>threshold,type_colors["Del"],"black")
  linear_arms$nudge<-c(-0.3,-0.7)
  Del_arm_significance_p<-ggplot2::ggplot()+
    ggplot2::geom_rect(data=Del_arm_significance_ldf,ggplot2::aes(ymin=Start,xmin=0,ymax=End,xmax=neg_log10_q,fill=I(sig_color)))+
    ggplot2::coord_cartesian(xlim=c(max(Del_arm_significance_ldf$neg_log10_q)+0.1,-1),ylim=c(max(linear_arms$End),1),clip="on")+
    ggplot2::scale_y_reverse()+
    ggplot2::scale_x_reverse()+
    ggplot2::scale_x_continuous(limits=c(-1,ceiling(max(Del_arm_significance_ldf$neg_log10_q))+0.1),expand=c(0,0),breaks=c(0,1,2,3))+
    ggplot2::scale_y_continuous(limits=c(1,max(linear_arms$End)),expand=c(0,0))+
    ggplot2::geom_rect(data=NULL,ggplot2::aes(ymin=-Inf,ymax=Inf,xmin=0,xmax=ceiling(max(Del_arm_significance_ldf$neg_log10_q))),fill=NA,color='black')+
    ggplot2::geom_rect(data=linear_arms,ggplot2::aes(xmin=0,xmax=ceiling(max(Del_arm_significance_ldf$neg_log10_q)),ymin=Start,ymax=End,fill=I(fill)),alpha=0.2)+
    ggplot2::geom_vline(xintercept=threshold,linetype="dashed",color=type_colors["Del"])+
    ggplot2::geom_text(data=linear_arms,ggplot2::aes(y=Mid,x=nudge,label=arm))+
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank(),
          axis.title.x.bottom = ggplot2::element_blank(),
          axis.text.y=ggplot2::element_blank(),
          axis.ticks.y=ggplot2::element_blank(),
          axis.title.y = ggplot2::element_blank())

  return(ggpubr::ggarrange(arm_p,Del_arm_significance_p,Amp_arm_significance_p,nrow = 1,align = "h",widths = c(2.5,1,1)))
}
