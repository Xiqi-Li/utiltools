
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


#' gggenome_onco
#'
#' Oncoprint-style genome plot: segments rendered as discrete CN call levels
#' (deep_del / del / neutral / gain / amp) with a fixed colour palette instead
#' of a continuous gradient.  Genome coordinates remain on the y-axis; samples
#' on the x-axis.  Amp/Del GISTIC score panels are identical to gggenome().
#'
#' @param segments data.frame. segment data.frame.
#' @param sample_col character. column for sample id.
#' @param seqnames_col character. column for seqnames.
#' @param start_col character. column for start.
#' @param end_col character. column for end.
#' @param meta_cols character. columns for meta data.
#' @param sample_order character. sample order.
#' @param cn_thresholds numeric(4). segmean breakpoints defining the five CN
#'   levels: c(deep_del|del, del|neutral, neutral|gain, gain|amp).
#'   Default c(-1, -0.3, 0.3, 1).
#' @param cn_colors named character. fill colours for deep_del/del/neutral/gain/amp.
#' @param segments_anno_df data.frame. mutation annotation (optional).
#' @param anno_sample_col character. mutation column for sample id.
#' @param anno_seqnames_col character. mutation column for seqnames.
#' @param anno_start_col character. mutation column for start.
#' @param anno_end_col character. mutation column for end.
#' @param anno_meta_cols character. mutation columns for meta data.
#' @param anno_gene_text_size numeric. text size for mutation gene labels.
#' @param scores_df data.frame. GISTIC2 scores.gistic data.frame.
#' @param score_seqnames_col character. score column for seqnames.
#' @param score_start_col character. score column for start.
#' @param score_end_col character. score column for end.
#' @param score_meta_cols character. score columns for meta data.
#' @param score_value_col character. Column in \code{scores_df} used as the
#'   \emph{bar length} (x-axis) in the G-score butterfly panel.  Two common
#'   choices:
#'   \itemize{
#'     \item \code{"neg_log10_q"} (default) — plots -log10(q), so the axis
#'       directly encodes significance.  Set \code{threshold} in the same units
#'       (e.g. 1 → q < 0.1).
#'     \item \code{"G_score"} — plots the raw GISTIC G-score
#'       (frequency × amplitude), giving visual weight to high-amplitude events
#'       such as focal amplifications.  In this mode the axis is on a linear
#'       scale; set \code{score_sig_col = "neg_log10_q"} so that significance
#'       (not amplitude) still drives bar colour and gene labelling.
#'   }
#' @param score_sig_col character or NULL. Column used \emph{only} for
#'   significance decisions: bar colour (colored vs grey) and gene-label
#'   filtering via \code{threshold}.  When \code{NULL} (default), falls back to
#'   \code{"neg_log10_q"} if that column exists, otherwise uses column 5.
#'   Decouple from \code{score_value_col} when you want G-score bar lengths but
#'   q-value-based significance highlighting, e.g.:
#'   \code{score_value_col = "G_score", score_sig_col = "neg_log10_q",
#'   threshold = 1}.
#' @param score_axis_title character or NULL. X-axis title for the G-score
#'   butterfly panel.  Defaults to \code{"-log10(q)"} when
#'   \code{score_value_col = "neg_log10_q"}, otherwise a space-separated
#'   version of \code{score_value_col} (e.g. \code{"G score"}).  Override by
#'   passing an explicit string such as \code{score_axis_title = "G score"}.
#' @param type_colors character. named vector, colours for Amp and Del bars.
#' @param threshold numeric. Significance cut-off applied to \code{score_sig_col}.
#'   Bars whose \code{score_sig_col} value exceeds this threshold are drawn in
#'   \code{type_colors}; the rest are grey.  The same value gates which genes
#'   are labelled by \code{scores_anno_df}.  Interpretation depends on
#'   \code{score_sig_col}: when \code{score_sig_col = "neg_log10_q"}, threshold
#'   = 1 means q < 0.1; threshold = 1.3 means q < 0.05.  Default 1.
#' @param scores_anno_df data.frame. gene coordinates for score annotation.
#' @param score_anno_seqnames_col character. gene annotation column for seqnames.
#' @param score_anno_start_col character. gene annotation column for start.
#' @param score_anno_end_col character. gene annotation column for end.
#' @param score_anno_meta_cols character. gene annotation columns for meta data.
#' @param anno_score_text_size numeric. text size for score gene labels.
#' @param gene_anno_genes_per_line integer. used in line-count estimate when
#'   \code{gene_anno_panel_size_in} is NULL. Default 2.
#' @param gene_anno_box_width numeric in (0,1). bubble width as a fraction of the
#'   gene_anno panel width. Default 0.75.
#' @param gene_anno_line_height_frac numeric. fallback estimate of per-line
#'   height as a fraction of total genome length. Used only when
#'   \code{gene_anno_panel_size_in} is NULL. Default 0.018. Tune up if text spills
#'   out of the bubble; tune down if bubbles waste space.
#' @param gene_anno_panel_size_in numeric(2) or NULL. when provided as
#'   \code{c(width_in, height_in)} of the gene_anno panel in inches, bubble heights
#'   are computed by measuring \code{gridtext::textbox_grob} in physical units —
#'   exact match to the rendered text instead of an estimate. Default NULL
#'   (use estimation mode).
#' @param genome character. reference genome.
#' @param seqlevelsStyle character. seqlevel style.
#' @param simplified logical. keep chr 1:22 (+X/Y if xy=TRUE).
#' @param xy logical. include X and Y chromosomes.
#' @param chromosome_colors character(2). retained for backward compatibility; no longer used for chr strip rendering.
#' @param chr_label_size numeric. font size for chromosome number labels in the chr strip. Default 2.5.
#' @param widths numeric(4). relative widths for the four panels, in order:
#'   \code{c(cn, gistic, chr, gene_anno)}.
#'   \itemize{
#'     \item \code{widths[1]} (\code{cn}) — CN oncoprint (rightmost panel). Default 5.
#'     \item \code{widths[2]} (\code{gistic}) — GISTIC butterfly. Default 1.
#'     \item \code{widths[3]} (\code{chr}) — chromosome number strip. Default 0.3.
#'     \item \code{widths[4]} (\code{gene_anno}) — gene annotation box panel (leftmost). Default 0.5.
#'   }
#' @param chr_strip_width numeric. Deprecated. Use \code{widths[3]} instead.
#'
#' @return ggplot. three-panel genome plot.
#' @export

# Custom gTree for the gene-annotation panel.
# All measurement and layout is deferred to draw time, when the viewport's
# physical dimensions are known via grid::convertWidth/convertHeight.
# This is the same strategy ComplexHeatmap::anno_textbox uses.
gene_anno_textbox_tree <- function(gene_anno_df, total_len_,
                                    gene_anno_box_width,
                                    anno_score_text_size,
                                    fill_color="grey95",
                                    border_color="grey55",
                                    foot_frac=1/6) {
  grid::gTree(
    gene_anno_df         = gene_anno_df,
    total_len_           = total_len_,
    gene_anno_box_width  = gene_anno_box_width,
    anno_score_text_size = anno_score_text_size,
    fill_color           = fill_color,
    border_color         = border_color,
    foot_frac            = foot_frac,
    cl                   = "gene_anno_textbox_tree"
  )
}

#' @method makeContent gene_anno_textbox_tree
#' @export
makeContent.gene_anno_textbox_tree <- function(x) {
  df <- x$gene_anno_df
  n  <- nrow(df)
  if (n == 0L) return(grid::setChildren(x, grid::gList()))

  # Read viewport physical dimensions
  panel_w_in <- as.numeric(grid::convertWidth(grid::unit(1, "npc"),  "in", valueOnly=TRUE))
  panel_h_in <- as.numeric(grid::convertHeight(grid::unit(1, "npc"), "in", valueOnly=TRUE))

  fontsize_pt <- x$anno_score_text_size * ggplot2::.pt
  # Bracket tip lands at npc x=1, so the box occupies 1/(1+foot_frac) of width
  box_r       <- 1 / (1 + x$foot_frac)
  box_w_npc   <- box_r
  box_w_in    <- box_r * panel_w_in
  pad         <- grid::unit(c(2, 3, 2, 3), "pt")

  # Measure each label's rendered textbox height in inches
  heights_in <- vapply(df$label, function(lbl) {
    g <- gridtext::textbox_grob(lbl,
           width   = grid::unit(box_w_in, "in"),
           padding = pad,
           gp      = grid::gpar(fontsize = fontsize_pt))
    as.numeric(grid::convertHeight(grid::grobHeight(g), "in"))
  }, numeric(1))

  # Convert to npc within the panel viewport
  hh_npc <- (heights_in / panel_h_in) / 2  # half-height per box

  # Pack top-to-bottom with equal gaps; if exceeds 1, tight-pack from top
  cy_top <- numeric(n)  # fraction-from-top, 0=panel top
  total_h <- sum(2 * hh_npc)
  if (total_h >= 1) {
    cy_top[1L] <- hh_npc[1L]
    if (n > 1L) for (i in 2:n) cy_top[i] <- cy_top[i - 1L] + hh_npc[i - 1L] + hh_npc[i]
  } else {
    gap <- (1 - total_h) / (n + 1L)
    cy_top[1L] <- gap + hh_npc[1L]
    if (n > 1L) for (i in 2:n) cy_top[i] <- cy_top[i - 1L] + hh_npc[i - 1L] + gap + hh_npc[i]
  }

  # Convert genome y → npc-from-top (smaller genome y = top)
  start_top <- df$Start / x$total_len_
  end_top   <- df$End   / x$total_len_
  # Convert fraction-from-top → grid viewport y (bottom-up)
  to_y <- function(frac_top) 1 - frac_top

  # Geometry constants in npc — bracket tip lands at the panel's right edge
  # so there is no white space between gene_anno_p and the next panel.
  brk_x  <- 1
  box_r  <- brk_x / (1 + x$foot_frac)
  box_cx <- box_r / 2

  poly_grobs   <- vector("list", n)
  border_grobs <- vector("list", n)
  text_grobs   <- vector("list", n)
  for (i in seq_len(n)) {
    cy <- cy_top[i]
    bt <- to_y(cy - hh_npc[i])  # box top (viewport y)
    bb <- to_y(cy + hh_npc[i])  # box bottom
    bs <- to_y(start_top[i])    # bracket start
    be <- to_y(end_top[i])      # bracket end

    # Hexagonal speech-bubble polygon (rectangle + tail toward bracket)
    poly_grobs[[i]] <- grid::polygonGrob(
      x  = c(0, box_r, brk_x, brk_x, box_r, 0),
      y  = c(bt, bt, bs, be, bb, bb),
      gp = grid::gpar(fill = x$fill_color, col = NA))

    # 5 border segments: top, top-foot, bottom-foot, bottom, left
    # (skip bracket-side vertical so the bubble opens toward gistic)
    border_grobs[[i]] <- grid::segmentsGrob(
      x0 = c(0,    box_r, brk_x, box_r, 0),
      y0 = c(bt,   bt,    be,    bb,    bb),
      x1 = c(box_r, brk_x, box_r, 0,    0),
      y1 = c(bt,   bs,    bb,    bb,    bt),
      gp = grid::gpar(col = x$border_color, lwd = 0.85))

    # Text inside the bubble — auto-sized to actual rendered height
    text_grobs[[i]] <- gridtext::textbox_grob(df$label[i],
      x       = grid::unit(box_cx, "npc"),
      y       = grid::unit(to_y(cy), "npc"),
      width   = grid::unit(box_w_in, "in"),
      hjust   = 0.5, vjust = 0.5,
      halign  = 0,   valign = 0.5,
      padding = pad,
      gp      = grid::gpar(fontsize = fontsize_pt))
  }

  grid::setChildren(x,
    do.call(grid::gList, c(poly_grobs, border_grobs, text_grobs)))
}

#' Annotate enrichment rectangles with cytobands and genes
#'
#' Returns the same arm x diagnosis enrichment rectangles drawn by
#' \code{gggenome_onco}, augmented with overlapping cytobands (from
#' \code{GenVisR::cytoGeno}) and gene symbols from \code{scores_anno_df}.
#' Applies the same filters as \code{gggenome_onco}
#' (\code{enrich_require_gistic_sig}, \code{enrich_min_gscore}).
#'
#' @return data.frame, one row per kept rectangle, with columns:
#'   arm, chromosome, dir, diagnosis, arm_start, arm_end, n_samples,
#'   samples, cytobands, genes.
#' @export
enrich_rects_annotated <- function(enrich_df, sample_meta, sample_order,
                                   scores_df=NULL, scores_anno_df=NULL,
                                   genome="hg19",
                                   sample_col="Sample_ID",
                                   enrich_arm_col="arm",
                                   enrich_dx_col="Diagnosis_II",
                                   enrich_dir_col="direction",
                                   enrich_require_gistic_sig=FALSE,
                                   enrich_min_gscore=NULL,
                                   enrich_gscore_col="G_score",
                                   threshold=NULL,
                                   score_sig_col=NULL,
                                   score_seqnames_col="Chromosome",
                                   score_start_col="Start",
                                   score_end_col="End",
                                   score_anno_seqnames_col="Chromosome",
                                   score_anno_start_col="Start",
                                   score_anno_end_col="End",
                                   score_anno_meta_cols="Symbol") {
  arms_ref     <- GenVisR::cytoGeno %>% dplyr::filter(genome == !!genome)
  arms_ref$arm <- paste(gsub("chr","",arms_ref$chrom),
                        substr(arms_ref$name,1,1), sep="")
  arm_bounds   <- as.data.frame(arms_ref %>% dplyr::group_by(arm) %>%
    dplyr::summarise(chromosome=unique(gsub("chr","",chrom)),
                     start=min(chromStart)+1, end=max(chromEnd)))

  sig_col_ <- if (!is.null(score_sig_col) && !is.null(scores_df) &&
                   score_sig_col %in% colnames(scores_df))
                score_sig_col
              else if (!is.null(scores_df) &&
                       "neg_log10_q" %in% colnames(scores_df))
                "neg_log10_q"
              else if (!is.null(scores_df))
                colnames(scores_df)[5]
              else NULL

  gene_sym_col <- score_anno_meta_cols[1]

  out <- do.call(rbind, lapply(seq_len(nrow(enrich_df)), function(i) {
    arm_name <- enrich_df[[enrich_arm_col]][i]
    dx_name  <- enrich_df[[enrich_dx_col]][i]
    dir_name <- enrich_df[[enrich_dir_col]][i]
    arm_row  <- arm_bounds[arm_bounds$arm == arm_name, ]
    if (nrow(arm_row) == 0) return(NULL)

    if ((enrich_require_gistic_sig || !is.null(enrich_min_gscore)) &&
        !is.null(scores_df) && !is.null(sig_col_)) {
      hit <- scores_df[
        scores_df[["Type"]]             == dir_name              &
        scores_df[[score_seqnames_col]] == arm_row$chromosome[1] &
        scores_df[[score_start_col]]    <= arm_row$end[1]        &
        scores_df[[score_end_col]]      >= arm_row$start[1], ]
      if (enrich_require_gistic_sig && !is.null(threshold))
        hit <- hit[hit[[sig_col_]] > threshold, ]
      if (!is.null(enrich_min_gscore) &&
          enrich_gscore_col %in% colnames(hit)) {
        floor_ <- enrich_min_gscore[dir_name]
        if (!is.na(floor_))
          hit <- hit[abs(hit[[enrich_gscore_col]]) >= abs(floor_), ]
      }
      if (nrow(hit) == 0) return(NULL)
    }

    samps_dx <- sample_meta[[sample_col]][sample_meta[[enrich_dx_col]] == dx_name]
    samps_ok <- samps_dx[samps_dx %in% sample_order]
    if (length(samps_ok) == 0) return(NULL)

    band_rows <- arms_ref[arms_ref$arm == arm_name &
                            arms_ref$chromStart < arm_row$end[1] &
                            arms_ref$chromEnd   > arm_row$start[1] - 1, ]
    bands <- paste0(arm_row$chromosome[1], band_rows$name)

    genes <- character(0)
    if (!is.null(scores_anno_df) &&
        gene_sym_col %in% colnames(scores_anno_df)) {
      g <- scores_anno_df[
        as.character(scores_anno_df[[score_anno_seqnames_col]]) ==
          as.character(arm_row$chromosome[1]) &
        scores_anno_df[[score_anno_start_col]] <= arm_row$end[1] &
        scores_anno_df[[score_anno_end_col]]   >= arm_row$start[1], ]
      genes <- unique(as.character(g[[gene_sym_col]]))
    }

    extra_cols <- setdiff(colnames(enrich_df),
      c(enrich_arm_col, enrich_dx_col, enrich_dir_col))
    extra_df <- if (length(extra_cols) > 0)
      enrich_df[i, extra_cols, drop=FALSE] else NULL

    base_df <- data.frame(
      arm        = arm_name,
      chromosome = arm_row$chromosome[1],
      dir        = dir_name,
      diagnosis  = dx_name,
      arm_start  = arm_row$start[1],
      arm_end    = arm_row$end[1],
      n_samples  = length(samps_ok),
      cytobands  = paste(bands, collapse=";"),
      genes      = paste(genes, collapse=";"),
      stringsAsFactors=FALSE
    )
    if (!is.null(extra_df)) cbind(base_df, extra_df) else base_df
  }))
  out
}

gggenome_onco <- function(segments, sample_col="Sample_ID",
                          seqnames_col="chromosome", start_col="start",
                          end_col="end",
                          meta_cols=c("Sample_ID","probes","segmean"),
                          sample_order=NULL,
                          cn_thresholds=c(-1, -0.3, 0.3, 1),
                          cn_colors=c(del="blue4", loss="cornflowerblue",
                                      neutral="grey95", gain="salmon",
                                      amp="red3"),
                          segments_anno_df=NULL,
                          anno_sample_col="Tumor_Sample_Barcode",
                          anno_seqnames_col="Chromosome",
                          anno_start_col="Start_position",
                          anno_end_col="End_position",
                          anno_meta_cols=c("Hugo_Symbol","Variant_Classification","Variant_Type"),
                          anno_gene_text_size=2,
                          scores_df=NULL, score_seqnames_col="Chromosome",
                          score_start_col="Start", score_end_col="End",
                          score_meta_cols=c("Type","neg_log10_q"),
                          type_colors=c("Amp"="red3","Del"="blue4"), threshold=1,
                          scores_anno_df=NULL,
                          score_anno_seqnames_col="Chromosome",
                          score_anno_start_col="Start",
                          score_anno_end_col="End",
                          score_anno_meta_cols="Symbol",
                          anno_score_text_size=2,
                          gene_anno_genes_per_line=2,
                          gene_anno_box_width=0.75,
                          gene_anno_line_height_frac=0.018,
                          gene_anno_panel_size_in=NULL,
                          gene_anno_only_enriched_arms=FALSE,
                          genome=c("hg19","hg38"),
                          seqlevelsStyle=c("NCBI","UCSC"),
                          simplified=TRUE, xy=FALSE,
                          chromosome_colors=c("grey","black"),
                          chr_label_size=2.5,
                          widths=c(cn=5, gistic=1, chr=0.3, gene_anno=0.5),
                          sample_meta=NULL,
                          meta_cols_anno=NULL,
                          meta_colors=list(),
                          enrich_df=NULL,
                          enrich_arm_col="arm",
                          enrich_dx_col="Diagnosis_II",
                          enrich_dir_col="direction",
                          enrich_colors=c(Amp="red", Del="blue"),
                          enrich_require_gistic_sig=TRUE,
                          enrich_min_gscore=c(Amp=0.1, Del=-0.1),
                          enrich_gscore_col="G_score",
                          score_value_col="neg_log10_q",
                          score_sig_col=NULL,
                          score_axis_title=NULL,
                          chr_strip_width=NULL,
                          cell_gap=0.1) {

  genome_         <- match.arg(genome)
  seqlevelsStyle_ <- match.arg(seqlevelsStyle)
  chr_strip_width <- if (!is.null(chr_strip_width)) chr_strip_width else widths[3]
  # Ensure our deferred-layout grob's makeContent S3 method is dispatchable by grid
  # (devtools::load_all without document() may not register it via NAMESPACE).
  # Pass envir = grid's namespace so registerS3method can resolve the generic
  # without requiring `library(grid)` in the user's session.
  registerS3method("makeContent", "gene_anno_textbox_tree",
                   makeContent.gene_anno_textbox_tree,
                   envir = asNamespace("grid"))
  if (is.null(score_axis_title))
    score_axis_title <- if (score_value_col == "neg_log10_q") "-log10(q)" else
                          gsub("_", " ", score_value_col)
  if (genome_ == "hg19") {
    txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene::TxDb.Hsapiens.UCSC.hg19.knownGene
  } else {
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
  }
  GenomeInfoDb::seqlevelsStyle(txdb) <- seqlevelsStyle_
  seqinfo_ <- GenomeInfoDb::seqinfo(txdb)
  seqs     <- GenomeInfoDb::seqlevels(txdb)
  if (simplified) {
    seqs <- GenomeInfoDb::seqlevels(txdb)[1:24]
    if (!xy) seqs <- GenomeInfoDb::seqlevels(txdb)[1:22]
    seqinfo_ <- seqinfo_[seqs]
  }

  linear_genome <- as.data.frame(seqinfo_)[, "seqlengths", drop=FALSE]
  linear_genome$End   <- cumsum(as.numeric(linear_genome$seqlengths))
  linear_genome$Start <- c(1, linear_genome[["End"]][-nrow(linear_genome)] + 1)
  linear_genome <- linear_genome[, c("Start","End")]
  linear_genome$Mid   <- (linear_genome$Start + linear_genome$End) / 2
  linear_genome$nudge <- c(0.25, 0.75)
  linear_genome$fill  <- chromosome_colors
  chr_boundaries_     <- linear_genome$Start[-1]

  segments_l <- lapply(unique(segments[[sample_col]]), function(samp) {
    seg    <- segments[segments[[sample_col]] == samp, ]
    seg_gr <- df2granges(seg, genome=genome, seqlevelsStyle=seqlevelsStyle,
                         simplified=simplified, xy=xy,
                         seqnames_col=seqnames_col, start_col=start_col,
                         end_col=end_col, meta_cols=meta_cols)
    gr2linear(seg_gr)
  })
  segments_ldf <- do.call(rbind, segments_l)
  colnames(segments_ldf)[colnames(segments_ldf) == "segmean"] <- "copynumber"

  # Discretise into CN call levels
  cn_levels <- c("del","loss","neutral","gain","amp")
  segments_ldf$cn_call <- cut(segments_ldf$copynumber,
                              breaks=c(-Inf, cn_thresholds, Inf),
                              labels=cn_levels, right=FALSE)
  segments_ldf$cn_call <- factor(segments_ldf$cn_call, levels=cn_levels)

  if (is.null(sample_order))
    sample_order <- sort(unique(segments_ldf[[sample_col]]), decreasing=TRUE)
  if ((!is.factor(segments[[sample_col]])) | (!is.ordered(segments[[sample_col]])))
    segments[[sample_col]] <- factor(segments[[sample_col]],
                                     levels=sort(unique(segments[[sample_col]]),
                                                 decreasing=TRUE), ordered=TRUE)
  segments_ldf[[sample_col]] <- factor(segments_ldf[[sample_col]],
                                       levels=sample_order, ordered=TRUE)
  xmin_     <- -length(unique(segments_ldf$Sample_ID)) / 20
  max_samp_ <- max(as.numeric(segments_ldf[[sample_col]]))

  # Per-sample CN composition: fraction of total linear genome in each CN call category
  pga_df_ <- as.data.frame(
    segments_ldf %>%
      dplyr::group_by(.data[[sample_col]], cn_call, .drop=FALSE) %>%
      dplyr::summarise(bp=sum(End - Start), .groups="drop") %>%
      dplyr::group_by(.data[[sample_col]]) %>%
      dplyr::mutate(frac=bp / sum(bp))
  )
  pga_df_[[sample_col]] <- factor(pga_df_[[sample_col]], levels=sample_order, ordered=TRUE)

  if (!is.null(segments_anno_df)) {
    segments_anno_ldf <- lapply(unique(segments_anno_df[[anno_sample_col]]),
      function(samp) {
        data <- segments_anno_df[segments_anno_df[[anno_sample_col]] == samp, ]
        gr   <- df2granges(df=data, genome=genome, seqlevelsStyle=seqlevelsStyle,
                           simplified=simplified, xy=xy,
                           seqnames_col=anno_seqnames_col,
                           start_col=anno_start_col, end_col=anno_end_col,
                           meta_cols=anno_meta_cols)
        ldf  <- gr2linear(gr)
        ldf[[anno_sample_col]] <- samp
        ldf
      })
    segments_anno_ldf <- do.call(rbind, segments_anno_ldf)
    segments_anno_ldf$Sample_ID <- factor(segments_anno_ldf[[anno_sample_col]],
                                          levels=sample_order, ordered=TRUE)
    segments_anno_ldf <- as.data.frame(
      segments_anno_ldf %>%
        dplyr::group_by(Sample_ID, Hugo_Symbol) %>%
        dplyr::mutate(hits=dplyr::n()))
    segments_anno_ldf <- segments_anno_ldf[
      !duplicated(segments_anno_ldf[, c("Sample_ID","Hugo_Symbol")]), ]
    segments_anno_ldf[["Variant_Classification"]] <- ifelse(
      segments_anno_ldf[["hits"]] == 1,
      segments_anno_ldf[["Variant_Classification"]], "Multi_Hits")
    gene_segments_anno_ldf <- as.data.frame(
      segments_anno_ldf %>%
        dplyr::group_by(Hugo_Symbol) %>%
        dplyr::mutate(mut_rate=round(
          dplyr::n_distinct(Sample_ID) /
            length(unique(segments_ldf[["Sample_ID"]])) * 100)))
    gene_segments_anno_ldf <- gene_segments_anno_ldf[
      !duplicated(gene_segments_anno_ldf[["Hugo_Symbol"]]), ]
    gene_segments_anno_ldf[["Label"]] <- paste(
      gene_segments_anno_ldf[["Hugo_Symbol"]],
      paste(as.character(gene_segments_anno_ldf[["mut_rate"]]), "%)", sep=""),
      sep="(")
    gene_segments_anno_ldf$Sample_ID <- factor(
      gene_segments_anno_ldf$Sample_ID, levels=sample_order, ordered=TRUE)

    CN_p <- ggplot2::ggplot() +
      ggplot2::geom_rect(data=segments_ldf,
        ggplot2::aes(ymin=Start, ymax=End,
                     xmin=as.numeric(Sample_ID)-1+cell_gap,
                     xmax=as.numeric(Sample_ID)-cell_gap, fill=cn_call)) +
      ggplot2::scale_fill_manual(values=cn_colors, drop=FALSE, name="CNA") +
      ggplot2::coord_cartesian(ylim=c(1, max(linear_genome$End)),
        xlim=c(0, max(as.numeric(segments_ldf[["Sample_ID"]]))+4),
        expand=FALSE, clip="on") +
      ggplot2::scale_x_continuous(
        limits=c(0, max(as.numeric(segments_ldf[["Sample_ID"]]))+4),
        expand=c(0,0)) +
      ggplot2::scale_y_reverse(
        limits=c(max(linear_genome$End), 1), expand=c(0,0)) +
      ggplot2::geom_jitter(data=segments_anno_ldf,
        ggplot2::aes(x=as.numeric(Sample_ID)-0.5, y=Start),
        position=ggplot2::position_jitter(width=0, height=0.1),
        color="black", shape=4, size=1) +
      ggrepel::geom_text_repel(data=gene_segments_anno_ldf,
        ggplot2::aes(y=Start, label=Label), size=anno_gene_text_size,
        segment.inflect=TRUE,
        x=ceiling(max(as.numeric(segments_ldf[["Sample_ID"]])))+0.1,
        xlim=c(ceiling(max(as.numeric(segments_ldf[["Sample_ID"]])))+1, NA),
        force=0.9, direction="y", hjust="left", segment.size=0.2,
        segment.curvature=0, segment.ncp=3, segment.angle=20,
        max.iter=100000, max.overlaps=Inf) +
      ggplot2::theme(panel.grid.major=ggplot2::element_blank(),
                     panel.grid.minor=ggplot2::element_blank(),
                     panel.background=ggplot2::element_blank(),
                     axis.title.x.bottom=ggplot2::element_blank(),
                     axis.text.y=ggplot2::element_blank(),
                     axis.ticks.y=ggplot2::element_blank(),
                     axis.title.y=ggplot2::element_blank(),
                     axis.text.x=ggplot2::element_blank(),
                     axis.ticks.x=ggplot2::element_blank(),
                     axis.title.x=ggplot2::element_blank(),
                     legend.position="right",
                     plot.margin=ggplot2::margin(0,0,0,0))
  } else {
    CN_p <- ggplot2::ggplot() +
      ggplot2::geom_rect(data=segments_ldf,
        ggplot2::aes(ymin=Start, ymax=End,
                     xmin=as.numeric(Sample_ID)-1+cell_gap,
                     xmax=as.numeric(Sample_ID)-cell_gap, fill=cn_call)) +
      ggplot2::scale_fill_manual(values=cn_colors, drop=FALSE, name="CNA") +
      ggplot2::coord_cartesian(ylim=c(1, max(linear_genome$End)),
        xlim=c(0, max_samp_),
        expand=FALSE, clip="on") +
      ggplot2::scale_x_continuous(
        limits=c(0, max_samp_),
        expand=c(0,0)) +
      ggplot2::scale_y_reverse(
        limits=c(max(linear_genome$End), 1), expand=c(0,0)) +
      ggplot2::theme(panel.grid.major=ggplot2::element_blank(),
                     panel.grid.minor=ggplot2::element_blank(),
                     panel.background=ggplot2::element_blank(),
                     axis.title.x.bottom=ggplot2::element_blank(),
                     axis.text.y=ggplot2::element_blank(),
                     axis.ticks.y=ggplot2::element_blank(),
                     axis.title.y=ggplot2::element_blank(),
                     axis.text.x=ggplot2::element_blank(),
                     axis.ticks.x=ggplot2::element_blank(),
                     axis.title.x=ggplot2::element_blank(),
                     legend.position="right",
                     plot.margin=ggplot2::margin(0,0,0,0))
  }

  # Enrichment rectangles (arm x Diagnosis_II)
  if (!is.null(enrich_df) && nrow(enrich_df) > 0 && !is.null(sample_meta)) {
    arms_ref      <- GenVisR::cytoGeno %>% dplyr::filter(genome == genome_)
    arms_ref$arm  <- paste(gsub("chr","",arms_ref$chrom), substr(arms_ref$name,1,1), sep="")
    arm_bounds    <- as.data.frame(arms_ref %>% dplyr::group_by(arm) %>%
      dplyr::summarise(chromosome=unique(gsub("chr","",chrom)),
                       start=min(chromStart)+1, end=max(chromEnd)))
    arm_bounds_gr <- df2granges(arm_bounds, genome=genome_, seqlevelsStyle=seqlevelsStyle_,
                                simplified=simplified, xy=xy,
                                seqnames_col="chromosome", start_col="start",
                                end_col="end", meta_cols="arm")
    arm_bounds_ldf <- gr2linear(arm_bounds_gr)
    # arm column is preserved from GRanges metadata via gr2linear

    # Determine which column carries GISTIC significance (before display normalization)
    sig_col_enrich_ <- if (!is.null(score_sig_col) && !is.null(scores_df) &&
                            score_sig_col %in% colnames(scores_df))
      score_sig_col
    else if (!is.null(scores_df) && "neg_log10_q" %in% colnames(scores_df))
      "neg_log10_q"
    else if (!is.null(scores_df))
      colnames(scores_df)[5]
    else
      NULL

    enrich_rects <- do.call(rbind, lapply(seq_len(nrow(enrich_df)), function(i) {
      arm_name  <- enrich_df[[enrich_arm_col]][i]
      dx_name   <- enrich_df[[enrich_dx_col]][i]
      dir_name  <- enrich_df[[enrich_dir_col]][i]
      arm_lin   <- arm_bounds_ldf[arm_bounds_ldf$arm == arm_name, ]
      if (nrow(arm_lin) == 0) return(NULL)
      # Per-row override: if enrich_df has skip_gistic_gate=TRUE for this row,
      # bypass the pan-cohort GISTIC gate (useful for rectangles supported by a
      # per-subgroup test, e.g. Wilcoxon, where broad events get diluted in the
      # pooled GISTIC run).
      skip_gate_i <- isTRUE(
        "skip_gistic_gate" %in% colnames(enrich_df) &&
          as.logical(enrich_df[["skip_gistic_gate"]][i]))
      # Optionally filter by GISTIC significance and/or minimum G_score (same direction, same arm)
      if (!skip_gate_i &&
          (enrich_require_gistic_sig || !is.null(enrich_min_gscore)) &&
          !is.null(scores_df) && !is.null(sig_col_enrich_)) {
        arm_row    <- arm_bounds[arm_bounds$arm == arm_name, ]
        gistic_hit <- scores_df[
          scores_df[["Type"]]             == dir_name              &
          scores_df[[score_seqnames_col]] == arm_row$chromosome[1] &
          scores_df[[score_start_col]]    <= arm_row$end[1]        &
          scores_df[[score_end_col]]      >= arm_row$start[1], ]
        if (enrich_require_gistic_sig)
          gistic_hit <- gistic_hit[gistic_hit[[sig_col_enrich_]] > threshold, ]
        if (!is.null(enrich_min_gscore) && enrich_gscore_col %in% colnames(gistic_hit)) {
          gscore_floor <- enrich_min_gscore[dir_name]
          # GISTIC2 G_score is a non-negative magnitude regardless of Amp/Del
          # (direction is carried in Type), so compare on absolute magnitude.
          if (!is.na(gscore_floor))
            gistic_hit <- gistic_hit[
              abs(gistic_hit[[enrich_gscore_col]]) >= abs(gscore_floor), ]
        }
        if (nrow(gistic_hit) == 0) return(NULL)
      }
      samps_dx  <- sample_meta[[sample_col]][sample_meta[[enrich_dx_col]] == dx_name]
      samps_ok  <- samps_dx[samps_dx %in% sample_order]
      if (length(samps_ok) == 0) return(NULL)
      x_pos <- match(samps_ok, sample_order)
      lt_i <- if ("linetype" %in% colnames(enrich_df)) enrich_df[["linetype"]][i] else "solid"
      data.frame(arm=arm_name, dir=dir_name,
                 ymin=arm_lin$Start[1], ymax=arm_lin$End[1],
                 xmin=min(x_pos)-1, xmax=max(x_pos),
                 color=enrich_colors[dir_name],
                 linetype=lt_i,
                 stringsAsFactors=FALSE)
    }))
    if (!is.null(enrich_rects) && nrow(enrich_rects) > 0) {
      CN_p <- CN_p +
        ggplot2::geom_rect(data=enrich_rects,
          ggplot2::aes(ymin=ymin, ymax=ymax, xmin=xmin, xmax=xmax),
          fill=NA, color=enrich_rects$color,
          linetype=enrich_rects$linetype, linewidth=0.5, inherit.aes=FALSE)
    }
  }

  # Dedicated chromosome annotation strip (one annotation shared across all panels)
  chr_p <- ggplot2::ggplot(linear_genome) +
    ggplot2::geom_hline(yintercept=chr_boundaries_, linetype="dashed",
                        color="grey70", linewidth=0.3) +
    ggplot2::geom_text(ggplot2::aes(y=Mid, x=nudge, label=rownames(linear_genome)),
      size=chr_label_size, angle=90, hjust=0.5, fontface="bold") +
    ggplot2::scale_y_reverse(limits=c(max(linear_genome$End), 1), expand=c(0,0)) +
    ggplot2::scale_x_continuous(limits=c(0, 1), expand=c(0,0)) +
    ggplot2::coord_cartesian(ylim=c(1, max(linear_genome$End)), expand=FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin=ggplot2::margin(0,0,0,0))

  # --- ComplexHeatmap top annotation: PGA stacked bar + metadata tracks ---
  top_right_p <- NULL
  ht_height_cm <- 0

  if (!is.null(sample_meta)) {
    if (is.null(meta_cols_anno))
      meta_cols_anno <- setdiff(colnames(sample_meta), sample_col)
    meta_ord <- sample_meta[match(sample_order, sample_meta[[sample_col]]), , drop=FALSE]

    ht_args   <- list()
    col_list_ <- list()

    # Categorical metadata tracks
    for (col_ in meta_cols_anno) {
      vals_ <- as.character(meta_ord[[col_]])
      ht_args[[col_]] <- vals_
      col_list_[[col_]] <- if (!is.null(meta_colors[[col_]])) {
        meta_colors[[col_]]
      } else {
        uniq_ <- unique(vals_[!is.na(vals_)])
        setNames(scales::hue_pal()(length(uniq_)), uniq_)
      }
    }

    ht_args[["col"]]                  <- col_list_
    ht_args[["show_legend"]]          <- FALSE
    ht_args[["show_annotation_name"]] <- FALSE   # names added separately via draw_label
    ht_args[["simple_anno_size"]]     <- grid::unit(4, "mm")

    # Compute height before the grab so we can size the virtual device exactly.
    # grid.grabExpr passes ... to dev.new(); a correctly-sized device ensures the
    # annotation fills the full captured grob (no empty whitespace at the bottom).
    ht_height_cm <- length(meta_cols_anno) * 0.4
    ht_height_in <- ht_height_cm / 2.54

    ht_anno_built <- do.call(ComplexHeatmap::HeatmapAnnotation, ht_args)

    # Capture the annotation in a device sized exactly to ht_height_cm so the
    # grob has no whitespace at the bottom (which would become a gap in cowplot).
    anno_grob <- grid::grid.grabExpr(
      ComplexHeatmap::draw(ht_anno_built),
      wrap   = FALSE,
      width  = 10,
      height = ht_height_in
    )

    # Track name labels drawn to the right of the body via clip="off".
    # y positions: ggdraw coords (0=bottom, 1=top), centered on each track.
    track_labels_  <- meta_cols_anno
    track_heights_ <- rep(0.4, length(meta_cols_anno))
    cum_top_       <- cumsum(track_heights_)
    label_y_       <- 1 - (cum_top_ - track_heights_ / 2) / ht_height_cm

    top_right_p <- cowplot::ggdraw(clip = "off") +
                   cowplot::draw_grob(anno_grob, x=0, y=0, width=1, height=1)
    for (i in seq_along(track_labels_)) {
      top_right_p <- top_right_p +
        cowplot::draw_label(track_labels_[i], x=-0.02, y=label_y_[i],
                            size=7, hjust=1, fontface="plain")
    }
    top_right_p <- top_right_p +
                   ggplot2::theme(plot.margin=ggplot2::margin(0,0,0,0))
  }

  # Amp / Del score panels
  # 1. Capture significance column BEFORE overwriting neg_log10_q with display value
  if (!is.null(score_sig_col) && score_sig_col %in% colnames(scores_df)) {
    scores_df[["sig_val_"]] <- scores_df[[score_sig_col]]
  } else if ("neg_log10_q" %in% colnames(scores_df)) {
    scores_df[["sig_val_"]] <- scores_df[["neg_log10_q"]]
  } else {
    scores_df[["sig_val_"]] <- scores_df[[5]]
  }
  # 2. Normalize display column to "neg_log10_q" (bar length)
  if (!"neg_log10_q" %in% colnames(scores_df) && score_value_col == "neg_log10_q")
    colnames(scores_df)[5] <- "neg_log10_q"
  scores_df[["neg_log10_q"]] <- scores_df[[score_value_col]]
  # 3. If no sig_col provided and no pre-existing neg_log10_q, sig_val_ == display
  if (is.null(score_sig_col))
    scores_df[["sig_val_"]] <- scores_df[["neg_log10_q"]]

  internal_score_meta <- unique(c(score_meta_cols, "sig_val_"))
  scores_gr      <- df2granges(scores_df, genome=genome,
                               seqlevelsStyle=seqlevelsStyle,
                               seqnames_col=score_seqnames_col,
                               start_col=score_start_col,
                               end_col=score_end_col,
                               meta_cols=internal_score_meta)
  scores_anno_gr <- df2granges(scores_anno_df, genome=genome,
                               seqlevelsStyle=seqlevelsStyle,
                               seqnames_col=score_anno_seqnames_col,
                               start_col=score_anno_start_col,
                               end_col=score_anno_end_col,
                               meta_cols=score_anno_meta_cols)

  Amp_scores_gr  <- scores_gr[scores_gr$Type == "Amp"]
  Amp_scores_ldf <- gr2linear(Amp_scores_gr)
  Amp_scores_ldf$color <- ifelse(Amp_scores_ldf$sig_val_ > threshold,
                                 type_colors["Amp"], "grey80")
  Amp_sig_scores_gr      <- Amp_scores_gr[Amp_scores_gr$sig_val_ >= threshold]
  Amp_sig_scores_anno_gr <- scores_anno_gr[unique(S4Vectors::queryHits(
    GenomicAlignments::findOverlaps(scores_anno_gr, Amp_sig_scores_gr)))]
  Amp_sig_anno_ldf <- gr2linear(Amp_sig_scores_anno_gr)

  Del_scores_gr  <- scores_gr[scores_gr$Type == "Del"]
  Del_scores_ldf <- gr2linear(Del_scores_gr)
  Del_scores_ldf$color <- ifelse(Del_scores_ldf$sig_val_ > threshold,
                                 type_colors["Del"], "grey80")
  Del_sig_scores_gr      <- Del_scores_gr[Del_scores_gr$sig_val_ >= threshold]
  Del_sig_scores_anno_gr <- scores_anno_gr[unique(S4Vectors::queryHits(
    GenomicAlignments::findOverlaps(scores_anno_gr, Del_sig_scores_gr)))]
  Del_sig_anno_ldf <- gr2linear(Del_sig_scores_anno_gr)

  # Combined butterfly panel: Del fills left (−x), Amp fills right (+x)
  max_amp <- ceiling(max(Amp_scores_ldf$neg_log10_q) / 0.2) * 0.2
  max_del <- ceiling(max(Del_scores_ldf$neg_log10_q) / 0.2) * 0.2
  amp_breaks <- seq(0, max_amp, by = 0.2)
  del_breaks <- seq(0, max_del, by = 0.2)
  butterfly_breaks <- c(-rev(del_breaks[-1]), amp_breaks)
  butterfly_labels <- formatC(abs(butterfly_breaks), format = "f", digits = 1)

  Gscore_p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept=chr_boundaries_, linetype="dashed",
                        color="grey70", linewidth=0.3) +
    ggplot2::geom_rect(data=Del_scores_ldf,
      ggplot2::aes(ymin=Start, ymax=End, xmin=-neg_log10_q, xmax=0,
                   fill=I(color))) +
    ggplot2::geom_rect(data=Amp_scores_ldf,
      ggplot2::aes(ymin=Start, ymax=End, xmin=0, xmax=neg_log10_q,
                   fill=I(color))) +
    {if (is.null(score_sig_col) || score_sig_col == score_value_col)
       ggplot2::geom_vline(xintercept=c(-threshold, threshold), linetype="dashed",
                           color="grey40")
     else list()} +
    ggplot2::geom_vline(xintercept=0, color="black", linewidth=0.3) +
    ggplot2::scale_y_reverse(limits=c(max(linear_genome$End), 1), expand=c(0,0)) +
    ggplot2::coord_cartesian(ylim=c(1, max(linear_genome$End)),
      xlim=c(-max_del, max_amp), expand=FALSE, clip="on") +
    ggplot2::scale_x_continuous(limits=c(-max_del, max_amp), expand=c(0,0),
      breaks=butterfly_breaks,
      labels=butterfly_labels) +
    ggplot2::labs(x=score_axis_title) +
    ggplot2::theme(panel.grid.major=ggplot2::element_blank(),
                   panel.grid.minor=ggplot2::element_blank(),
                   panel.background=ggplot2::element_blank(),
                   axis.text.y=ggplot2::element_blank(),
                   axis.ticks.y=ggplot2::element_blank(),
                   axis.title.y=ggplot2::element_blank(),
                   plot.margin=ggplot2::margin(0,0,0,0))

  # Gene annotation panel: one colored box per arm-level significant block
  # Layout order (left→right): gene_anno_p | Gscore_p | chr_p | CN_p_body | legend
  blank_p <- ggplot2::ggplot() + ggplot2::theme_void() +
             ggplot2::theme(plot.margin=ggplot2::margin(0,0,0,0))

  if (!is.null(scores_df) && !is.null(scores_anno_df)) {
    # Arm boundaries
    arms_ref_  <- GenVisR::cytoGeno %>% dplyr::filter(genome == genome_)
    arms_ref_$arm <- paste(gsub("chr","",arms_ref_$chrom),
                           substr(arms_ref_$name,1,1), sep="")
    arm_bounds_ <- as.data.frame(arms_ref_ %>% dplyr::group_by(arm) %>%
      dplyr::summarise(chromosome = unique(gsub("chr","",chrom)),
                       arm_start  = min(chromStart)+1,
                       arm_end    = max(chromEnd), .groups="drop"))

    # Convert type_colors to hex for HTML spans
    to_hex_ <- function(col) grDevices::rgb(t(grDevices::col2rgb(col)/255))
    amp_hex_ <- to_hex_(type_colors["Amp"])
    del_hex_ <- to_hex_(type_colors["Del"])

    # Assign arm to each element of a GRanges
    assign_arms_ <- function(gr) {
      chr_ncbi <- gsub("^chr", "", as.character(GenomicRanges::seqnames(gr)),
                       ignore.case=TRUE)
      sv <- GenomicRanges::start(gr); ev <- GenomicRanges::end(gr)
      vapply(seq_along(gr), function(i) {
        idx <- which(arm_bounds_$chromosome == chr_ncbi[i] &
                     arm_bounds_$arm_start  <= ev[i]  &
                     arm_bounds_$arm_end    >= sv[i])
        if (length(idx) == 0L) NA_character_ else arm_bounds_$arm[idx[1]]
      }, character(1))
    }

    # Helper: HTML-colored gene list; word-wrapping handled by geom_textbox width
    fmt_genes_ <- function(genes, hex, per_line) {
      if (length(genes) == 0) return("")
      paste0("<span style='color:", hex, ";'>", paste(genes, collapse=" "), "</span>")
    }

    # Build unified arm blocks (span = union of ALL sig peaks, both directions)
    all_sig_gr  <- c(Amp_sig_scores_gr, Del_sig_scores_gr)
    if (length(all_sig_gr) > 0) {
      all_arm_v   <- assign_arms_(all_sig_gr)
      all_chr_ncbi <- gsub("^chr", "", as.character(GenomicRanges::seqnames(all_sig_gr)),
                           ignore.case=TRUE)
      peak_df_ <- data.frame(
        arm        = all_arm_v,
        chromosome = all_chr_ncbi,
        start      = GenomicRanges::start(all_sig_gr),
        end        = GenomicRanges::end(all_sig_gr),
        stringsAsFactors = FALSE)
      peak_df_ <- peak_df_[!is.na(peak_df_$arm), ]

      if (nrow(peak_df_) > 0) {
        arm_blocks_ <- as.data.frame(peak_df_ %>%
          dplyr::group_by(arm, chromosome) %>%
          dplyr::summarise(block_start=min(start), block_end=max(end), .groups="drop"))
        blocks_gr_  <- df2granges(arm_blocks_, genome=genome_,
                                  seqlevelsStyle=seqlevelsStyle_,
                                  simplified=simplified, xy=xy,
                                  seqnames_col="chromosome",
                                  start_col="block_start", end_col="block_end",
                                  meta_cols="arm")
        blocks_ldf_ <- gr2linear(blocks_gr_)

        # Genes per block (all directions combined)
        hits_all_  <- GenomicAlignments::findOverlaps(scores_anno_gr, blocks_gr_)
        g_by_blk_  <- split(S4Vectors::queryHits(hits_all_),
                             S4Vectors::subjectHits(hits_all_))

        # Which gene indices overlap Amp vs Del sig peaks
        amp_gene_idx_ <- unique(S4Vectors::queryHits(
          GenomicAlignments::findOverlaps(scores_anno_gr, Amp_sig_scores_gr)))
        del_gene_idx_ <- unique(S4Vectors::queryHits(
          GenomicAlignments::findOverlaps(scores_anno_gr, Del_sig_scores_gr)))

        blocks_ldf_$label <- vapply(seq_len(nrow(blocks_ldf_)), function(i) {
          gi <- g_by_blk_[[as.character(i)]]
          if (is.null(gi)) return("")
          amp_genes <- unique(scores_anno_gr$Symbol[gi[gi %in% amp_gene_idx_]])
          del_genes  <- unique(scores_anno_gr$Symbol[gi[gi %in% del_gene_idx_]])
          parts <- c(fmt_genes_(amp_genes, amp_hex_, gene_anno_genes_per_line),
                     fmt_genes_(del_genes, del_hex_, gene_anno_genes_per_line))
          parts <- parts[parts != ""]
          if (length(parts) == 0) "" else paste(parts, collapse="<br>")
        }, character(1))

        # Optionally restrict to enriched arms AND matching direction(s) per arm
        if (isTRUE(gene_anno_only_enriched_arms) &&
            exists("enrich_rects", inherits = FALSE) &&
            !is.null(enrich_rects) && nrow(enrich_rects) > 0 &&
            "arm" %in% colnames(blocks_ldf_)) {
          arm_dirs_ <- lapply(split(enrich_rects$dir, enrich_rects$arm), unique)
          blocks_ldf_$label <- vapply(seq_len(nrow(blocks_ldf_)), function(i) {
            arm_i <- blocks_ldf_$arm[i]
            if (!arm_i %in% names(arm_dirs_)) return("")
            allowed <- arm_dirs_[[arm_i]]
            gi <- g_by_blk_[[as.character(i)]]
            if (is.null(gi)) return("")
            amp_genes <- if ("Amp" %in% allowed)
              unique(scores_anno_gr$Symbol[gi[gi %in% amp_gene_idx_]]) else character(0)
            del_genes <- if ("Del" %in% allowed)
              unique(scores_anno_gr$Symbol[gi[gi %in% del_gene_idx_]]) else character(0)
            parts <- c(fmt_genes_(amp_genes, amp_hex_, gene_anno_genes_per_line),
                       fmt_genes_(del_genes, del_hex_, gene_anno_genes_per_line))
            parts <- parts[parts != ""]
            if (length(parts) == 0) "" else paste(parts, collapse="<br>")
          }, character(1))
        }
        gene_anno_df <- blocks_ldf_[blocks_ldf_$label != "", ]
      } else {
        gene_anno_df <- NULL
      }
    } else {
      gene_anno_df <- NULL
    }

    if (!is.null(gene_anno_df) && nrow(gene_anno_df) > 0) {
      # Sort by genome order (Start ascending = top to bottom on reversed y axis)
      gene_anno_df <- gene_anno_df[order(gene_anno_df$Start), ]

      # Build a deferred-layout grid gTree: at draw time, it knows the panel's
      # physical dimensions and can measure each textbox exactly (anno_textbox-style).
      gene_anno_grob <- gene_anno_textbox_tree(
        gene_anno_df         = gene_anno_df,
        total_len_           = max(linear_genome$End),
        gene_anno_box_width  = gene_anno_box_width,
        anno_score_text_size = anno_score_text_size)
      # Embed via annotation_custom — drawn within the ggplot panel viewport so
      # makeContent sees the panel's physical dimensions at render time.
      gene_anno_p <- ggplot2::ggplot() +
        ggplot2::annotation_custom(gene_anno_grob,
                                    xmin = -Inf, xmax = Inf,
                                    ymin = -Inf, ymax = Inf) +
        ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::theme_void() +
        ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
    } else {
      gene_anno_p <- blank_p
    }
  } else {
    gene_anno_p <- blank_p
  }

  # Layout: gene_anno_p | Gscore_p | chr_p | CN_p_body | legend
  cn_legend <- cowplot::get_legend(CN_p)
  CN_p_body <- CN_p + ggplot2::theme(legend.position="none")

  rw <- c(widths[4], widths[2], chr_strip_width, widths[1])

  if (!is.null(top_right_p)) {
    # Build top and bottom rows separately so we can give the top row an
    # ABSOLUTE height (grid::unit). cowplot::plot_grid only supports relative
    # heights; that mismatches the annotation grob's absolute (cm) internal
    # heights and produces a large gap when the figure is taller than
    # ht_height_cm + 10 cm. gridExtra::arrangeGrob honors unit("cm") so the
    # top row is exactly ht_height_cm tall and sits flush against the body.
    top_row_grid <- cowplot::plot_grid(
      blank_p, blank_p, blank_p, top_right_p,
      nrow=1, ncol=4, rel_widths=rw
    )
    bottom_row_grid <- cowplot::plot_grid(
      gene_anno_p, Gscore_p, chr_p, CN_p_body,
      nrow=1, ncol=4, rel_widths=rw,
      align="h", axis="lr"
    )
    body_grid <- gridExtra::arrangeGrob(
      top_row_grid, grid::nullGrob(), bottom_row_grid,
      ncol=1,
      heights = grid::unit.c(
        grid::unit(ht_height_cm, "cm"),
        grid::unit(2, "mm"),
        grid::unit(1, "null")
      )
    )
    return(cowplot::plot_grid(body_grid, cn_legend, nrow=1,
                              rel_widths=c(sum(rw), 0.5)))
  }
  main_grid <- cowplot::plot_grid(
    gene_anno_p, Gscore_p, chr_p, CN_p_body,
    nrow=1, align="h", axis="tblr",
    rel_widths=rw
  )
  return(cowplot::plot_grid(main_grid, cn_legend, nrow=1,
                            rel_widths=c(sum(rw), 0.5)))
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


#' compute_cn_metrics
#'
#' Compute per-sample copy-number summary metrics from non-allelic (GISTIC2/exomeCN) and
#' optionally allele-specific (Sequenza) segment data.
#'
#' @param nonallelic_segments data.frame. Segments from \code{cnv_assay} (GISTIC2/exomeCN) for
#'   one sample. Required columns: \code{chromosome, start, end, segmean}.
#' @param allelic_segments data.frame or \code{NULL}. Segments from \code{allelic_cnv_assay}
#'   (Sequenza) for one sample. Required columns: \code{chromosome, start, end, CNt, A, B}.
#'   If \code{NULL}, allele-specific metrics (LOH, WGD, scarHRD) are returned as \code{NA}.
#' @param purity numeric. Tumor cellularity (0-1).
#' @param ploidy numeric. Tumor ploidy estimate.
#' @param genome character. Reference genome: \code{"hg19"} or \code{"hg38"}. Used to select
#'   the scarHRD reference (\code{"grch37"} or \code{"grch38"}).
#' @param fga_threshold numeric. Log2 copy-number deviation threshold for FGA. Segments with
#'   \code{|segmean| > fga_threshold} are counted as altered. Default 0.2 (≈15% CN deviation
#'   from diploid). Ref: Mermel et al. 2011 \emph{Genome Biol} (GISTIC2).
#'
#' @details
#' \strong{FGA (Fraction of Genome Altered):} Sum of autosomal segment lengths where
#' \code{|segmean| > fga_threshold} divided by total autosomal segment length. Computed from
#' non-allelic segments. Ref: Mermel et al. 2011 \emph{Genome Biol}.
#'
#' \strong{CIN (Chromosomal Instability):} Count of autosomal segments. Higher segment count
#' reflects more CN breakpoints and greater genomic instability. Computed from non-allelic
#' segments. Ref: Taylor et al. 2018 \emph{Cancer Cell}.
#'
#' \strong{LOH fraction:} Proportion of autosomal genome (weighted by segment length) where
#' the minor allele \code{B = 0}. Requires allelic segments. A segment with \code{B = 0} has
#' completely lost one allele (loss of heterozygosity). Ref: Favero et al. 2015 \emph{Ann Oncol};
#' Carter et al. 2012 \emph{Nat Biotechnol} (ABSOLUTE).
#'
#' \strong{WGD (Whole Genome Doubling):} Inferred as \code{TRUE} when the segment-length-weighted
#' median of the major allele count \code{A} is >= 1.5, OR when \code{ploidy > 2.7}. In a
#' diploid genome the major allele median is 1; after WGD it shifts to >= 2. The 1.5 threshold
#' splits these cleanly. Requires allelic segments. Ref: Bielski et al. 2018 \emph{Nat Genet};
#' Jamal-Hanjani et al. 2017 \emph{NEJM}.
#'
#' \strong{scarHRD:} Homologous recombination deficiency scored as the composite
#' \code{HRD = LST + TNAI + NLOH} where LST = large-scale state transitions (> 10 Mb),
#' TNAI = telomeric allelic imbalance, NLOH = number of LOH regions >= 15 Mb. Computed via
#' the \code{scarHRD} package. Ref: Sztupinszki et al. 2018 \emph{NPJ Breast Cancer}.
#'
#' @return Named list:
#'   \describe{
#'     \item{\code{FGA}}{numeric [0,1]. Fraction of autosomal genome with |segmean| > threshold.}
#'     \item{\code{CIN}}{integer. Autosomal segment count.}
#'     \item{\code{LOH_fraction}}{numeric [0,1] or NA. Fraction of autosomal genome with B = 0.}
#'     \item{\code{WGD}}{logical or NA. TRUE if whole-genome doubling detected.}
#'     \item{\code{scarHRD_score}}{numeric or NA. Composite HRD score.}
#'     \item{\code{scarHRD_LST}}{numeric or NA. Large-scale state transitions.}
#'     \item{\code{scarHRD_TNAI}}{numeric or NA. Telomeric allelic imbalance.}
#'     \item{\code{scarHRD_NLOH}}{numeric or NA. Number of LOH regions >= 15 Mb.}
#'   }
#' @export
#'

compute_cn_metrics <- function(nonallelic_segments,
                               allelic_segments = NULL,
                               purity,
                               ploidy,
                               genome         = c("hg19", "hg38"),
                               fga_threshold  = 0.2) {
  genome <- match.arg(genome)

  # Restrict to autosomes (remove X, Y)
  auto_chrs <- as.character(1:22)
  is_autosomal <- function(chr) {
    gsub("chr", "", chr) %in% auto_chrs
  }

  # --- FGA and CIN from non-allelic segments ---
  auto_segs <- nonallelic_segments[is_autosomal(nonallelic_segments$chromosome), ]
  seg_len   <- auto_segs$end - auto_segs$start + 1
  total_len <- sum(seg_len)

  FGA <- NA_real_
  if (total_len > 0 && "segmean" %in% colnames(auto_segs)) {
    FGA <- sum(seg_len[abs(auto_segs$segmean) > fga_threshold]) / total_len
  }
  CIN <- as.integer(nrow(auto_segs))

  # Defaults for allele-specific metrics
  LOH_fraction  <- NA_real_
  WGD           <- NA
  scarHRD_score <- NA_real_
  scarHRD_LST   <- NA_real_
  scarHRD_TNAI  <- NA_real_
  scarHRD_NLOH  <- NA_real_

  if (!is.null(allelic_segments) && nrow(allelic_segments) > 0) {
    auto_allelic  <- allelic_segments[is_autosomal(allelic_segments$chromosome), ]
    allelic_len   <- auto_allelic$end - auto_allelic$start + 1
    allelic_total <- sum(allelic_len)

    # --- LOH fraction ---
    if (allelic_total > 0 && "B" %in% colnames(auto_allelic)) {
      LOH_fraction <- sum(allelic_len[auto_allelic$B == 0]) / allelic_total
    }

    # --- WGD: segment-length-weighted median of major allele A ---
    if ("A" %in% colnames(auto_allelic) && allelic_total > 0) {
      ord    <- order(auto_allelic$A)
      a_ord  <- auto_allelic$A[ord]
      w_ord  <- allelic_len[ord]
      cumw   <- cumsum(w_ord) / sum(w_ord)
      wmed_A <- a_ord[which.min(abs(cumw - 0.5))]
      WGD    <- (wmed_A >= 1.5) || (ploidy > 2.7)
    }

    # --- scarHRD ---
    if (all(c("CNt", "A", "B") %in% colnames(auto_allelic))) {
      genome_ref <- if (genome == "hg19") "grch37" else "grch38"
      seg_df <- data.frame(
        SampleID = "sample",
        chr      = auto_allelic$chromosome,
        start    = auto_allelic$start,
        end      = auto_allelic$end,
        total_cn = auto_allelic$CNt,
        major_cn = auto_allelic$A,
        minor_cn = auto_allelic$B,
        stringsAsFactors = FALSE
      )
      hrd_res <- tryCatch(
        scarHRD::scarHRD(seg_df, reference = genome_ref, seqz = FALSE),
        error = function(e) {
          warning("scarHRD failed for this sample: ", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(hrd_res) && nrow(hrd_res) > 0) {
        scarHRD_score <- hrd_res[1, "HRD"]
        scarHRD_LST   <- hrd_res[1, "LST"]
        scarHRD_TNAI  <- hrd_res[1, "Telomeric.AI"]
        scarHRD_NLOH  <- hrd_res[1, "HRD-LOH"]
      }
    }
  }

  list(
    FGA          = FGA,
    CIN          = CIN,
    LOH_fraction = LOH_fraction,
    WGD          = WGD,
    scarHRD_score = scarHRD_score,
    scarHRD_LST   = scarHRD_LST,
    scarHRD_TNAI  = scarHRD_TNAI,
    scarHRD_NLOH  = scarHRD_NLOH
  )
}


#' compute_arm_cn
#'
#' Compute arm-level copy-number state for one sample by intersecting segments with
#' chromosome arm boundaries from \code{GenVisR::cytoGeno}.
#'
#' @param segments data.frame. CN segments for one sample. Required columns:
#'   \code{chromosome, start, end, CNt}. Can be from \code{allelic_cnv_assay} or
#'   \code{cnv_assay} (use \code{segmean} column if \code{CNt} is absent).
#' @param ploidy numeric. Tumor ploidy, used to classify arms as gain/loss/neutral.
#' @param genome character. Reference genome: \code{"hg19"} or \code{"hg38"}.
#'   Selects the appropriate \code{GenVisR::cytoGeno} centromere/arm table.
#'
#' @details
#' Arm boundaries are extracted from \code{GenVisR::cytoGeno} using the same construction as
#' \code{ggarms()}: arm ID = \code{paste(gsub("chr","",chrom), substr(name,1,1), sep="")}.
#' For each arm, a segment-length-weighted mean \code{CNt} is computed over all segments
#' overlapping that arm (clipped to arm boundaries). Arms are classified as:
#' \itemize{
#'   \item \code{"gain"}: weighted mean CNt > ploidy + 0.5
#'   \item \code{"loss"}: weighted mean CNt < ploidy - 0.5
#'   \item \code{"neutral"}: otherwise
#' }
#' Arms with no overlapping segments receive \code{NA}.
#'
#' @return data.frame with columns \code{arm} (e.g. \code{"1p"}, \code{"2q"}),
#'   \code{mean_CNt} (weighted mean total copy number), and \code{CN_state}
#'   (\code{"gain"}, \code{"loss"}, or \code{"neutral"}).
#' @export
#'

compute_arm_cn <- function(segments, ploidy, genome = c("hg19", "hg38")) {
  genome_ <- match.arg(genome)

  # Build arm reference from GenVisR::cytoGeno (same pattern as ggarms())
  cyto <- GenVisR::cytoGeno[GenVisR::cytoGeno$genome == genome_, ]
  cyto[["arm"]] <- paste(gsub("chr", "", cyto[["chrom"]]),
                         substr(cyto[["name"]], 1, 1), sep = "")
  arms_ref <- do.call(rbind, lapply(split(cyto, cyto$arm), function(x) {
    data.frame(
      arm       = x$arm[1],
      chromosome = gsub("chr", "", x$chrom[1]),
      arm_start = min(x$chromStart) + 1,
      arm_end   = max(x$chromEnd),
      stringsAsFactors = FALSE
    )
  }))
  # Keep autosomes only
  auto_chrs <- as.character(1:22)
  arms_ref  <- arms_ref[arms_ref$chromosome %in% auto_chrs, ]

  # Normalise chromosome column in segments (strip "chr" prefix if present)
  segs <- segments
  segs$chromosome <- gsub("chr", "", segs$chromosome)
  segs <- segs[segs$chromosome %in% auto_chrs, ]

  # Weighted mean CNt per arm
  arm_results <- lapply(1:nrow(arms_ref), function(i) {
    chr_i <- arms_ref$chromosome[i]
    s_i   <- arms_ref$arm_start[i]
    e_i   <- arms_ref$arm_end[i]
    ov    <- segs[segs$chromosome == chr_i & segs$end >= s_i & segs$start <= e_i, ]
    if (nrow(ov) == 0) {
      return(data.frame(arm = arms_ref$arm[i], mean_CNt = NA_real_,
                        CN_state = NA_character_, stringsAsFactors = FALSE))
    }
    clip_start <- pmax(ov$start, s_i)
    clip_end   <- pmin(ov$end, e_i)
    clip_len   <- clip_end - clip_start + 1
    w_mean     <- sum(ov$CNt * clip_len) / sum(clip_len)
    state      <- ifelse(w_mean > ploidy + 0.5, "gain",
                  ifelse(w_mean < ploidy - 0.5, "loss", "neutral"))
    data.frame(arm = arms_ref$arm[i], mean_CNt = w_mean,
               CN_state = state, stringsAsFactors = FALSE)
  })

  do.call(rbind, arm_results)
}
