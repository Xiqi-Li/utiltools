
#' fusion2cff
#'
#' annotate, filter fusions and prepare input for cff
#'
#' @param fusions data.frame. fusion data.frame, currently only cover four algorithm:"FUSIONMAP","TOPHATFUSION","MAPSPLICE","DEFUSE"
#' @param gene_annotations data.frame. gene function annotation data.frame.
#' @param TCGA_fusions data.frame. TCGA fusions data.frame.
#' @param cancer_type character.cancer type as TCGA, like "BRCA"
#' @param disease character.
#' @param cff_file character. cff file
#' @param clean_samples character. clean samples not through filters.
#' @param TCGA_fusion_filter logic. if TRUE, data filtered with model from TCGA fusions.
#' @param binom_pvalue_cutoff numeric. binomial test pvalue cutoff, used to select TCGA compatible fusions.
#' @param nonoverlap_sample_pct_cutoff numeric.
#' @param n_sample_filter logic. fusion found in at least n samples
#' @param n_sample_cutoff numeric. cutoff for fusion found in at least n samples
#' @param n_call_filter logic. fusion found with at least n call algorithm.
#' @param n_call_cutoff numeric. cutoff for fusion found with at least n algorithm.
#' @param multiple_mapping_filter logic. filter multiple mapping fusions.
#' @param keep_best_mapping logic. for multiple mapping fusions,keep the best mapping one, or just remove it.
#' @param read_filter logic. fusion with support read
#' @param split_read_cutoff numeric. fusion with at least split_read_cutoff support split read
#' @param span_read_cutoff numeric. fusion with at least span_read_cutoff support split read
#' @param gap_filter logic. filter according to the gap between two fusion mate.
#' @param gap_cutoff numeric. fusion with at least gap_cutoff gap.
#' @param gene_fun_filter logic. filter according to the gene function of fusion mates.
#'
#' @return data.frame. filtered fusions.
#' @export
#'
fusion2cff<-function(fusions,gene_annotations,TCGA_fusions=TCGA_fusions,cancer_type="ALL",disease="UNKNOWN",cff_file="fusion.cff",clean_samples=NULL,TCGA_fusion_filter=F,binom_pvalue_cutoff=0,nonoverlap_sample_pct_cutoff=0.1,n_sample_filter=F,n_sample_cutoff=2,n_call_filter=F,n_call_cutoff=2,multiple_mapping_filter=F,keep_best_mapping=T,read_filter,split_read_cutoff=5,span_read_cutoff=2,gap_filter=F,gap_cutoff=200000,gene_fun_filter=F){
  Genes1_splits_count<-sapply(fusions$Genes1,function(gene){length(unlist(strsplit(gene,",")))})
  Genes1_splits<-unname(unlist(sapply(fusions$Genes1,function(gene){unlist(strsplit(gene,","))})))
  fusions<-fusions[rep(1:nrow(fusions),unname(Genes1_splits_count)),]
  fusions$Genes1_<-Genes1_splits

  Genes2_splits_count<-sapply(fusions$Genes2,function(gene){length(unlist(strsplit(gene,",")))})
  Genes2_splits<-unname(unlist(sapply(fusions$Genes2,function(gene){unlist(strsplit(gene,","))})))
  fusions<-fusions[rep(1:nrow(fusions),unname(Genes2_splits_count)),]
  fusions$Genes2_<-Genes2_splits

  fusions$Genes1_Fun<-ifelse(fusions$Genes1 %in% gene_annotations$Gene_Symbol,gene_annotations$Function[match(fusions$Genes1,gene_annotations$Gene_Symbol)],"")
  fusions$Genes2_Fun<-ifelse(fusions$Genes2 %in% gene_annotations$Gene_Symbol,gene_annotations$Function[match(fusions$Genes2,gene_annotations$Gene_Symbol)],"")

  fusions$split_cnt=-1
  fusion_methods<-unique(fusions$Fusion_Method)
  if("FUSIONMAP" %in% fusion_methods){
    fusions$split_cnt[fusions$Fusion_Method=="FUSIONMAP"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="FUSIONMAP"],gregexpr("(?<=UniqCutPosCount=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="FUSIONMAP"],perl = T))))
  }
  if("TOPHATFUSION" %in% fusion_methods){
    fusions$split_cnt[fusions$Fusion_Method=="TOPHATFUSION"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="TOPHATFUSION"],gregexpr("(?<=splitReads=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="TOPHATFUSION"],perl = T))))
  }
  if("MAPSPLICE" %in% fusion_methods){
    fusions$split_cnt[fusions$Fusion_Method=="MAPSPLICE"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="MAPSPLICE"],gregexpr("(?<=uniqReadCount=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="MAPSPLICE"],perl = T))))
  }
  if("DEFUSE" %in% fusion_methods){
    fusions$split_cnt[fusions$Fusion_Method=="DEFUSE"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="DEFUSE"],gregexpr("(?<=splitrcnt=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="DEFUSE"],perl = T))))
  }
  if("LUMPY" %in% fusion_methods){
    fusions$split_cnt[fusions$Fusion_Method=="LUMPY"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="LUMPY"],gregexpr("(?<=SR=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="LUMPY"],perl = T))))
  }

  stopifnot("There is NA value in split_cnt"=all(!is.na(fusions$split_cnt)))

  fusions$span_cnt=-1
  if("FUSIONMAP" %in% fusion_methods){
    fusions$span_cnt[fusions$Fusion_Method=="FUSIONMAP"]=-1
  }
  if("TOPHATFUSION" %in% fusion_methods){
    fusions$span_cnt[fusions$Fusion_Method=="TOPHATFUSION"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="TOPHATFUSION"],gregexpr("(?<=spanMates=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="TOPHATFUSION"],perl = T))))
  }
  if("MAPSPLICE" %in% fusion_methods){
    fusions$span_cnt[fusions$Fusion_Method=="MAPSPLICE"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="MAPSPLICE"],gregexpr("(?<=uniqPairedReadCount=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="MAPSPLICE"],perl = T))))
  }
  if("DEFUSE" %in% fusion_methods){
    fusions$span_cnt[fusions$Fusion_Method=="DEFUSE"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="DEFUSE"],gregexpr("(?<=spancnt=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="DEFUSE"],perl = T))))
  }
  if("LUMPY" %in% fusion_methods){
    fusions$span_cnt[fusions$Fusion_Method=="LUMPY"]<-as.numeric(unlist(regmatches(fusions$MethodEvidence[fusions$Fusion_Method=="LUMPY"],gregexpr("(?<=PE=)[[:digit:]]+",fusions$MethodEvidence[fusions$Fusion_Method=="LUMPY"],perl = T))))
  }

  stopifnot("There is NA value in span_cnt"=all(!is.na(fusions$span_cnt)))
  fusions<-fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::mutate(n_methods=length(unique(Fusion_Method)))
  fusions<-fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::mutate(n_sample=length(unique(Sample_ID)))
  fusions<-fusions %>% dplyr::group_by(Genes1,Sample_ID) %>% dplyr::mutate(Genes1_multiple_mapping=dplyr::n())
  fusions<-fusions %>% dplyr::group_by(Genes2,Sample_ID) %>% dplyr::mutate(Genes2_multiple_mapping=dplyr::n())
  fusions$multiple_mapping<-ifelse(fusions$Genes1_multiple_mapping>=fusions$Genes2_multiple_mapping,fusions$Genes1_multiple_mapping,fusions$Genes2_multiple_mapping)
  fusions$gap<-ifelse(fusions$Chr1==fusions$Chr2,abs(fusions$Pos1-fusions$Pos2),Inf)

  if(multiple_mapping_filter){
    fusions_single_mapping<-fusions[fusions$multiple_mapping==1,]
    if(keep_best_mapping){
      fusions_multiple_mapping<-fusions[fusions$multiple_mapping>1,]
      fusions_multiple_mapping<-fusions_multiple_mapping %>% dplyr::group_by(Genes1,Sample_ID,Fusion_Method) %>% dplyr::filter((split_cnt+span_cnt)==max(split_cnt+span_cnt))
      fusions_multiple_mapping<-fusions_multiple_mapping %>% dplyr::group_by(Genes2,Sample_ID,Fusion_Method) %>% dplyr::filter((split_cnt+span_cnt)==max(split_cnt+span_cnt))
      fusions<-rbind(fusions_single_mapping,fusions_multiple_mapping[,colnames(fusions_single_mapping)])
    } else {
      fusions<-fusions_single_mapping
    }
  }
  fusions<-fusions[!duplicated(fusions[,c("Sample_ID","Fusion_Method","Genes1","Genes2")]),]
  gene_freq_table<-round(table(c(fusions$Genes1,fusions$Genes2))/length(unique(fusions$Fusion_Method)),1)
  fusion_freq_table<-round(table(paste(fusions$Genes1,fusions$Genes2))/length(unique(fusions$Fusion_Method)),1)

  fusions$Gene1_Freq<-gene_freq_table[fusions$Genes1]
  fusions$Gene2_Freq<-gene_freq_table[fusions$Genes2]
  fusions$total_n_Genes12<-2*nrow(fusions)

  fusions$Fusion_Freq<-fusion_freq_table[paste(fusions$Genes1,fusions$Genes2)]
  fusions$total_n_fusions<-nrow(fusions)
  fusions$total_n_sample<-length(unique(fusions$Sample_ID))

  if(!missing(TCGA_fusions)){
    if(cancer_type!="ALL"){
      TCGA_cancerspecific_fusions<-TCGA_fusions[TCGA_fusions$Cancertype==cancer_type,]
      TCGA_cancerspecific_gene_freq_table<-round(table(c(TCGA_cancerspecific_fusions$Genes1,TCGA_cancerspecific_fusions$Genes2)),1)
      TCGA_cancerspecific_gene_freq_table<-TCGA_cancerspecific_gene_freq_table[names(TCGA_cancerspecific_gene_freq_table)!="NA"]
      TCGA_cancerspecific_hotgenes<-names(TCGA_cancerspecific_gene_freq_table)[TCGA_cancerspecific_gene_freq_table>=qexp(0.95,rate=EnvStats::eexp(as.numeric(TCGA_cancerspecific_gene_freq_table))$parameters["rate"])]

      TCGA_cancerspecific_fusion_freq_table<-round(table(paste(TCGA_cancerspecific_fusions$Genes1,TCGA_cancerspecific_fusions$Genes2)),1)
      TCGA_cancerspecific_fusion_freq_table<-TCGA_cancerspecific_fusion_freq_table[names(TCGA_cancerspecific_fusion_freq_table)!="NA NA"]
      TCGA_cancerspecific_hotfusions<-names(TCGA_cancerspecific_fusion_freq_table)[TCGA_cancerspecific_fusion_freq_table>=qexp(0.95,rate=EnvStats::eexp(as.numeric(TCGA_cancerspecific_fusion_freq_table))$parameters["rate"])]

      fusions$TCGA_cancerspecific_Gene1_Freq<-TCGA_cancerspecific_gene_freq_table[fusions$Genes1]
      fusions$TCGA_cancerspecific_Gene1_isHot<-ifelse(fusions$Genes1 %in% TCGA_cancerspecific_hotgenes,"Yes","No")
      fusions$TCGA_cancerspecific_Gene2_Freq<-TCGA_cancerspecific_gene_freq_table[fusions$Genes2]
      fusions$TCGA_cancerspecific_Gene2_isHot<-ifelse(fusions$Genes2 %in% TCGA_cancerspecific_hotgenes,"Yes","No")
      fusions$total_n_TCGA_cancerspecific_Genes12<-2*nrow(TCGA_cancerspecific_fusions)
      fusions$TCGA_cancerspecific_Fusion_Freq<-TCGA_cancerspecific_fusion_freq_table[paste(fusions$Genes1,fusions$Genes2)]
      fusions$TCGA_cancerspecific_Fusion_isHot<-ifelse(paste(fusions$Genes1,fusions$Genes2) %in% TCGA_cancerspecific_hotfusions,"Yes","No")
      fusions$TCGA_cancerspecific_total_n_fusions<-nrow(TCGA_cancerspecific_fusions)
      fusions$TCGA_cancerspecific_total_n_sample<-length(unique(TCGA_cancerspecific_fusions$Sample_ID))

      TCGA_noncancerspecific_fusions<-TCGA_fusions[TCGA_fusions$Cancertype!=cancer_type,]
      TCGA_noncancerspecific_gene_freq_table<-round(table(c(TCGA_noncancerspecific_fusions$Genes1,TCGA_noncancerspecific_fusions$Genes2)),1)
      TCGA_noncancerspecific_gene_freq_table<-TCGA_noncancerspecific_gene_freq_table[names(TCGA_noncancerspecific_gene_freq_table)!="NA"]
      TCGA_noncancerspecific_hotgenes<-names(TCGA_noncancerspecific_gene_freq_table)[TCGA_noncancerspecific_gene_freq_table>=qexp(0.99,rate=EnvStats::eexp(as.numeric(TCGA_noncancerspecific_gene_freq_table))$parameters["rate"])]

      TCGA_noncancerspecific_fusion_freq_table<-round(table(paste(TCGA_noncancerspecific_fusions$Genes1,TCGA_noncancerspecific_fusions$Genes2)),1)
      TCGA_noncancerspecific_fusion_freq_table<-TCGA_noncancerspecific_fusion_freq_table[names(TCGA_noncancerspecific_fusion_freq_table)!="NA NA"]
      TCGA_noncancerspecific_hotfusions<-names(TCGA_noncancerspecific_fusion_freq_table)[TCGA_noncancerspecific_fusion_freq_table>=qexp(0.95,rate=EnvStats::eexp(as.numeric(TCGA_noncancerspecific_fusion_freq_table))$parameters["rate"])]

      TCGA_cancerspecific_fusion_frequence<-TCGA_cancerspecific_fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::summarise(n_sample=dplyr::n())
      TCGA_cancerspecific_fusion_frequence$total_sample<-length(unique(TCGA_cancerspecific_fusions$Sample_ID))
      TCGA_noncancerspecific_fusion_frequence<-TCGA_noncancerspecific_fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::summarise(n_sample=dplyr::n())
      TCGA_noncancerspecific_fusion_frequence$total_sample<-length(unique(TCGA_noncancerspecific_fusions$Sample_ID))
      TCGA_fusion_frequence<-rbind(TCGA_cancerspecific_fusion_frequence,TCGA_noncancerspecific_fusion_frequence[!(paste(TCGA_noncancerspecific_fusion_frequence$Genes1,TCGA_noncancerspecific_fusion_frequence$Genes2) %in% paste(TCGA_cancerspecific_fusion_frequence$Genes1,TCGA_cancerspecific_fusion_frequence$Genes2)),])
      fusion_frequence<-fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::summarise(n_sample=length(unique(Sample_ID)))
      fusion_frequence$total_sample<-length(unique(fusions$Sample_ID))
      fusion_frequence<-fusion_frequence[paste(fusion_frequence$Genes1,fusion_frequence$Genes2,sep="_") %in% paste(TCGA_fusion_frequence$Genes1,TCGA_fusion_frequence$Genes2,sep="_"),]
      fusion_frequence$n_sample_TCGA<-TCGA_fusion_frequence$n_sample[match(paste(fusion_frequence$Genes1,fusion_frequence$Genes2,sep="_"),paste(TCGA_fusion_frequence$Genes1,TCGA_fusion_frequence$Genes2,sep="_"))]
      fusion_frequence$total_sample_TCGA<-TCGA_fusion_frequence$total_sample[match(paste(fusion_frequence$Genes1,fusion_frequence$Genes2,sep="_"),paste(TCGA_fusion_frequence$Genes1,TCGA_fusion_frequence$Genes2,sep="_"))]
      fusion_frequence$pvalue<-apply(fusion_frequence,1,function(row){test<-binom.test(x=as.numeric(row["n_sample"]),n=as.numeric(row["total_sample"]),p=as.numeric(row["n_sample_TCGA"])/as.numeric(row["total_sample_TCGA"]),alternative = "greater");return(test$p.value)})
      fusion_frequence$binom_adjpvalue<-p.adjust(fusion_frequence$pvalue,method = "bonferroni")
      binom_adjpvalue=fusion_frequence[["binom_adjpvalue"]]
      names(binom_adjpvalue)<-paste(fusion_frequence$Genes1,fusion_frequence$Genes2)


      fusions$TCGA_noncancerspecific_Gene1_Freq<-TCGA_noncancerspecific_gene_freq_table[fusions$Genes1]
      fusions$TCGA_noncancerspecific_Gene1_isHot<-ifelse(fusions$Genes1 %in% TCGA_noncancerspecific_hotgenes,"Yes","No")
      fusions$TCGA_noncancerspecific_Gene2_Freq<-TCGA_noncancerspecific_gene_freq_table[fusions$Genes2]
      fusions$TCGA_noncancerspecific_Gene2_isHot<-ifelse(fusions$Genes2 %in% TCGA_noncancerspecific_hotgenes,"Yes","No")
      fusions$total_n_TCGA_noncancerspecific_Genes12<-2*nrow(TCGA_noncancerspecific_fusions)
      fusions$TCGA_noncancerspecific_Fusion_Freq<-TCGA_noncancerspecific_fusion_freq_table[paste(fusions$Genes1,fusions$Genes2)]
      fusions$TCGA_noncancerspecific_Fusion_isHot<-ifelse(paste(fusions$Genes1,fusions$Genes2) %in% TCGA_noncancerspecific_hotfusions,"Yes","No")
      fusions$TCGA_noncancerspecific_total_n_fusions<-nrow(TCGA_noncancerspecific_fusions)
      fusions$TCGA_noncancerspecific_total_n_sample<-length(unique(TCGA_noncancerspecific_fusions$Sample_ID))
      fusions$binom_adjpvalue=binom_adjpvalue[paste(fusions$Genes1,fusions$Genes2)]
    } else {
      TCGA_gene_freq_table<-round(table(c(TCGA_fusions$Genes1,TCGA_fusions$Genes2)),1)
      TCGA_gene_freq_table<-TCGA_gene_freq_table[names(TCGA_gene_freq_table)!="NA"]
      TCGA_hotgenes<-names(TCGA_gene_freq_table)[TCGA_gene_freq_table>=qexp(0.95,rate=EnvStats::eexp(as.numeric(TCGA_gene_freq_table))$parameters["rate"])]

      TCGA_fusion_freq_table<-round(table(paste(TCGA_fusions$Genes1,TCGA_fusions$Genes2)),1)
      TCGA_fusion_freq_table<-TCGA_fusion_freq_table[names(TCGA_fusion_freq_table)!="NA NA"]
      TCGA_hotfusions<-names(TCGA_fusion_freq_table)[TCGA_fusion_freq_table>=qexp(0.95, rate=EnvStats::eexp(as.numeric(TCGA_fusion_freq_table))$parameters["rate"])]

      TCGA_fusion_frequence<-TCGA_fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::summarise(n_sample=dplyr::n())
      TCGA_fusion_frequence$total_sample<-length(unique(TCGA_fusions$Sample_ID))
      fusion_frequence<-fusions %>% dplyr::group_by(Genes1,Genes2) %>% dplyr::summarise(n_sample=length(unique(Sample_ID)))
      fusion_frequence$total_sample<-length(unique(fusions$Sample_ID))
      fusion_frequence<-fusion_frequence[paste(fusion_frequence$Genes1,fusion_frequence$Genes2,sep="_") %in% paste(TCGA_fusion_frequence$Genes1,TCGA_fusion_frequence$Genes2,sep="_"),]
      fusion_frequence$n_sample_TCGA<-TCGA_fusion_frequence$n_sample[match(paste(fusion_frequence$Genes1,fusion_frequence$Genes2,sep="_"),paste(TCGA_fusion_frequence$Genes1,TCGA_fusion_frequence$Genes2,sep="_"))]
      fusion_frequence$total_sample_TCGA<-TCGA_fusion_frequence$total_sample[match(paste(fusion_frequence$Genes1,fusion_frequence$Genes2,sep="_"),paste(TCGA_fusion_frequence$Genes1,TCGA_fusion_frequence$Genes2,sep="_"))]
      fusion_frequence$pvalue<-apply(fusion_frequence,1,function(row){test<-binom.test(x=as.numeric(row["n_sample"]),n=as.numeric(row["total_sample"]),p=as.numeric(row["n_sample_TCGA"])/as.numeric(row["total_sample_TCGA"]),alternative = "greater");return(test$p.value)})
      fusion_frequence$binom_adjpvalue<-p.adjust(fusion_frequence$pvalue,method = "bonferroni")
      binom_adjpvalue=fusion_frequence[["binom_adjpvalue"]]
      names(binom_adjpvalue)<-paste(fusion_frequence$Genes1,fusion_frequence$Genes2)

      fusions$TCGA_Gene1_Freq<-TCGA_gene_freq_table[fusions$Genes1]
      fusions$TCGA_Gene1_isHot<-ifelse(fusions$Genes1 %in% TCGA_hotgenes,"Yes","No")
      fusions$TCGA_Gene2_Freq<-TCGA_gene_freq_table[fusions$Genes2]
      fusions$TCGA_nGene2_isHot<-ifelse(fusions$Genes2 %in% TCGA_hotgenes,"Yes","No")
      fusions$total_n_TCGA_Genes12<-2*nrow(TCGA_fusions)
      fusions$TCGA_Fusion_Freq<-TCGA_fusion_freq_table[paste(fusions$Genes1,fusions$Genes2)]
      TCGA_hotfusions<-names(TCGA_fusion_freq_table)[TCGA_fusion_freq_table>=qexp(0.95,rate=EnvStats::eexp(as.numeric(TCGA_fusion_freq_table))$parameters["rate"])]
      fusions$TCGA_Fusion_isHot<-ifelse(paste(fusions$Genes1,fusions$Genes2) %in% TCGA_hotfusions,"Yes","No")
      fusions$TCGA_total_n_fusions<-nrow(TCGA_fusions)
      fusions$TCGA_total_n_sample<-length(unique(TCGA_fusions$Sample_ID))
      fusions$binom_adjpvalue=binom_adjpvalue[paste(fusions$Genes1,fusions$Genes2)]
    }
  }
  if(!is.null(clean_samples)){
    clean_fusions<-fusions[fusions[["Sample_ID"]] %in% clean_samples,]
    fusions<-fusions[!(fusions[["Sample_ID"]] %in% clean_samples),]
  }
  fusions_overlapwithTCGA<-fusions[!is.na(fusions$binom_adjpvalue),]
  fusions_nonoverlapwithTCGA<-fusions[is.na(fusions$binom_adjpvalue),]

  if(TCGA_fusion_filter){
    fusions_overlapwithTCGA<-fusions_overlapwithTCGA[fusions_overlapwithTCGA$binom_adjpvalue>binom_pvalue_cutoff,]
    fusions_nonoverlapwithTCGA<-fusions_nonoverlapwithTCGA[fusions_nonoverlapwithTCGA$n_sample<=(nonoverlap_sample_pct_cutoff*length(unique(fusions$Sample_ID))),]
  }

  if(n_call_filter){
    fusions_nonoverlapwithTCGA<-fusions_nonoverlapwithTCGA[fusions_nonoverlapwithTCGA$n_methods>=n_call_cutoff,]
  }

  if(n_sample_filter){
    fusions_nonoverlapwithTCGA<-fusions_nonoverlapwithTCGA[fusions_nonoverlapwithTCGA$n_sample>=n_sample_cutoff,]
  }
  if(read_filter){
    fusions_nonoverlapwithTCGA<-fusions_nonoverlapwithTCGA[ifelse(fusions_nonoverlapwithTCGA$Fusion_Method=="FUSIONMAP",fusions_nonoverlapwithTCGA$split_cnt>split_read_cutoff,(fusions_nonoverlapwithTCGA$split_cnt>split_read_cutoff &fusions_nonoverlapwithTCGA$span_cnt>span_read_cutoff)),]
  }
  fusions<-rbind(fusions_overlapwithTCGA,fusions_nonoverlapwithTCGA)
  if(gap_filter){
    fusions<-fusions[fusions$gap>=gap_cutoff,]
  }
  if(gene_fun_filter){
    fusions<-fusions[fusions$Genes1_Fun!="" | fusions$Genes2_Fun!="",]
  }
  if(!is.null(clean_samples)){
    fusions<-rbind(fusions,clean_fusions)
  }
  chr1<-fusions$Chr1
  pos1<-fusions$Pos1
  strand1<-substr(fusions$dir12,1,1)
  chr2<-fusions$Chr2
  pos2<-fusions$Pos2
  strand2<-substr(fusions$dir12,2,2)
  library="RNA"
  sample_name=fusions$Sample_ID
  sample_type="Tumor"
  disease=disease
  tool=tolower(fusions$Fusion_Method)
  split_cnt<-fusions$split_cnt
  span_cnt=fusions$span_cnt
  t_gene1=fusions$Genes1
  t_area1=NA
  t_gene2=fusions$Genes2
  t_area2=NA
  cff<-data.frame(
    chr1=gsub("chr","",chr1),
    pos1=pos1,
    strand1=strand1,
    chr2=gsub("chr","",chr2),
    pos2=pos2,
    strand2=strand2,
    library=library,
    sample_name=sample_name,
    sample_type=sample_type,
    disease=disease,
    tool=tool,
    split_cnt=split_cnt,
    span_cnt=span_cnt,
    t_gene1=t_gene1,
    t_area1=t_area1,
    t_gene2=t_gene2,
    t_area2=t_area2
  )
  write.table(cff,cff_file,col.names =F,row.names = F,sep="\t",quote=F)
  return(fusions)
}



#' fusionPlot
#'
#' plot fusion figure
#'
#' @param fusions data.frame. fusions data from fusion2cff
#' @param top_filter numeric. top fusions number.
#' @param top_anno HeatmapAnnotation. top annotation for fusion plot.
#' @param top_anno_sample_order character. sample order consistent with top_anno
#' @param type_col character. color for fusion svType.
#' @param sample_order character. parameter passed to ComplexHeatmap::oncoprint.
#' @param annotate_frequence logic. whether mark fusion number of callers
#' @param output_dir character. output directory.
#' @param ... list. parameter passed to ComplexHeatmap::oncoprint.
#'
#' @return list. fusion plot and underlying data frame.
#' @export
#'

fusionPlot<-function(fusions,top_filter=30L,top_anno,top_anno_sample_order,type_col=NULL,sample_order=NULL,annotate_frequence=T,output_dir,...){
  palette30<-c("#000080","#0000ff","#008000","#008b8b","#00ff00","#00ff7f","#00ffff","#1e90ff","#4682b4","#483d8b","#556b2f","#696969","#7b68ee","#7f0000","#8b008b","#8fbc8f","#90ee90","#adff2f","#d2691e","#d3d3d3","#daa520","#db7093","#dc143c","#e9967a","#ee82ee","#f0e68c","#ff0000","#ff00ff","#ff1493","#ffff54")
  fusions$Fusion_ID<-paste(fusions[["Genes1"]],fusions[["dir12"]],fusions[["Genes2"]],sep=" ")
  fusions_svtype_matrix<-tidyr::pivot_wider(fusions,id_cols = c("Fusion_ID"),names_from = c("Sample_ID"),values_from = c("svType"),values_fill = NA,values_fn = function(l){ifelse(length(l)>1,unique(l),ifelse(length(l)==0,NA,l))})
  fusions_svtype_matrix<-set_column_as_rownames(as.data.frame(fusions_svtype_matrix),"Fusion_ID")[,top_anno_sample_order]
  top_filter<-min(c(nrow(fusions_svtype_matrix),top_filter))
  if(is.integer(top_filter)){
    top_mutated_genes<-rownames(fusions_svtype_matrix)[order(rowSums(!is.na(fusions_svtype_matrix)),decreasing = T)][1:top_filter]
  } else{
    top_mutated_genes<-rownames(fusions_svtype_matrix)[(rowSums(!is.na(fusions_svtype_matrix))/ncol(fusions_svtype_matrix))>=top_filter]
  }
  fusions_svtype_matrix<-fusions_svtype_matrix[top_mutated_genes,]

  fusions_frequence_matrix<-tidyr::pivot_wider(fusions,id_cols = c("Fusion_ID"),names_from = c("Sample_ID"),values_from = c("svType"),values_fill = NA,values_fn = function(l){ifelse(length(l)>0,length(l),NA)})
  fusions_frequence_matrix<-set_column_as_rownames(as.data.frame(fusions_frequence_matrix),"Fusion_ID")[rownames(fusions_svtype_matrix),top_anno_sample_order]
  fusions_frequence_matrix<-fusions_frequence_matrix[top_mutated_genes,]

  fusions_caller_matrix<-tidyr::pivot_wider(fusions,id_cols = c("Fusion_ID"),names_from = c("Fusion_Method"),values_from = c("svType"),values_fill = NA,values_fn = function(l){ifelse(length(l)>0,"Called",NA)})
  fusions_caller_matrix<-set_column_as_rownames(as.data.frame(fusions_caller_matrix),"Fusion_ID")[rownames(fusions_svtype_matrix),]
  fusions_caller_matrix<-fusions_caller_matrix[top_mutated_genes,]

  fusions_genefunction_matrix<-fusions[,c("Fusion_ID","Genes1_Fun","Genes2_Fun")]
  fusions_genefunction_matrix$Genes1_Fun[fusions_genefunction_matrix$Genes1_Fun==""]<-"NOT_Classified"
  fusions_genefunction_matrix$Genes2_Fun[fusions_genefunction_matrix$Genes2_Fun==""]<-"NOT_Classified"
  fusions_genefunction_matrix<-fusions_genefunction_matrix[!duplicated(fusions_genefunction_matrix),]
  fusions_genefunction_matrix<-set_column_as_rownames(as.data.frame(fusions_genefunction_matrix),"Fusion_ID")[rownames(fusions_svtype_matrix),]
  fusions_genefunction_matrix<-fusions_genefunction_matrix[top_mutated_genes,]

  if(is.null(type_col)){
    fusion_types=unique(fusions$svType)
    type_col<-c("red","blue","green","yellow")
    names(type_col)<-fusion_types
  }
  bg_color="#dcdedc"

  genefunction_colors=sample(palette30,length(setdiff(unique(as.character(c(fusions_genefunction_matrix$Genes1_Fun,fusions_genefunction_matrix$Genes2_Fun))),"NOT_Classified")))
  names(genefunction_colors)<-setdiff(unique(as.character(c(fusions_genefunction_matrix$Genes1_Fun,fusions_genefunction_matrix$Genes2_Fun))),"NOT_Classified")
  genefunction_colors<-c(genefunction_colors,c("NOT_Classified"="grey"))

  tfb<-tidyr::pivot_wider(fusions,id_cols = c("svType"),names_from = c("Sample_ID"),values_from = c("Fusion_ID"),values_fill = 0,values_fn = function(l){ifelse(length(l)>0,length(l),0)})
  tfb<-set_column_as_rownames(as.data.frame(tfb),"svType")[,top_anno_sample_order]
  tfb<-as.data.frame(t(tfb))
  tfb_anno<-ComplexHeatmap::HeatmapAnnotation(tfb=ComplexHeatmap::anno_barplot(tfb,gp=grid::gpar(fill=type_col,col=type_col),border=F,bar_width = 0.85,height=grid::unit(4,"cm")),annotation_name_side="left",height = grid::unit(1,"cm"))
  method_heatmap<-ComplexHeatmap::Heatmap(fusions_caller_matrix,name="Fusion_Caller",rect_gp = grid::gpar(col=NA,fill=NA),col=c("Called"="grey"),na_col = NA,cell_fun = function(j, i, x, y, width, height, fill) {
    grid::grid.points(x = x, y = y,pch=18, gp = grid::gpar(col = ifelse(fusions_caller_matrix[i,j]=="Called","grey",NA),size=min(grid::unit.c(width, height))*0.8))
  },column_names_side = "bottom",show_row_names = T,show_heatmap_legend = F,row_names_side = "left",row_names_gp = grid::gpar(fontsize=6))
  method_legend<-ComplexHeatmap::Legend(title="Fusion_Caller",labels=c("Called"),type="points",pch=18,border=FALSE,background = NA,legend_gp=grid::gpar(col="grey",lwd=6))

  genefunction_heatmap<-ComplexHeatmap::Heatmap(fusions_genefunction_matrix,name="Gene Function",rect_gp = grid::gpar(col=NA,fill=NA),col=genefunction_colors,cell_fun = function(j, i, x, y, width, height, fill) {
    if (j < ncol(fusions_genefunction_matrix)) {
      grid::grid.lines(
        x = c(x, x + width),
        y = c(y, y),
        gp = grid::gpar(col = "grey", lwd = 2)
      )
    }
    grid::grid.points(x = x, y = y,pch=19, gp = grid::gpar(col=genefunction_colors[fusions_genefunction_matrix[i,j]],size=min(grid::unit.c(width, height))*0.8))
  },column_names_side = "bottom",show_heatmap_legend = F,show_row_names = F)
  genefunction_legend<-ComplexHeatmap::Legend(title="Gene_Function",labels=names(genefunction_colors),type="points",pch=19,border=FALSE,background = NA,legend_gp=grid::gpar(col=genefunction_colors,lwd=6))

  fusion_p<-ComplexHeatmap::oncoPrint(fusions_svtype_matrix,
                      alter_fun=function(x,y,w,h,v){
                        fusion_v<-v
                        cell_height=grid::unit(1/nrow(fusions_svtype_matrix),"npc")
                        cell_bar_margin=0.05*cell_height
                        stacks_in_cell=ifelse(sum(fusion_v)==0,1,sum(fusion_v))
                        y_=y-cell_height*0.5+cell_bar_margin+grid::unit(1/nrow(fusions_svtype_matrix)/stacks_in_cell*0.9/2,"npc")
                        grid::grid.rect(x,y,w*0.9,h*0.9,gp=grid::gpar(fill=bg_color,col=NA))
                        for(variant_c in names(fusion_v)){
                          if(fusion_v[variant_c]){
                            grid::grid.rect(x, y_, w*0.9, h*0.9*(1/stacks_in_cell),gp = grid::gpar(fill = type_col[variant_c], col = NA))
                            y_=y_+h*0.9*(1/stacks_in_cell)
                          }
                        }
                      },
                      name="Fusion_Type",
                      top_annotation = c(tfb_anno,top_anno),
                      pct_side = "right",
                      show_row_names = F,
                      col=type_col,
                      show_column_names = T,
                      column_order=sample_order,
                      show_heatmap_legend=F)
  fusion_legend<-ComplexHeatmap::Legend(title="Fusion_Type",labels=names(type_col),type="points",pch=19,border=FALSE,background = NA,legend_gp=grid::gpar(col=type_col,lwd=6))
  frequence_legend<-ComplexHeatmap::Legend(title="Num_Caller",labels=c("2","3","4"),graphics=list(function(x, y, w, h) grid::grid.text("**", x, y, gp = grid::gpar(col = "black")),
                                                                              function(x, y, w, h) grid::grid.text("***", x, y, gp = grid::gpar(col = "black")),
                                                                              function(x, y, w, h) grid::grid.text("****", x, y, gp = grid::gpar(col = "black"))),
                           border=FALSE,background = NA,legend_gp=grid::gpar(lwd=6))

  fusion_p_list<-method_heatmap+genefunction_heatmap+fusion_p
  if(!dir.exists(output_dir)){dir.create(output_dir,recursive = T)}
  svg(file.path(output_dir,"fusion_plot.svg"),width=20,height=15)
  if(annotate_frequence){
    legend_list<-list(method_legend,genefunction_legend,fusion_legend,frequence_legend)
  } else {
    legend_list<-list(method_legend,genefunction_legend,fusion_legend)
  }
  fusion_plot<-ComplexHeatmap::draw(fusion_p_list,main_heatmap="Fusion_Type", annotation_legend_list = legend_list)
  if(annotate_frequence){
    fusions_frequence_matrix_<-fusions_frequence_matrix[ComplexHeatmap::row_order(fusion_p),ComplexHeatmap::column_order(fusion_p)]
    heatmap_fusionplot_body<-"Fusion_Type"
    x_step=1/ncol(fusions_frequence_matrix_)
    x_start=1/ncol(fusions_frequence_matrix_)/2
    y_step=1/nrow(fusions_frequence_matrix_)
    y_start=1/nrow(fusions_frequence_matrix_)/2

    for(i in 1:nrow(fusions_frequence_matrix_)){
      for(j in 1:ncol(fusions_frequence_matrix_)){
        if(!is.na(fusions_frequence_matrix_[i,j])){
          if(fusions_frequence_matrix_[i,j]>1){
            ComplexHeatmap::decorate_heatmap_body(heatmap_fusionplot_body,grid::grid.text(paste(rep("*",fusions_frequence_matrix_[i,j]),collapse = ""),x=x_start+(j-1)*x_step,y=1-y_start*1.3-(i-1)*y_step))
          }
        }
      }
    }
  }
  dev.off()
  return(list(fusions_svtype_matrix=fusions_svtype_matrix,fusions_frequence_matrix=fusions_frequence_matrix,fusions_caller_matrix=fusions_caller_matrix,fusions_genefunction_matrix=fusions_genefunction_matrix,fusion_plot=fusion_plot))
}
