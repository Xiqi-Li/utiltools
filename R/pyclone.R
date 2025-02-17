
#' prepare_snpsegments_for_pyclone_VI
#'
#' prepare snp and segments for pyclone_VI
#'
#' @param snp_assay_info data.frame. snp assay information.
#' @param snp_sample_id_column character. sample id column from snp assay information.
#' @param snp_directory_column character. directory column from snp assay information.
#' @param snp_file_column character. file column from snp assay information.
#' @param snps data.frame. snp mutations.
#' @param seg_assay_info data.frame. segment assay information.
#' @param seg_sample_id_column character. sample id column from segment assay information.
#' @param seg_directory_column character. directory column from segment assay information.
#' @param seg_file_column character. file column from snp segment information.
#' @param segments data.frame. segments data.frame
#' @param purities data.frame.  purity data.frame
#' @param test_alternative_solutions_file_column character. purity file column from segment assay information
#' @param output_file character. output file
#'
#' @return data.frame. snps/segments for canopy.
#' @export
#'
prepare_snpsegments_for_pyclone_VI<-function(snp_assay_info,snp_sample_id_column="Sample_ID",snp_directory_column=c("Remote_Directory","Direcotry"),snp_file_column="snp_File",snps,seg_assay_info,seg_sample_id_column="Sample_ID",seg_directory_column=c("Remote_Directory","Direcotry"),seg_file_column="segment_File",segments,test_alternative_solutions_file_column="purity_File",purities,output_file="snp_segments.tsv"){
  cat("pyclone only works for samples share most same mutations. Therefore, usually samples from same patient are highly recommended! Such as  Baseline and TP2 samples from same patient.")
    if(missing(snps)){
    snps<-lapply(1:nrow(snp_assay_info),function(i){
      sample_id=snp_assay_info[i,snp_sample_id_column]
      snp<-read.csv(file.path(snp_assay_info[i,snp_directory_column],snp_assay_info[i,snp_file_column]),header=T,stringsAsFactors = F,check.names = F,sep='\t')
      snp<-data.frame(Sample_ID=sample,
                      chrom=snp[["chromosome"]],
                      start=snp[["position"]],
                      end=snp[["position"]],
                      ref_counts=round(snp[["good.reads"]]*(1-snp[["F"]]),0),
                      alt_counts=round(snp[["good.reads"]]*snp[["F"]],0),
      )
      snp<-snp[!duplicated(snp[,c("chrom","start")]),]
      snp
    })
    snps<-do.call(rbind,snps)
  }
  stopifnot("missing column in snps"=all(c("Sample_ID","chrom","start",'end',"ref_counts","alt_counts") %in% colnames(snps)))
  if(missing(segments)){
    segments<-lapply(1:nrow(seg_assay_info),function(i){
      sample_id=seg_assay_info[i,seg_sample_id_column]
      segment=read.table(file.path(seg_assay_info[i,seg_directory_column],seg_assay_info[i,seg_file_column]),sep="\t",header=T,stringsAsFactors = F,check.names = F)
      segment<-data.frame(Sample_ID=sample_id,segment[,c("chromosome","start.pos",'end.pos',"CNt","A","B","LPP")])
      segment
    })
    segments<-do.call(rbind,segments)
  }
  stopifnot("missing column in segments"=all(c("Sample_ID","chromosome","start.pos",'end.pos',"CNt","A","B","LPP") %in% colnames(segments)))
  if(missing(purities)){
    purities<-lapply(1:nrow(seg_assay_info),function(i){
      sample_id=snp_seg_assay_info[i,seg_sample_id_column]
      test_alternative_solutions<-read.table(file.path(seg_assay_info[i,seg_directory_column],seg_assay_info[i,test_alternative_solutions_file_column]),sep="\t",header=T,stringsAsFactors = F,check.names = F)
      purity=test_alternative_solutions[1,"cellularity"]
      purity=data.frame(Sample_ID=sample_id,cellularity=purity)
    })
    purities<-do.call(rbind,purities)
  }
  stopifnot("missing column in purities"=all(c("Sample_ID","cellularity") %in% colnames(purities)))

  stopifnot("samples in snps are different from samples in segments"=all(sort(unique(snps[["Sample_ID"]]))==sort(unique(segments[["Sample_ID"]]))))
  stopifnot("samples in snps are different from samples in purities"=all(sort(unique(snps[["Sample_ID"]]))==sort(unique(purities[["Sample_ID"]]))))
  stopifnot("samples in segments are different from samples in purities"=sort(all(unique(segments[["Sample_ID"]]))==sort(unique(purities[["Sample_ID"]]))))

  samples<-unique(snps[["Sample_ID"]])

  snp_segments<-lapply(samples,function(samp){
    snp<-snps[snps[["Sample_ID"]]==samp,c("Sample_ID","chrom","start","end","ref_counts","alt_counts")]
    snp_gr<-utiltools::df2granges(snp,genome = "hg19",simplified = T,xy = T,seqnames_col = "chrom",start_col = "start",end_col = "end",meta_cols = c("ref_counts","alt_counts"))

    segment<-segments[segments[["Sample_ID"]]==samp,c("Sample_ID","chromosome","start.pos",'end.pos',"CNt","A","B","LPP")]
    segment_gr<-utiltools::df2granges(segment,genome = "hg19",simplified = T,xy = T,seqnames_col = "chromosome",start_col = "start.pos",end_col = "end.pos",meta_cols = c("CNt","A","B","LPP"))
    snp_gr<-plyranges::join_overlap_inner(snp_gr,segment_gr)

    purity=purities[purities[["Sample_ID"]]==samp,"cellularity"]
    res<-data.frame(mutation_id=paste(GenomeInfoDb::seqnames(snp_gr),GenomicRanges::start(snp_gr),sep=":"),
                    sample_id=samp,
                    ref_counts=S4Vectors::mcols(snp_gr)[["ref_counts"]],
                    alt_counts=S4Vectors::mcols(snp_gr)[["alt_counts"]],
                    normal_cn=2,
                    major_cn=S4Vectors::mcols(snp_gr)[["A"]],
                    minor_cn=S4Vectors::mcols(snp_gr)[["B"]],
                    tumour_content=purity)
    return(res)
  })

  snp_segments<-do.call(rbind,snp_segments)
  write.table(snp_segments,file=output_file,sep="\t",row.names = F)
  return(snp_segments)
}

#' addccf
#'
#' add cancer culluar fraction
#'
#' @param mut_cn data.frame. mutation/copymunber data.frame.
#'
#' @return data.frame. mutation/copynumber with ccf
#' @export
#'
addccf<-function(mut_cn){
  #diploid
  vaf=mut_cn$alt_counts/(mut_cn$ref_counts+mut_cn$alt_counts)
  ccf_diploid=2*vaf/mut_cn$tumour_content

  M=ifelse(mut_cn$minor_cn==0,mut_cn$major_cn,mut_cn$minor_cn)
  ccf_nondiploid<-((mut_cn$tumour_content*(mut_cn$major_cn+mut_cn$minor_cn)+(1-mut_cn$tumour_content)*2)/M)*vaf/mut_cn$tumour_content


  mut_cn$ccf=ccf_diploid
  mut_cn$ccf[!(mut_cn$major_cn==1 & mut_cn$minor_cn==1)]=ccf_nondiploid[!(mut_cn$major_cn==1 & mut_cn$minor_cn==1)]
  mut_cn$ccf<-ifelse(mut_cn$ccf>=1,1,mut_cn$ccf)
  return(mut_cn)
}


#' sequenza2cnapp
#' convert sequenza result to cnapp compatible format.
#'
#' @param sequenza_dir character. directory to sequenza output.
#' @param file character. file to save data for cnapp.
#'
#' @return data.frame. segments data.frame.
#' @export
#'

sequenza2cnapp<-function(sequenza_dir,file="sequenza2cnapp.txt"){
  samples<-list.files(sequenza_dir)
  segments<-NULL
  for(sample in samples){
    purity_file<-file.path(sequenza_dir,sample,"Test_alternative_solutions.txt")
    purity=read.csv(purity_file,sep="\t")
    purity=purity[1,"cellularity"]
    segment_file<-file.path(sequenza_dir,sample,"Test_segments.txt")
    segment<-read.csv(segment_file,sep = "\t")
    segment<-data.frame(ID=sample,chr=segment$chromosome,loc.start=segment$start.pos,loc.end=segment$end.pos,seg.mean=log2(segment$depth.ratio),purity=purity,BAF=segment$Bf)
    segments<-rbind(segments,segment)
  }
  write.table(segments,file=file,sep = "\t",row.names=F) # to feed into https://tools.idibaps.org/CNApp/cnapp_tool.html
  return(segments)
}
