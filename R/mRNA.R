#' prepare_unsupervised_data
#' extract qualified subset data with most variance for unsupervised analysis

#' @param expressions, dataframe, no default, gene expressions table,usually should optimally be clean and filtered by prepare_clean_RNA_sample_info_and_protein_expressions,must be provided
#' @param method, character, default="MAD", methods for calculation of variance, and etc, and later used by filtering, CV for coefficient of variance, DQ for quantile of both mean and variance (dual quantile), GUMBLE for gumbel distribution of mad, ATC for accumulated correlation with other genes

#' @param mad_top_n, numeric, default=-1, number of genes to be kept with top mad values, if it is -1 keep all genes
#' @param mad_top_quantile, numeric, default=0.75, percentage of genes to be kept with top mad values if mad_top_n is -1

#' @param cv_top_n, numeric, default=-1, number of genes to be kept with top cv values, if it is -1 keep all genes
#' @param cv_top_mean_quantile, numeric, default=0.5, percentage of genes to be kept with top mad values if cv_top_n is -1

#' @param dq_top_mean_quantile, numeric, default=0.5, genes to be kept with mean value quantile above defined dq_top_mean_quantile
#' @param dq_top_var_quantile, numeric, default=0.5,  genes to be kept with variance value quantile above defined dq_top_var_quantile

#' @param gumbel_p_cutoff, numeric, default=0.1, genes with p value of MAD gumbel distribution less than gumbel_p_cutoff will be kept

#' @param atc_top_n, numeric, default=-1, number of genes to be kept with top atc values, if it is -1 keep all genes
#' @param atc_cutoff, numeric, default=0.2, genes to be kept with atc values more than atc_cutoff

#' @param remove_outlier, logic, default FALSE, whether remove outlier value before calculation of variance, and etc

#' @return data.frame. data for unsupervised analysis.
#' @export
#'

prepare_unsupervised_data<-function(expressions,method=c("MAD","CV","DQ","GUMBEL","ATC","GUMBELATC"),mad_top_n=-1,mad_top_quantile=0.75,cv_top_n=-1,cv_top_mean_quantile=0.5,dq_top_mean_quantile=0.5,dq_top_var_quantile=0.5,gumbel_p_cutoff=0.1,atc_top_n=-1,atc_cutoff=0.2,remove_outlier=F){
  method=match.arg(method)
  #MAD
  if(method=='MAD'){
    mads<-apply(expressions,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);mad=mad(dat,na.rm=T);return(mad)})
    if(mad_top_n==-1){
      results=expressions[mads>stats::quantile(mads,mad_top_quantile),]
    } else{
      results=expressions[order(mads,decreasing = T)[1:mad_top_n],]
    }
  }
  #GUMBEL
  if(method=='GUMBEL'){
    mads<-apply(expressions,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);mad=stats::mad(dat,na.rm=T);return(mad)})
    scale=sqrt(var(mads,na.rm=T)*6/(pi^2))
    mu=mean(mads,na.rm=T)+scale*digamma(1)
    threshold=ordinal::qgumbel(1-gumbel_p_cutoff,mu,scale)
    results=expressions[mads>=threshold,]
  }
  #CV
  if(method=="CV"){
    means=apply(expressions,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);mean=mean(dat,na.rm=T);return(mean)})
    #'      rowMeans(expressions,na.rm=T)
    top_mean_filter=stats::quantile(means,cv_top_mean_quantile,na.rm=T)
    expressions_=expressions[means>=top_mean_filter,]
    expressions_<-expressions_[rowSums(is.na(as.matrix(expressions_)))<(0.25*ncol(expressions_)),]
    cvs=apply(expressions_,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);cv=goeveg::cv(dat,na.rm=T);return(cv)})
    if(cv_top_n==-1){
      results=expressions_
    } else {
      results=expressions_[order(cvs,decreasing = T)[1:min(cv_top_n,nrow(expressions_))],]
    }
  }
  #DQ
  if(method=="DQ"){
    means=apply(expressions,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);mean=mean(dat,na.rm=T);return(mean)})
    top_mean_filter=stats::quantile(means,dq_top_mean_quantile,na.rm=T)
    expressions_=expressions[(means>=top_mean_filter & (!is.na(means))),]
    expressions_<-expressions_[rowSums(is.na(as.matrix(expressions_)))<(0.25*ncol(expressions_)),]
    vars=apply(expressions_,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);var=stats::var(dat,na.rm=T);return(var)})
    top_var_filter=stats::quantile(vars,dq_top_var_quantile)
    results<-expressions_[(!is.na(vars)) & vars>=top_var_filter,]
  }
  if(method=="ATC"){
    atcs<-cola::ATC(expressions)
    if(atc_top_n!=-1){
      results<-expressions[order(atcs,decreasing = T)<=atc_top_n,]
    } else {
      results<-expressions[atcs>=atc_cutoff,]
    }
  }
  if(method=="GUMBELATC"){
    mads<-apply(expressions,1,function(dat) {if(remove_outlier) dat=removeoutlier(dat);mad=stats::mad(dat,na.rm=T);return(mad)})
    scale=sqrt(var(mads,na.rm=T)*6/(pi^2))
    mu=mean(mads,na.rm=T)+scale*digamma(1)
    threshold=ordinal::qgumbel(1-gumbel_p_cutoff,mu,scale)
    gumbel_results=expressions[mads>=threshold,]

    atcs<-cola::ATC(expressions)
    if(atc_top_n!=-1){
      atc_results<-expressions[order(atcs,decreasing = T)<=atc_top_n,]
    } else {
      atc_results<-expressions[atcs>=atc_cutoff,]
    }
    results<-expressions[intersect(rownames(gumbel_results),rownames(atc_results)),]
  }
  results<-results[rowSums(is.na(as.matrix(results)))<(0.25*ncol(results)),]
  return(results)
}



#' DeconRNASeq_
#'
#' a replacement for DeconRNASeq, fix some bugs
#'
#' @param datasets data.frame. expression data.frame
#' @param signatures data.frame. reference signature data.frame
#' @param proportions data.frame. proportion matrix from different tissue/cell types.
#' @param checksig logic. whether the condition number of signature matrix should be checked, default = FALSE
#' @param known.prop logic. whether the proportions of cell types have been known in advanced for proof of concept, default = FALSE
#' @param use.scale logic. whether the data should be centered or scaled, default = TRUE
#' @param fig logic. whether to generate the scatter plots of the estimated cell fractions vs. the true proportions of cell types, default = TRUE
#'
#' @return list. a list containing estimated cell type fraction matrix for all the mixture samples and svd calculated PCA on the mixture samples to estimate the number of pure sources according to the cumulative R2
#' @export
#'

DeconRNASeq_<-function (datasets, signatures, proportions = NULL, checksig = FALSE,
                        known.prop = FALSE, use.scale = TRUE, fig = TRUE)
{
  if (is.null(datasets))
    stop(" Missing the mixture dataset, please provide a tab-delimited text file for mixture samples.")
  if (is.null(signatures))
    stop(" Missing the signature dataset, please provide a tab-delimited text file for pure tissue/cell types.")
  if (is.null(proportions) && known.prop)
    stop(" Missing the known proprotions, please provide a tab-delimited text file containing known fractions for pure tissue/cell types.")
  x.signature <- signatures
  x.data <- datasets
  if (is.data.frame(x.signature) == F)
    stop("signature datasets must be a dataframe")
  if (sum(is.na(x.signature)) > 0)
    stop("signature data cannot have NAs. please exclude or impute missing values.")
  if (is.data.frame(x.data) == F)
    stop("mixture datasets must be a dataframe")
  if (sum(is.na(x.data)) > 0)
    stop("mixture data cannot have NAs. please exclude or impute missing values.")
  numofg <- nrow(x.signature)
  Numofx <- ncol(x.signature)
  if (numofg < Numofx)
    stop("The number of genes is less than the number of cell types, which means less independent equations than unknowns.")
  x.data.temp <- pcaMethods::prep(x.data, scale = "none", center = TRUE)
  x.data.pca <- pcaMethods::pca(x.data.temp, method = "svd", center = FALSE, nPcs = Numofx)
  out.pca <- summary(x.data.pca)
  Var <- pcaMethods::R2cum(x.data.pca)
  numofmix <- order(Var > 0.99, decreasing = T)[1]
  if (fig) {
    if (Numofx != numofmix) {
      cat("\n Attention: the number of pure cell types =",
          Numofx, " defined in the signature matrix;\n")
      cat("\n PCA results indicate that the number of cell types in the mixtures =",
          numofmix, "\n")
    }
  }
  if (checksig && numofg >= 40) {
    step <- seq(20, numofg, by = 20)
    sig.cond <- sapply(step, function(x) kappa(scale(x.signature[1:x,
    ])))
    DeconRNASeq::condplot(step, sig.cond)
  }
  common.signature <- rownames(x.signature) %in% rownames(x.data)
  common.data <- rownames(x.data) %in% rownames(x.signature)
  x.data <- x.data[common.data, ]
  x.signature <- x.signature[common.signature, ]
  x.subdata <- x.data[rownames(x.signature), ]
  Numofx <- ncol(x.signature)
  if (use.scale) {
    AA <- scale(x.signature)
  }
  else {
    AA <- x.signature
  }
  EE <- rep(1, Numofx)
  FF <- 1
  GG <- diag(nrow = Numofx)
  HH <- rep(0, Numofx)
  out.all <- c()
  for (i in colnames(x.subdata)) {
    BB <- x.subdata[, i]
    if (use.scale) {
      BB <- scale(BB)
    }
    out <- limSolve::lsei(AA, BB, EE, FF, GG, HH)
    out.all <- rbind(out.all, out$X)
  }
  mean.rmse <- 0
  rmse <- c()
  if (known.prop) {
    x.proportions <- proportions
    x.proportions <- x.proportions[colnames(x.data), ]
    parray <- ggplot2::ggplot()
    length(parray) <- ncol(out.all)
    for (i in 1:ncol(out.all)) {
      A.error <- DeconRNASeq::rmse(x.proportions[, i], out.all[, i])
      rmse <- c(rmse, A.error)
      x <- out.all[, i]
      y <- x.proportions[, i]
      xlabel <- paste("estimated ", colnames(x.proportions)[i])
      ylabel <- paste("actual ", colnames(x.proportions)[i])
      main <- sprintf("Scatter plot of proportions,\n RMSE = %.3f",
                      A.error)
      parray[[i]] <- ggplot2::ggplot(data.frame(x, y), ggplot2::aes(x, y)) +
        ggplot2::geom_point(alpha = 0.3) + ggplot2::labs(title = main) +
        ggplot2::geom_abline(intercept = 0, slope = 1, colour = "red",
                    size = 1) + ggplot2::xlab(xlabel) + ggplot2::ylab(ylabel)
    }
    if (fig) {
      DeconRNASeq::multiplot(plotlist = parray, cols = 2)
    }
    mean.rmse <- mean(rmse)
  }
  if (known.prop) {
    return(list(out.all = out.all, out.pca = out.pca, out.rmse = mean.rmse))
  }
  else {
    return(list(out.all = out.all, out.pca = out.pca))
  }
}


#' CoreAlg
#' Core algorithm
#' @param X matrix. cell-specific gene expression
#' @param y matrix. mixed expression per sample
#' @export
CoreAlg <- function(X, y){

  #try different values of nu
  svn_itor <- 3

  res <- function(i){
    if(i==1){nus <- 0.25}
    if(i==2){nus <- 0.5}
    if(i==3){nus <- 0.75}
    model<-e1071::svm(X,y,type="nu-regression",kernel="linear",nu=nus,scale=F)
    model
  }

  if(Sys.info()['sysname'] == 'Windows') out <- parallel::mclapply(1:svn_itor, res, mc.cores=1) else
    out <- parallel::mclapply(1:svn_itor, res, mc.cores=svn_itor)

  nusvm <- rep(0,svn_itor)
  corrv <- rep(0,svn_itor)

  #do cibersort
  t <- 1
  while(t <= svn_itor) {
    weights = t(out[[t]]$coefs) %*% out[[t]]$SV
    weights[which(weights<0)]<-0
    w<-weights/sum(weights)
    u <- sweep(X,MARGIN=2,w,'*')
    k <- apply(u, 1, sum)
    nusvm[t] <- sqrt((mean((k - y)^2)))
    corrv[t] <- cor(k, y)
    t <- t + 1
  }

  #pick best model
  rmses <- nusvm
  mn <- which.min(rmses)
  model <- out[[mn]]

  #get and normalize coefficients
  q <- t(model$coefs) %*% model$SV
  q[which(q<0)]<-0
  w <- (q/sum(q))

  mix_rmse <- rmses[mn]
  mix_r <- corrv[mn]

  newList <- list("w" = w, "mix_rmse" = mix_rmse, "mix_r" = mix_r)

}

#' doPerm
#' do permutations
#' @param perm numeric. Number of permutations.
#' @param X matrix. cell-specific gene expression.
#' @param Y matrix. mixed expression per sample.
#' @export
doPerm <- function(perm, X, Y){
  itor <- 1
  Ylist <- as.list(data.matrix(Y))
  dist <- matrix()

  while(itor <= perm){
    #print(itor)

    #random mixture
    yr <- as.numeric(Ylist[sample(length(Ylist),dim(X)[1])])

    #standardize mixture
    yr <- (yr - mean(yr)) / sd(yr)

    #run CIBERSORT core algorithm
    result <- CoreAlg(X, yr)

    mix_r <- result$mix_r

    #store correlation
    if(itor == 1) {dist <- mix_r}
    else {dist <- rbind(dist, mix_r)}

    itor <- itor + 1
  }
  newList <- list("dist" = dist)
}

#' CIBERSORT
#' Main functions
#' @param X matrix. ig_matrix file path to gene expression from isolated cells
#' @param Y matrix. mixture_file heterogenous mixed expression
#' @param perm numeric. perm Number of permutations
#' @param QN logic. Perform quantile normalization or not (TRUE/FALSE)
#' @export
CIBERSORT <- function(X, Y, perm=0, QN=TRUE){

  X <- data.matrix(X)
  Y <- data.matrix(Y)

  #order
  X <- X[order(rownames(X)),]
  Y <- Y[order(rownames(Y)),]

  P <- perm #number of permutations

  #anti-log if max < 50 in mixture file
  if(max(Y) < 50) {Y <- 2^Y}

  #quantile normalization of mixture file
  if(QN == TRUE){
    tmpc <- colnames(Y)
    tmpr <- rownames(Y)
    Y <- preprocessCore::normalize.quantiles(Y)
    colnames(Y) <- tmpc
    rownames(Y) <- tmpr
  }

  #intersect genes
  Xgns <- row.names(X)
  Ygns <- row.names(Y)
  YintX <- Ygns %in% Xgns
  Y <- Y[YintX,]
  XintY <- Xgns %in% row.names(Y)
  X <- X[XintY,]

  #standardize sig matrix
  X <- (X - mean(X)) / sd(as.vector(X))

  #empirical null distribution of correlation coefficients
  if(P > 0) {nulldist <- sort(doPerm(P, X, Y)$dist)}

  #print(nulldist)

  header <- c('Mixture',colnames(X),"P-value","Correlation","RMSE")
  #print(header)

  output <- matrix()
  itor <- 1
  mixtures <- dim(Y)[2]
  pval <- 9999

  #iterate through mixtures
  while(itor <= mixtures){

    y <- Y[,itor]

    #standardize mixture
    y <- (y - mean(y)) / sd(y)

    #run SVR core algorithm
    result <- CoreAlg(X, y)

    #get results
    w <- result$w
    mix_r <- result$mix_r
    mix_rmse <- result$mix_rmse

    #calculate p-value
    if(P > 0) {pval <- 1 - (which.min(abs(nulldist - mix_r)) / length(nulldist))}

    #print output
    out <- c(colnames(Y)[itor],w,pval,mix_r,mix_rmse)
    if(itor == 1) {output <- out}
    else {output <- rbind(output, out)}

    itor <- itor + 1

  }

  #save results
  write.table(rbind(header,output), file="CIBERSORT-Results.txt", sep="\t", row.names=F, col.names=F, quote=F)

  #return matrix object containing all results
  obj <- rbind(header,output)
  obj <- obj[,-1]
  obj <- obj[-1,]
  obj <- matrix(as.numeric(unlist(obj)),nrow=nrow(obj))
  rownames(obj) <- colnames(Y)
  colnames(obj) <- c(colnames(X),"P-value","Correlation","RMSE")
  obj
}



#' consensus_immunedeconvolute
#'
#' immune deconvolution of gene expression using multiple algorithms and immune signatures, and them extract consensus immune cellular fraction
#'
#' @param expressions, data.frame, no default,gene expression with column as samples, row as gene names , must be provided

#' @param methods, character vector, default =c("abis","bindea","cibersort","consensustme","danaher","davoli","dcq","deconseq,"epic",""ImmuCellAI,"mcpcounter","quantiseq","timer","xcell"),various algorithms of deconvolution

#' @param celltype_mapping, data.frame, no default, provide a mapping from method specific cell type onto consensus cell type,must be provided

#' @param bindea_reference, data.frame, no default, immune signature for various immune cell type, if bindea is in the method list, bindea_reference must be provided
#' @param cibersort_reference, data.frame, no default, immune signature for various immune cell type, if cibersort is in the method list, cibersort_reference must be provided
#' @param consensustme_indication, character,no default, tcga cancer type, such as "uvm", "hnsc","meso", and etc,parameters passed to consensustme, if consensustme is in the method list, consensustme_indication must be provide
#' @param danaher_reference, data.frame, no default, immune signature for various immune cell type, if danaher is in the method list, danaher_reference must be provided
#' @param davoli_reference, data.frame, no default, immune signature for various immune cell type, if davoli is in the method list, davoli_reference must be provided
#' @param deconseq_reference, data.frame, no default, immune signature for various immune cell type, if deconseq is in the method list, deconseq_reference must be provided
#' @param timer_indication, character,no default, tcga cancer type, such as "UVM", "HNSC", and etc,parameters passed to timer, if timer is in the method list, timer_indication must be provide


#' @param method_frequency_cutoff, numeric, default 2, cell types were found in a number of methods not less than the cutoff
#' @param background_noise, numeric, default 0.00001, cell fraction less than background_noise was regarded as no expression
#'
#' @return list. a list containing cellular fraction from specific algorithm and final consensus method.
#' @export
#'

consensus_immunedeconvolute<-function(expressions,methods=c("abis","bindea","cibersort","consensustme","danaher","davoli","dcq","deconseq","epic","ImmuCellAI","mcpcounter","quantiseq","timer","xcell"),celltype_mapping,bindea_reference,cibersort_reference,consensustme_indication,danaher_reference,davoli_reference,deconseq_reference,timer_indication,method_frequency_cutoff=2,background_noise=0.00001){
  results<-list()
  immune_abis<-NULL
  immune_bindea<-NULL
  immune_cibersort<-NULL
  immune_consensustme<-NULL
  immune_danaher<-NULL
  immune_davoli<-NULL
  immune_dcq<-NULL
  immune_deconseq<-NULL
  immune_epic<-NULL
  immune_immucellai<-NULL
  immune_mcpcounter<-NULL
  immune_quantiseq<-NULL
  immune_timer<-NULL
  immune_xcell<-NULL
  if("abis" %in% methods) {
    cat("running abis\n")
    immune_abis<-immunedeconv::deconvolute(expressions,method="abis",arrays=FALSE)
    immune_abis[,-1][immune_abis[,-1]<0]<-0
    immune_abis[,-1]<-t(t(immune_abis[,-1])/colSums(immune_abis[,-1]))
    assertthat::are_equal(colnames(expressions),colnames(immune_abis)[-1])
    results[["abis"]]<-immune_abis
  }

  if("bindea" %in% methods){
    cat("running bindea\n")
    bindea_mapping<-celltype_mapping[celltype_mapping$method_dataset=="Bindea" & (!is.na(celltype_mapping$cell_type)),]
    bindea<-lapply(unique(bindea_reference[["Cell_Type"]]),function(ct){return(bindea_reference[["Symbol"]][bindea_reference[["Cell_Type"]]==ct])})
    names(bindea)<-unique(bindea_reference[["Cell_Type"]])
    immune_bindea<-corto::ssgsea(inmat=expressions,groups=bindea,minsize = 0)
    immune_bindea<-immune_bindea[bindea_mapping$method_cell_type,]
    rownames(immune_bindea)<-bindea_mapping$cell_type
    colnames(immune_bindea)<-colnames(expressions)
    immune_bindea[immune_bindea<0]<-0
    immune_bindea<-t(t(immune_bindea)/colSums(immune_bindea))
    immune_bindea<-data.frame(cell_type=rownames(immune_bindea),immune_bindea,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_bindea)[-1])
    results[["bindea"]]<-immune_bindea
  }

  if("cibersort" %in% methods){
    cat("running cibersort\n")
    cibersort_mapping<-celltype_mapping[celltype_mapping$method_dataset=="cibersort" & (!is.na(celltype_mapping$cell_type)),]
    immune_cibersort<-CIBERSORT(X=expressions,Y=cibersort_reference,perm=10)
    immune_cibersort<-immune_cibersort[cibersort_mapping$method_cell_type,]
    rownames(immune_cibersort)<-cibersort_mapping$cell_type
    immune_cibersort<-immune_cibersort[,colnames(expressions)]
    immune_cibersort<-data.frame(cell_type=rownames(immune_cibersort),immune_cibersort,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_cibersort)[-1])
    results[["cibersort"]]<-immune_cibersort
  }

  if("consensustme" %in% methods){
    cat("running consensustme\n")
    consensustme_mapping<-celltype_mapping[celltype_mapping$method_dataset=="consensus_tme",]
    immune_consensustme<-immunedeconv::deconvolute_consensus_tme(expressions,indications=rep(consensustme_indication,ncol(expressions)),method="ssgsea")
    consensustme_mapping<-consensustme_mapping[match(rownames(immune_consensustme),consensustme_mapping$method_cell_type),]
    rownames(immune_consensustme)<-consensustme_mapping$cell_type
    immune_consensustme[immune_consensustme<0]<-0
    immune_consensustme<-t(t(immune_consensustme)/colSums(immune_consensustme))
    immune_consensustme<-data.frame(cell_type=rownames(immune_consensustme),immune_consensustme,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_consensustme)[-1])
    results[["consensustme"]]<-immune_consensustme
  }

  if("danaher" %in% methods){
    cat("running danaher\n")
    danaher_mapping<-celltype_mapping[celltype_mapping$method_dataset=="Danaher" & (!is.na(celltype_mapping$cell_type)),]
    danaher<-lapply(unique(danaher_reference[["Cell_Type"]]),function(ct){return(danaher_reference[["Symbol"]][danaher_reference[["Cell_Type"]]==ct])})
    names(danaher)<-unique(danaher_reference[["Cell_Type"]])
    immune_danaher<-corto::ssgsea(inmat=expressions,groups=danaher,minsize = 0)
    danaher_mapping<-danaher_mapping[danaher_mapping$method_cell_type %in% rownames(immune_danaher),]
    immune_danaher<-immune_danaher[danaher_mapping$method_cell_type,]
    rownames(immune_danaher)<-danaher_mapping$cell_type
    colnames(immune_danaher)<-colnames(expressions)
    immune_danaher[immune_danaher<0]<-0
    immune_danaher<-t(t(immune_danaher)/(colSums(immune_danaher,na.rm=T)+background_noise))
    immune_danaher<-data.frame(cell_type=rownames(immune_danaher),immune_danaher,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_danaher)[-1])
    results[["danaher"]]<-immune_danaher
  }

  if("davoli" %in% methods){
    cat("running davoli\n")
    davoli_mapping<-celltype_mapping[celltype_mapping$method_dataset=="Davoli" & (!is.na(celltype_mapping$cell_type)),]
    davoli<-lapply(unique(davoli_reference[["Cell_Type"]]),function(ct){return(davoli_reference[["Symbol"]][davoli_reference[["Cell_Type"]]==ct])})
    names(davoli)<-unique(davoli_reference[["Cell_Type"]])
    immune_davoli<-corto::ssgsea(inmat=expressions,groups=davoli,minsize = 0)
    davoli_mapping<-davoli_mapping[davoli_mapping$method_cell_type %in% rownames(immune_davoli),]
    immune_davoli<-immune_davoli[davoli_mapping$method_cell_type,]
    rownames(immune_davoli)<-davoli_mapping$cell_type
    colnames(immune_davoli)<-colnames(expressions)
    immune_davoli[immune_davoli<0]<-0
    immune_davoli<-t(t(immune_davoli)/(colSums(immune_davoli,na.rm=T)+background_noise))
    immune_davoli<-data.frame(cell_type=rownames(immune_davoli),immune_davoli,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_davoli)[-1])
    results[["davoli"]]<-immune_davoli
  }

  if("dcq" %in% methods){
    cat("running dcq\n")
    dcq_mapping=celltype_mapping[celltype_mapping$method_dataset=="dcq",]
    immune_dcq<-ADAPTS::estCellPercent.DCQ(refExpr=ADAPTS::LM22,geneExpr=expressions)
    rownames(immune_dcq)<-trimws(gsub("\\.+"," ",rownames(immune_dcq)))
    dcq_mapping<-dcq_mapping[na.omit(match(rownames(immune_dcq),dcq_mapping$method_cell_type)),]
    immune_dcq<-immune_dcq[dcq_mapping$method_cell_type,]
    rownames(immune_dcq)<-dcq_mapping$cell_type
    immune_dcq<-data.frame(cell_type=rownames(immune_dcq),immune_dcq/100,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_dcq)[-1])
    results[["dcq"]]<-immune_dcq
  }
  if("deconseq" %in% methods){
    cat("running deconseq\n")
    deconseq_mapping<-celltype_mapping[celltype_mapping$method_dataset=="deconseq" & (!is.na(celltype_mapping$cell_type)),]
    immune_deconseq<-as.data.frame(t(DeconRNASeq_(as.data.frame(expressions),deconseq_reference)$out.all))
    immune_deconseq<-immune_deconseq[deconseq_mapping$method_cell_type,]
    rownames(immune_deconseq)<-deconseq_mapping$cell_type
    colnames(immune_deconseq)<-colnames(expressions)
    immune_deconseq<-data.frame(cell_type=rownames(immune_deconseq),immune_deconseq,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_deconseq)[-1])
    results[["deconseq"]]<-immune_deconseq

  }
  if("epic" %in% methods){
    cat("running epic\n")
    immune_epic<-immunedeconv::deconvolute(expressions,method="epic",tumor=T,scale_mrna = T)
    assertthat::are_equal(colnames(expressions),colnames(immune_epic)[-1])
    results[["epic"]]<-immune_epic
  }
  try(if("ImmuCellAI" %in% methods){
    cat("running ImmuCellAI\n")
    immune_immucellai<-ImmuCellAI::ImmuCellAI_new(expressions,data_type = "rnaseq",group_tag = FALSE,response_tag = FALSE)
    immune_immucellai<-data.frame(cell_type=rownames(as.data.frame(t(immune_immucellai$Sample_abundance))),as.data.frame(t(immune_immucellai$Sample_abundance)))
    assertthat::are_equal(colnames(expressions),colnames(immune_immucellai)[-1])
    results[["immucellai"]]<-immune_immucellai
  },silent = T)

  if("mcpcounter" %in% methods){
    cat("running mcpcounter\n")
    mcp_counter_mapping<-celltype_mapping[celltype_mapping$method_dataset=="mcp_counter" & (!is.na(celltype_mapping$cell_type)),]
    immune_mcpcounter<-immunedeconv::deconvolute_mcp_counter(expressions)
    immune_mcpcounter<-t(t(immune_mcpcounter)/colSums(immune_mcpcounter))
    mcp_counter_mapping<-mcp_counter_mapping[match(rownames(immune_mcpcounter),mcp_counter_mapping$method_cell_type),]
    rownames(immune_mcpcounter)<-mcp_counter_mapping$cell_type
    immune_mcpcounter<-data.frame(cell_type=rownames(immune_mcpcounter),immune_mcpcounter,check.names = F)
    assertthat::are_equal(colnames(expressions),colnames(immune_mcpcounter)[-1])
    results[["mcpcounter"]]<-immune_mcpcounter
  }

  if("quantiseq" %in% methods){
    cat("running quantiseq\n")
    immune_quantiseq<-immunedeconv::deconvolute(expressions,method='quantiseq',tumor=T,arrays = F,scale_mrna = T)
    assertthat::are_equal(colnames(expressions),colnames(immune_quantiseq)[-1])
    results[["quantiseq"]]<-immune_quantiseq
  }

  if("timer" %in% methods){
    cat("running timer\n")
    immune_timer<-immunedeconv::deconvolute(expressions,method="timer",indications = rep(timer_indication,ncol(expressions)))
    assertthat::are_equal(colnames(expressions),colnames(immune_timer)[-1])
    results[["timer"]]<-immune_timer
  }

  if("xcell" %in% methods){
    cat("running xcell\n")
    immune_xcell<-immunedeconv::deconvolute(expressions,method="xcell",tumor=T,arrays=F)
    assertthat::are_equal(colnames(expressions),colnames(immune_xcell)[-1])
    results[["xcell"]]<-immune_xcell
  }

  immune_consensus<-rbind(immune_abis,immune_bindea,immune_cibersort,immune_consensustme,immune_danaher,immune_davoli,immune_dcq,immune_epic,immune_mcpcounter,immune_quantiseq,immune_timer,immune_xcell)
  method_frequency<-table(immune_consensus$cell_type)
  results[["method_frequency"]]<-method_frequency
  consensus_cell_type<-setdiff(names(method_frequency[method_frequency>=method_frequency_cutoff]),"uncharacterized cell")
  immune_consensus<-immune_consensus[immune_consensus$cell_type %in% consensus_cell_type,]
  immune_consensus[,-1]<-immune_consensus[,-1]+background_noise
  immune_consensus<-immune_consensus %>% dplyr::group_by(cell_type) %>% dplyr::summarise_all(function(x){exp(mean(log(x),na.rm=T))})
  immune_consensus<-immune_consensus[rowSums(immune_consensus[,-1]<background_noise)<(ncol(expressions)/3),]
  results[["consensus"]]<-immune_consensus
  return(results)
}

#' unsupervised_analysis
#'
#' unsupervised analysis of expression
#'
#' @param dat data.frame. data for unsupervised analysis.
#' @param labels character. labels for samples.
#' @param scaled character. scale direction.
#' @param run_umap logic. run umap method or not.
#' @param umap_params list. contain parameters for umap.
#' @param umap_config list. contain configuration for umap.
#' @param run_tsne logic. run umap method or not.
#' @param tsne_params list. contain parameters for tsne.
#' @param run_pca logic. run umap method or not.
#' @param pca_params list. contain parameters for pca
#' @param run_mds logic. run umap method or not.
#' @param mds_params list. contain parameters for mds.
#' @param run_heatmap logic. run umap method or not.
#' @param heatmap_params list. contain parameters for heatmap.
#' @param cols character. colors for labels.
#'
#' @return list. contain results for each method.
#' @export
#'

unsupervised_analysis<-function(dat,labels=NULL,scaled=c("row","column","none"),run_umap=T,umap_params=NULL,umap_config=umap::umap.defaults,run_tsne=T,tsne_params=NULL,run_pca=T,pca_params=NULL,run_mds=T,mds_params=NULL,run_heatmap=T,heatmap_params=NULL,cols){
  scaled=match.arg(scaled)
  if(scaled=='row'){
    dat<-na.omit(t(scale(t(dat))))
  }
  if(scaled=="column"){
    dat<-scale(dat)
  }
  if(missing(cols)){
    cols<-c("#006400","#00008b","#b03060","#ff4500","#ffd700","#7fff00","#00ffff","#ff00ff","#6495ed","#ffdab9")
    if(!is.null(labels)){
      if(length(unique(labels))>10){
        cols=rep("grey",length(unique(labels)))
        names(cols)<-unique(labels)
      } else {
        cols<-sample(cols,length(unique(labels)))
        names(cols)<-unique(labels)
      }
    }
  }
  if(run_umap){
    umap_res<-do.call(umap::umap,c(list(d=t(dat),config = umap_config),umap_params))
    layout<-data.frame(umap_res$layout)
    colnames(layout)<-c("L1","L2")
    umap_plot<-ggplot2::ggplot(data=layout,mapping = ggplot2::aes(x=L1,y=L2))+ggplot2::geom_point()+ggplot2::labs(title="umap_plot")
    if(!is.null(labels)){
      layout<-cbind(layout,Label=labels)
      umap_plot<-ggplot2::ggplot(data=layout,mapping = ggplot2::aes(x=L1,y=L2,col=Label))+ggplot2::geom_point()+ggplot2::labs(title="umap_plot")+ggplot2::scale_color_manual(values = cols,guide=F)
    }
  }
  if(run_tsne){
    dat_tsne<-unique(t(dat))
    dat_tsne<-as.matrix(dat_tsne)
    tsne_res<-do.call(Rtsne::Rtsne,c(list(X=dat_tsne, perplexity = min(floor((nrow(dat_tsne) - 1) / 3),100)),tsne_params))
    Y=data.frame(tsne_res$Y)
    colnames(Y)<-c("Y1","Y2")
    tsne_plot<-ggplot2::ggplot(data=Y,mapping = ggplot2::aes(x=Y1,y=Y2))+ggplot2::geom_point()+ggplot2::labs(title="tsne_plot")
    if(!is.null(labels)){
      Y<-cbind(Y,Label=labels)
      tsne_plot<-ggplot2::ggplot(data=Y,mapping = ggplot2::aes(x=Y1,y=Y2,col=Label))+ggplot2::geom_point()+ggplot2::labs(title="tsne_plot")+ggplot2::scale_color_manual(values = cols,guide=F)
    }
  }

  if(run_pca){
    pca_res<-do.call(PCAtools::pca,c(list(mat=t(dat)),pca_params))
    loadings<-data.frame(pca_res$loadings)
    colnames(loadings)<-paste("L",1:ncol(loadings),sep="")
    pca_plot<-ggplot2::ggplot(data=loadings,mapping=ggplot2::aes(x=L1,y=L2))+ggplot2::geom_point()+ggplot2::labs(title="pca_plot")
    if(!is.null(labels)){
      loadings<-cbind(loadings,Label=labels)
      pca_plot<-ggplot2::ggplot(data=loadings,mapping = ggplot2::aes(x=L1,y=L2,col=Label))+ggplot2::geom_point()+ggplot2::labs(title="pca_plot")+ggplot2::scale_color_manual(values = cols,guide=F)
    }
  }


  if(run_mds){
    distances<-dist(t(dat))
    fit_mds<-do.call(stats::cmdscale,c(list(d=distances,eig = T,k=2),mds_params))
    points<-data.frame(fit_mds$points)
    colnames(points)<-paste("P",1:ncol(points),sep="")
    mds_plot<-ggplot2::ggplot(data=points,mapping=ggplot2::aes(x=P1,y=P2))+ggplot2::geom_point()+ggplot2::labs(title="mds_plot")
    if(!is.null(labels)){
      points<-cbind(points,Label=labels)
      mds_plot<-ggplot2::ggplot(data=points,mapping = ggplot2::aes(x=P1,y=P2,col=Label))+ggplot2::geom_point()+ggplot2::labs(title="mds_plot")+ggplot2::scale_color_manual(values = cols,guide=F)
    }
  }

  if(run_heatmap){
    mads<-apply(dat,1,mad,na.rm=T)
    heatmap_dat<-dat[names(sort(mads,decreasing = T)),]
    heatmap_plot<-ggplotify::as.ggplot(do.call(ComplexHeatmap::Heatmap,c(list(matrix=heatmap_dat,show_row_names=F,show_column_names=F),heatmap_params)))+ggplot2::labs(title = "heatmap")
    if(!is.null(labels)){
      top_anno<-ComplexHeatmap::HeatmapAnnotation(df=data.frame(label=labels),col=list(label=cols))
      heatmap_plot<-ggplotify::as.ggplot(do.call(ComplexHeatmap::Heatmap,c(list(matrix=heatmap_dat,name="expressions",show_row_names=F,show_column_names=F,top_annotation=top_anno),heatmap_params)))+ggplot2::labs(title = "heatmap")
    }
  }
  gridExtra::grid.arrange(grobs=list(ggplot2::ggplotGrob(umap_plot),ggplot2::ggplotGrob(tsne_plot),ggplot2::ggplotGrob(pca_plot),ggplot2::ggplotGrob(mds_plot),ggplot2::ggplotGrob(heatmap_plot)),layout_matrix=rbind(c(1,2,3),
                                                                                                                                                              c(4,5,5)))
  return(list(umap=umap_res,tsne=tsne_res,pca=pca_res,mds=fit_mds))
}

#' dge_limma
#' differential gene expression analysis using limma algorithm

#' @param expressions, dataframe, no default, gene expressions table,must be provided

#' @param is_rawcount, logic, default FALSE, whether expressions is rawcount or not
#' @param is_logged, logic, default TRUE, whether expressions is log2 transformed or not
#' @param normalize, logic, default FALSE, whether normalize expressions by library size
#' @param sample_frequency_threshold, numeric, default 0.5, genes with low expression occurred in at least sample_frequency_threshold fraction of all samples will be removed

#' @param clinic_info, dataframe, no default, clinic information table, must be provide
#' @param ID_col, character, no default, column name for Sample ID (or Patient ID), should be consistent with column names of expressions
#' @param group_col, character, no default, column name for group factor that differential gene expression will be conducted based on
#' @param covariate_col, character, no default, column name for covariate factor that effects should be removed from model
#' @param block_col, character, no default, column name for block factor if test is conducted on block model, such as paired test

#' @param contrasts, string vector, no default, specific contrasts if prefered, elements should be exactly same as group factor
#' @param method, character, default limma_trend, method to conduct test, usually limma_trend for non raw count expressions, limma_voom for raw count expressions

#'
#' @return list. contains expressions,methond, design,contrasts,test, and statistics of limma test
#' @export
#'

dge_limma<-function(expressions,is_rawcount=FALSE,is_logged=T,normalize=FALSE,sample_frequency_threshold=0.5,clinic_info,ID_col,group_col,covariate_col,block_col,contrasts,method=c("limma_trend","limma_voom")){
  stopifnot("ID column was not found in clinic_info"=ID_col %in% colnames(clinic_info))
  stopifnot("group column was not found in clinic_info"=group_col %in% colnames(clinic_info))
  clinic_info[[group_col]]<-factor(clinic_info[[group_col]])
  if(!missing(covariate_col)) {
    stopifnot("covariate column was not found in clinic_info"=covariate_col %in% colnames(clinic_info))
    clinic_info[[covariate_col]]<-factor(clinic_info[[covariate_col]])
    if(any(levels(clinic_info[[covariate_col]]) %in% levels(clinic_info[[group_col]]))){clinic_info[[covariate_col]]<-factor(paste(clinic_info[[covariate_col]],"_",sep=""))}
    formula<-paste(paste("~",covariate_col,sep="+"),group_col,sep="+")
    design<-model.matrix(as.formula(formula),data=clinic_info)
    colnames(design)<-c("Base",paste(levels(clinic_info[[covariate_col]])[-1],levels(clinic_info[[covariate_col]])[1],sep="-"),paste(levels(clinic_info[[group_col]])[-1],levels(clinic_info[[group_col]])[1],sep="-"))
    if(!missing(contrasts)){
      contrast.matrix<-matrix(0,nrow=ncol(design),ncol=length(contrasts))
      colnames(contrast.matrix)<-contrasts
      rownames(contrast.matrix)<-colnames(design)
      for(contrast in contrasts){
        if(contrast %in% rownames(contrast.matrix)){
          contrast.matrix[contrast,contrast]<-1
        } else {
          contrast_<-paste(unlist(strsplit(contrast,"-")),levels(clinic_info[[group_col]])[1],sep="-")
          contrast.matrix[contrast_,contrast]<-c(1,-1)
        }
      }

    }
  } else {
    formula<-paste("~0+",group_col,sep="")
    design<-model.matrix(as.formula(formula),data=clinic_info)
    colnames(design)<-levels(clinic_info[[group_col]])
    contrast.matrix<-limma::makeContrasts(contrasts=contrasts,levels = design)
  }
  if(!missing(block_col)) {
    stopifnot("block column was not found in clinic_info"=block_col %in% colnames(clinic_info))
    clinic_info[[block_col]]<-factor(clinic_info[[block_col]])
  }
  stopifnot("expression colnames wass not match ID column of clinic_info"=all(colnames(expressions)==clinic_info[[ID_col]]))
  method=match.arg(method)
  if(is_rawcount){
    dge <- edgeR::DGEList(counts=expressions)
    keep <- edgeR::filterByExpr(dge, design)
    dge <- dge[keep,,keep.lib.sizes=FALSE]
    dge <- edgeR::calcNormFactors(dge)
    if(method=="limma_trend"){
      logCPM <- edgeR::cpm(dge, log=TRUE, prior.count=3)
      is_rawcount<-FALSE
      is_logged<-TRUE
      expressions<-logCPM
    } else if(method=="limma_voom"){
      v <- limma::voom(dge, design, plot=TRUE, normalize="quantile")
      expressions<-v$E
      if(!missing(block_col)){
        cor <- limma::duplicateCorrelation(v, design, block = clinic_info[[block_col]])
        v <- limma::voom(v, design, plot = TRUE, block = clinic_info[[block_col]], correlation = cor$consensus)
        cor <- limma::duplicateCorrelation(v, design, block = clinic_info[[block_col]])
        fit <- limma::lmFit(v, design, block = clinic_info[[block_col]], correlation = cor$consensus)
      } else {
        fit <- limma::lmFit(v, design)
      }
    }
  }
  if(!is_rawcount) {
    if(!is_logged){
      expressions<-log2(expressions+1)
    }
    if(normalize){
      library_size<-apply(expressions,2,sum)
      expressions<-t(t(expressions)/library_size)*mean(library_size)
    }
    expressions<-expressions[(rowSums(expressions==0))<(sample_frequency_threshold*ncol(expressions)),]
    cat("non raw_count data will be analyzed with limma\n")
    if(!missing(block_col)){
      corfit <- limma::duplicateCorrelation(expressions,design,block=clinic_info[[block_col]])
      fit <- limma::lmFit(expressions,design,block=clinic_info[[block_col]],correlation=corfit$consensus)
    } else {
      fit <- limma::lmFit(expressions,design)
    }
  }
  fit<-limma::contrasts.fit(fit,contrast.matrix)
  fit<-limma::eBayes(fit,robust = T)
  group_mean<-list()
  for (group in levels(clinic_info[[group_col]])){
    group_mean[[paste(group,"_mean",sep="")]]<-rowMeans(expressions[,clinic_info[[ID_col]][clinic_info[[group_col]]==group]],na.rm=T)
  }
  group_mean<-as.data.frame(group_mean)
  contrast_statistics=group_mean
  for(contrast in contrasts){
    statistics=limma::topTable(fit,coef=contrast,number=nrow(expressions))
    colnames(statistics)<-paste(contrast,colnames(statistics),sep=":")
    contrast_statistics<-cbind(contrast_statistics,statistics[rownames(contrast_statistics),])
  }
  if(length(contrasts)>=2){
    F_statistics<-limma::topTable(fit,number = nrow(expressions))
    contrast_statistics<-cbind(group_mean,F_statistics[rownames(group_mean),-c(1:length(contrasts))],contrast_statistics[,-c(1:ncol(group_mean))])
  }
  return(list(expressions=expressions,method=method,design=design,contrast.matrix=contrast.matrix,fit=fit,statistics=contrast_statistics))
}

#' dge_edgeR
#' differential gene expression analysis for raw count expressions using edgeR algorithm

#' @param expressions, dataframe, no default, gene expressions table,must be provided

#' @param sample_frequency_threshold, numeric, default 0.5, genes with low expression occurred in at least sample_frequency_threshold fraction of all samples will be removed

#' @param clinic_info, dataframe, no default, clinic information table, must be provide
#' @param ID_col, character, no default, column name for Sample ID (or Patient ID), should be consistent with column names of expressions
#' @param group_col, character, no default, column name for group factor that differential gene expression will be conducted based on
#' @param covariate_col, character, no default, column name for covariate factor that effects should be removed from model
#' @param block_col, character, no default, column name for block factor if test is conducted on block model, such as paired test

#' @param contrasts, string vector, no default, specific contrasts if prefered, elements should be exactly same as group factor

#'
#' @return list. ontains expressions,methond, design,contrasts,test, and statistics of edgeR test
#' @export
#'

dge_edgeR<-function(expressions,sample_frequency_threshold=0.5,clinic_info,ID_col,group_col,covariate_col,block_col,contrasts){
  stopifnot("expression colnames wass not match ID column of clinic_info"=all(colnames(expressions)==clinic_info[[ID_col]]))
  if(!missing(block_col)){
    stopifnot("block column was not found in clinic_info"=block_col %in% colnames(clinic_info))
    expressions_<-as.data.frame(t(expressions))
    expressions_[["Sample_ID"]]<-rownames(expressions_)
    expressions_[["block_col"]]<-clinic_info[[block_col]]
    sample_block_indices<-expressions_ %>% dplyr::group_by(block_col) %>% dplyr::group_indices()
    sample_id_df<-data.frame(Sample_ID=rownames(expressions_),block_col=clinic_info[[block_col]],sample_block_indices=sample_block_indices)
    unique_sample_id_df<-sample_id_df[(1:nrow(expressions_))[!duplicated(sample_id_df$sample_block_indices)],]
    expressions_<-expressions_ %>% dplyr::group_by(block_col) %>% dplyr::summarise_all(mean)
    expressions_<-as.data.frame(expressions_)
    rownames(expressions_)<-unique_sample_id_df$Sample_ID[match(expressions_$block_col,unique_sample_id_df$block_col)]
    expressions_<-floor(expressions_[,-1])
    expressions<-data.frame(t(expressions_))
    clinic_info<-clinic_info[match(unique_sample_id_df$Sample_ID,clinic_info[[ID_col]]),]
  }
  stopifnot("ID column was not found in clinic_info"=ID_col %in% colnames(clinic_info))
  stopifnot("group column was not found in clinic_info"=group_col %in% colnames(clinic_info))
  clinic_info[[group_col]]<-factor(clinic_info[[group_col]])
  if(!missing(covariate_col)) {
    stopifnot("covariate column was not found in clinic_info"=covariate_col %in% colnames(clinic_info))
    clinic_info[[covariate_col]]<-factor(clinic_info[[covariate_col]])
    if(any(levels(clinic_info[[covariate_col]]) %in% levels(clinic_info[[group_col]]))){clinic_info[[covariate_col]]<-factor(paste(clinic_info[[covariate_col]],"_",sep=""))}
    formula<-paste(paste("~",covariate_col,sep="+"),group_col,sep="+")
    design<-model.matrix(as.formula(formula),data=clinic_info)
    colnames(design)<-c("Base",paste(levels(clinic_info[[covariate_col]])[-1],levels(clinic_info[[covariate_col]])[1],sep="-"),paste(levels(clinic_info[[group_col]])[-1],levels(clinic_info[[group_col]])[1],sep="-"))
    if(!missing(contrasts)){
      contrast.matrix<-matrix(0,nrow=ncol(design),ncol=length(contrasts))
      colnames(contrast.matrix)<-contrasts
      rownames(contrast.matrix)<-colnames(design)
      for(contrast in contrasts){
        if(contrast %in% rownames(contrast.matrix)){
          contrast.matrix[contrast,contrast]<-1
        } else {
          contrast_<-paste(unlist(strsplit(contrast,"-")),levels(clinic_info[[group_col]])[1],sep="-")
          contrast.matrix[contrast_,contrast]<-c(1,-1)
        }
      }

    }
  } else {
    formula<-paste("~0+",group_col,sep="")
    design<-model.matrix(as.formula(formula),data=clinic_info)
    colnames(design)<-levels(clinic_info[[group_col]])
    contrast.matrix<-limma::makeContrasts(contrasts=contrasts,levels = design)
  }
  dge <- edgeR::DGEList(counts=expressions)
  keep <- edgeR::filterByExpr(dge,design)
  keep<-keep & (rowSums(dge$counts<=1)<(sample_frequency_threshold*ncol(dge$counts)))
  dge <- dge[keep,,keep.lib.sizes=FALSE]
  dge <- edgeR::calcNormFactors(dge)
  dge<-edgeR::estimateCommonDisp(dge,design,robust=T)
  fit<-edgeR::glmQLFit(dge,design)

  expressions<-edgeR::cpm(dge, log=TRUE, prior.count=3)
  group_mean<-list()
  for (group in levels(clinic_info[[group_col]])){
    group_mean[[paste(group,"_mean",sep="")]]<-rowMeans(expressions[,clinic_info[[ID_col]][clinic_info[[group_col]]==group]],na.rm=T)
  }
  group_mean<-as.data.frame(group_mean)
  contrast_statistics=group_mean
  for(contrast in contrasts){
    test<-edgeR::glmQLFTest(fit,contrast=contrast.matrix[,contrast])
    statistics=as.data.frame(edgeR::topTags(test,n=nrow(expression)))
    colnames(statistics)<-paste(contrast,colnames(statistics),sep=":")
    contrast_statistics<-cbind(contrast_statistics,statistics[rownames(contrast_statistics),])
  }
  if(length(contrasts)>=2){
    F_test<-edgeR::glmQLFTest(fit,contrast=contrast.matrix)
    F_statistics<-as.data.frame(edgeR::topTags(F_test,n = nrow(expressions)))
    contrast_statistics<-cbind(group_mean,F_statistics[rownames(group_mean),-c(1:(length(contrasts)+1))],contrast_statistics[,-c(1:ncol(group_mean))])
  }
  return(list(expressions=expressions,method="edgeR",design=design,contrast.matrix=contrast.matrix,fit=fit,statistics=contrast_statistics))
}

#' dge_DESeq
#' differential gene expression analysis for raw count expressions using DESeq2 algorithm

#' @param expressions, dataframe, no default, gene expressions table,must be provided

#' @param sample_frequency_threshold, numeric, default 0.5, genes with low expression occurred in at least sample_frequency_threshold fraction of all samples will be removed

#' @param clinic_info, dataframe, no default, clinic information table, must be provide
#' @param ID_col, character, no default, column name for Sample ID (or Patient ID), should be consistent with column names of expressions
#' @param group_col, character, no default, column name for group factor that differential gene expression will be conducted based on
#' @param covariate_col, character, no default, column name for covariate factor that effects should be removed from model
#' @param block_col, character, no default, column name for block factor if test is conducted on block model, such as paired test

#' @param contrasts, string vector, no default, specific contrasts if prefered, elements should be exactly same as group factor

#'
#' @return list. contains expressions,methond, design,contrasts,test, and statistics of DESeq2 test
#' @export
#'

dge_DESeq<-function(expressions,sample_frequency_threshold=0.5,clinic_info,ID_col,group_col,covariate_col,block_col,contrasts){
  stopifnot("expression colnames wass not match ID column of clinic_info"=all(colnames(expressions)==clinic_info[[ID_col]]))
  if(!missing(block_col)){
    stopifnot("block column was not found in clinic_info"=block_col %in% colnames(clinic_info))
    expressions_<-as.data.frame(t(expressions))
    expressions_[["Sample_ID"]]<-rownames(expressions_)
    expressions_[["block_col"]]<-clinic_info[[block_col]]
    sample_block_indices<-expressions_ %>% dplyr::group_by(block_col) %>% dplyr::group_indices()
    sample_id_df<-data.frame(Sample_ID=rownames(expressions_),block_col=clinic_info[[block_col]],sample_block_indices=sample_block_indices)
    unique_sample_id_df<-sample_id_df[(1:nrow(expressions_))[!duplicated(sample_id_df$sample_block_indices)],]
    expressions_<-expressions_ %>% dplyr::group_by(block_col) %>% dplyr::summarise_all(mean)
    expressions_<-as.data.frame(expressions_)
    rownames(expressions_)<-unique_sample_id_df$Sample_ID[match(expressions_$block_col,unique_sample_id_df$block_col)]
    expressions_<-floor(expressions_[,-1])
    expressions<-data.frame(t(expressions_))
    clinic_info<-clinic_info[match(unique_sample_id_df$Sample_ID,clinic_info[[ID_col]]),]
  }
  stopifnot("ID column was not found in clinic_info"=ID_col %in% colnames(clinic_info))
  stopifnot("group column was not found in clinic_info"=group_col %in% colnames(clinic_info))
  clinic_info[[group_col]]<-factor(clinic_info[[group_col]])
  if(!missing(covariate_col)) {
    stopifnot("covariate column was not found in clinic_info"=covariate_col %in% colnames(clinic_info))
    clinic_info[[covariate_col]]<-factor(clinic_info[[covariate_col]])
    if(any(levels(clinic_info[[covariate_col]]) %in% levels(clinic_info[[group_col]]))){clinic_info[[covariate_col]]<-factor(paste(clinic_info[[covariate_col]],"_",sep=""))}
    formula<-paste(paste("~",covariate_col,sep="+"),group_col,sep="+")
    design<-model.matrix(as.formula(formula),data=clinic_info)
    colnames(design)<-c("Base",paste(levels(clinic_info[[covariate_col]])[-1],levels(clinic_info[[covariate_col]])[1],sep="-"),paste(levels(clinic_info[[group_col]])[-1],levels(clinic_info[[group_col]])[1],sep="-"))
    if(!missing(contrasts)){
      contrast.matrix<-matrix(0,nrow=ncol(design),ncol=length(contrasts))
      colnames(contrast.matrix)<-contrasts
      rownames(contrast.matrix)<-colnames(design)
      for(contrast in contrasts){
        if(contrast %in% rownames(contrast.matrix)){
          contrast.matrix[contrast,contrast]<-1
        } else {
          contrast_<-paste(unlist(strsplit(contrast,"-")),levels(clinic_info[[group_col]])[1],sep="-")
          contrast.matrix[contrast_,contrast]<-c(1,-1)
        }
      }

    }
  } else {
    formula<-paste("~",group_col,sep="")
    design<-model.matrix(as.formula(formula),data=clinic_info)
    colnames(design)<-c(levels(clinic_info[[group_col]])[1],paste(levels(clinic_info[[group_col]])[-1],levels(clinic_info[[group_col]])[1],sep="-"))
    contrast.matrix<-matrix(0,nrow=ncol(design),ncol=length(contrasts))
    colnames(contrast.matrix)<-contrasts
    rownames(contrast.matrix)<-colnames(design)
    for(contrast in contrasts){
      if(contrast %in% rownames(contrast.matrix)){
        contrast.matrix[contrast,contrast]<-1
      } else {
        contrast_<-paste(unlist(strsplit(contrast,"-")),levels(clinic_info[[group_col]])[1],sep="-")
        contrast.matrix[contrast_,contrast]<-c(1,-1)
      }
    }
  }
  formula<-gsub("0\\+","",formula)
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = expressions,
                                colData = clinic_info,
                                design = as.formula(formula))
  keep <- rowSums(BiocGenerics::counts(dds)) >= ncol(expressions)*2
  keep<-keep & (rowSums(BiocGenerics::counts(dds)<=1)<(sample_frequency_threshold*ncol(BiocGenerics::counts(dds))))
  dds <- dds[keep,]
  dds <- DESeq2::DESeq(dds)
  expressions<-tryCatch({SummarizedExperiment::assay(DESeq2::vst(dds,blind = F))},error=function(e){SummarizedExperiment::assay(DESeq2::vst(dds))})
  print(dim(expressions))
  group_mean<-list()
  for (group in levels(clinic_info[[group_col]])){
    group_mean[[paste(group,"_mean",sep="")]]<-rowMeans(expressions[,clinic_info[[ID_col]][clinic_info[[group_col]]==group]],na.rm=T)
  }
  group_mean<-as.data.frame(group_mean)
  contrast_statistics=group_mean
  for(contrast in contrasts){
    statistics=as.data.frame(DESeq2::results(dds,contrast=contrast.matrix[,contrast],cooksCutoff = F))[,-1]
    colnames(statistics)<-paste(contrast,colnames(statistics),sep=":")
    contrast_statistics<-cbind(contrast_statistics,statistics[rownames(contrast_statistics),])
  }
  if(length(contrasts)>=2){
    F_statistics<-as.data.frame(DESeq2::results(dds,cooksCutoff = F))
    contrast_statistics<-cbind(group_mean,F_statistics[rownames(group_mean),-c(1:length(contrasts))],contrast_statistics[,-c(1:ncol(group_mean))])
  }
  return(list(expressions=expressions,method="DESeq2",design=design,contrast.matrix=contrast.matrix,fit=dds,statistics=contrast_statistics))
}


#' estimate_bestNumberofClusters
#'
#' estimate the best number of cluster for clustering, using 30 indice from NbClust::NbClust
#'
#' @param data matrix. no default, gene expression data(or matrix), must be provided.
#' @param scale character. default ="row",direction for scale data.
#' @param data_preTreat logic. default FALSE, if TRUE, data will be PCA transformed using all components whose cumsum of variance should be more than variance_explained_cutoff.
#' @param removeVar numeric. default=0.2, Remove percentage of variables based on low variance.
#' @param variance_explained_cutoff numeric. default=0.8, if data_preTreat is TRUE, data will be PCA transformed using all components whose cumsum of variance should be more than variable.
#' @param method character. default = "complete", the cluster analysis method to be used. This should be one of: "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "kmeans"
#' @param min.nc numeric. default=2, minimal number of clusters, between 1 and (number of objects - 1)
#' @param max.nc numeric. default=15, maximal number of clusters, between 2 and (number of objects - 1), greater or equal to min.nc. By default, max.nc=15.
#' @param ... list. no default,params passed to NbClust::NbClust (see NbClust::NbClust for details)
#'
#' @return list. contains Best.nc (statistics for various inidice) and Best.NumberofCluster (best number of clusters).
#' @export
#'

estimate_bestNumberofClusters<-function(data,scale=c("row","column","none"),data_preTreat=T,removeVar=0.2,variance_explained_cutoff=0.8,method="complete",min.nc=2,max.nc=15,...){
  if(ncol(data)<nrow(data)){cat("sample space is less than feature space, reduction of feature space using PCA would be recommended!")}
  scale=match.arg(scale)
  if(scale=="none"){
    data<-t(data)
  }
  if(scale=="row"){
    data<-scale(t(data))
  }
  if(scale=="column"){
    data=scale(data)
  }

  if(data_preTreat){
    pca_res<-PCAtools::pca(t(data),removeVar = removeVar)
    n_components<-min(sum(cumsum(pca_res$variance)<variance_explained_cutoff)+1,nrow(data))
    data<-scale(pca_res$rotated[,pca_res$components[1:n_components]])
    res<-NbClust::NbClust(data,  min.nc=min.nc, max.nc=max.nc, method = method, index = "all",...)
    #clusters<-as.numeric(res$Best.nc)
    #clusters<-clusters[clusters %% 1==0]
    bestNumberofCluster<-max(unique(res$Best.partition),na.rm=T)
  } else {
    index_for_NbClust<-c("kl","ch","hartigan",'ccc',"scott","marriot","trcovw","tracew","friedman","rubbin",
                         "cindex","db","silhouette","duda","pseudot2","beale","ratkowsky","ball","ptbiserial","gap",
                         "frey","mcclain","gamma","gplus","tau","dunn","hubert","sdindex",'dindex',"sdbw")
    res<-lapply(index_for_NbClust,function(ind){res<-tryCatch({NbClust::NbClust(data,method=method,index=ind,min.nc = min.nc,max.nc = max.nc,...)$Best.nc}, error=function(e){return(c("Number_clusters"=NA,"Value_Index"=NA))});
    if(is.null(res)){return(c("Number_clusters"=NA,"Value_Index"=NA))};
    return(res)})
    names(res)<-index_for_NbClust
    res<-as.data.frame(res)
    bestNumberofCluster<-as.integer(names(which.max(table(as.numeric(res["Number_clusters",])))))
  }
  return(list(Best.nc=res,Best.NumberofCluster=bestNumberofCluster))
}



#' map_cluster
#' map cluster_id from query clusters to cluster_id from target clusters


#' @param query_clusters, integer vector, no default, query clusters , must be provided

#' @param target_clusters, integer vector, no default, target clusters , must be provided
#' @param bestnumberofclusters, numeric. number of best clusters.
#'
#' @return numeric. containing mapped cluster_id from target clusters
#' @export
#'

map_clusters<-function(query_clusters,target_clusters,bestnumberofclusters){
  stopifnot("query clusters should be as same length as target clusters!"=length(query_clusters)==length(target_clusters))
  cluster_table<-table(query_clusters,target_clusters)
  cluster_table<-cluster_table[order(MatrixGenerics::rowMaxs(cluster_table),decreasing=T),]
  assigned_target_cluster_ids<-NULL
  extra_k=1
  for(i in rownames(cluster_table)){
    if(length(assigned_target_cluster_ids)>=length(unique(target_clusters))){
      assigned_target_cluster_ids<-c(assigned_target_cluster_ids,as.character(length(unique(target_clusters))+extra_k))
      names(assigned_target_cluster_ids)[length(assigned_target_cluster_ids)]<-i
      extra_k=extra_k+1
    }
    cluster_table<-cluster_table[,setdiff(colnames(cluster_table),assigned_target_cluster_ids),drop=F]
    if(max(cluster_table[i,])!=0){
      assigned_target_cluster_ids<-c(assigned_target_cluster_ids,colnames(cluster_table)[which.max(cluster_table[i,])])
      names(assigned_target_cluster_ids)[length(assigned_target_cluster_ids)]<-i
    } else {
      j=bestnumberofclusters+1
      assigned_target_cluster_ids<-c(assigned_target_cluster_ids,as.character(j))
      names(assigned_target_cluster_ids)[length(assigned_target_cluster_ids)]<-i
      j=j+1
    }
  }
  return(as.integer(assigned_target_cluster_ids[order(names(assigned_target_cluster_ids))]))
}


#' kmeansCluster
#'
#' an unified call interface for kmeans
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to kmeans
#'
#' @return numeric. cluster ids
#' @export
#'

kmeansCluster<-function(data,k,...){return(stats::kmeans(t(data),centers=k,...)$cluster)}
#' pamCluster
#'
#' an unified call interface for pam
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to pam
#'
#' @return numeric. cluster ids
#' @export
#'

pamCluster<-function(data,k,...){return(cluster::pam(t(data),k = k,...)$clustering)}
#' hclustCluster
#'
#' an unified call interface for hclust
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to cutree
#'
#' @return numeric. cluster ids
#' @export
#'

hclustCluster<-function(data,k,...){
  hclust.out <- stats::hclust(dist(t(data)))
  hclust_clusters<-stats::cutree(hclust.out,k=k,...)
  return(hclust_clusters)
}
#' fuzzyCluster
#'
#' an unified call interface for fuzzy
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to fanny
#'
#' @return numeric. cluster ids
#' @export
#'

fuzzyCluster<-function(data,k,...){return(cluster::fanny(t(data),k=k,...)$clustering)}
#' mclustCluster
#'
#' an unified call interface for mclust
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to Mclust
#'
#' @return numeric. cluster ids
#' @export
#'

mclustCluster<-function(data,k,...){return(mclust::Mclust(t(data),G=k,...)$classification)}
#' apclustCluster
#'
#' an unified call interface for apclust
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to apclusterK
#'
#' @return numeric. cluster ids
#' @export
#'

apclustCluster<-function(data,k,...){
  apclust_clusters<-apcluster::apclusterK(s=apcluster::negDistMat(r=2),x=t(data),K=k,...)
  apclust_clusters<-rep(1:k,times=sapply(apclust_clusters@clusters,length))[order(unlist(apclust_clusters@clusters))]
  names(apclust_clusters)<-colnames(data)
  return(apclust_clusters)
}
#' hdbscanCluster
#'
#' an unified call interface for hdbscan
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to hdbscan
#'
#' @return numeric. cluster ids
#' @export
#'

hdbscanCluster<-function(data,k,...){return(dbscan::hdbscan(t(data),minPts = k,...)$cluster+1)}
#' mclCluster
#'
#' an unified call interface for mcl
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to mcl
#'
#' @return numeric. cluster ids
#' @export
#'

mclCluster<-function(data,k,...){
  cor_mat<-cor(data)
  mcl_clusters<-MCL::mcl(cor_mat,addLoops = T,ESM=T,...)$Cluster
  names(mcl_clusters)<-colnames(data)
  return(mcl_clusters)
}
#' speccCluster
#'
#' an unified call interface for specc
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to specc
#'
#' @return numeric. cluster ids
#' @export
#'

speccCluster<-function(data,k,...){
  specc_clusters<-kernlab::specc(t(data),centers=k,...)@.Data
  names(specc_clusters)<-colnames(data)
  return(specc_clusters)
}
#' kkmeansCluster
#'
#' an unified call interface for kkmeans
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to kkmeans
#'
#' @return numeric. cluster ids
#' @export
#'

kkmeansCluster<-function(data,k,...){
  kkmeans_cluster<-kernlab::kkmeans(t(data),centers=k,...)@.Data
  names(kkmeans_cluster)<-colnames(data)
  return(kkmeans_cluster)
}
#' skmeansCluster
#'
#' an unified call interface for skmeans
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to skmeans
#'
#' @return numeric. cluster ids
#' @export
#'

skmeansCluster<-function(data,k,...){
  skmeans_cluster<-skmeans::skmeans(x=t(data),k=k,...)$cluster
  names(skmeans_cluster)<-colnames(data)
  return(skmeans_cluster)
}

#' nmfCluster
#'
#' an unified call interface for nmf
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to nmf
#'
#' @return numeric. cluster ids
#' @export
#'

nmfCluster<-function(data,k,...){
  data<-(data-min(data,na.rm=T))/(max(data,na.rm=T)-min(data,na.rm=T))
  fit = NMF::nmf(data, rank = k, ...)
  nmf_cluster<-apply(fit@fit@H, 2, which.max)
  names(nmf_cluster)<-colnames(data)
  return(nmf_cluster)
}
#' somCluster
#'
#' an unified call interface for som
#'
#' @param data data.frame. data need to be clustered.
#' @param k numeric. predefined k clusters
#' @param ... list. extra parameter passed to som
#'
#' @return numeric. cluster ids
#' @export
#'

somCluster<-function(data,k,...){
  kr = floor(sqrt(ncol(data)))
  somfit = kohonen::som(t(data), grid = kohonen::somgrid(kr, kr, "hexagonal"), ...)
  m = somfit$codes[[1]]
  m = m[seq_len(nrow(m)) %in% somfit$unit.classif, ]
  cl = stats::cutree(stats::hclust(stats::dist(m)), k)
  group = numeric(ncol(data))
  for(cl_unique in unique(cl)) {
    ind = as.numeric(gsub("V", "", names(cl)[which(cl == cl_unique)]))
    l = somfit$unit.classif %in% ind
    group[l] = cl_unique
  }
  names(group)<-colnames(data)
  return(group)
}



#' multiCluster
#' estimate clustering using multiple clustering algorithms, such as "kmeans","pam","hclust","fuzzy","mclust","apclust","hdbscan","MCL","specc","kkmeans","SKmeans","NMF","SOM"

#' @param data dataframe or matrix. no default, gene expression data(or matrix), must be provided
#' @param scale character. default ="row",direction for scale data
#' @param bestnumberofclusters integer. no default, optimal number of clusters, if missing, calculated by estimate_bestNumberofClusters
#' @param data_preTreat logic.default FALSE, if TRUE, data will be PCA transformed using all components whose cumsum of variance should be more than variance_explained_cutoff
#' @param removeVar numeric. default=0.2, Remove percentage of variables based on low variance
#' @param variance_explained_cutoff numeric. default=0.8, if data_preTreat is TRUE, data will be PCA transformed using all components whose cumsum of variance should be more than variable.
#' @param nbclust_method character. default = "complete", the cluster analysis method to be used. This should be one of: "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "kmeans".
#' @param min.nc numeric. default=2, minimal number of clusters, between 1 and (number of objects - 1)
#' @param max.nc numeric. default=15, maximal number of clusters, between 2 and (number of objects - 1), greater or equal to min.nc. By default, max.nc=15.
#' @param cluster_methods character. default=c("kmeans","pam","hclust","fuzzy","mclust","apcluster","hdbscan","MCL","specc","kkmeans","SKmeans","NMF","SOM"), various method used for clustering
#' @param base_cluster_method character. no default, if missing, the most correlated method will be used
#'
#' @return list. containing best partition of sample, and co-clusters derived from multiple clustering algorithms.
#' @export
#'

multiCluster<-function(data,scale=c("row","column","none"),bestnumberofclusters,data_preTreat=F,removeVar=0.2,variance_explained_cutoff=0.8,nbclust_method="complete",min.nc=2,max.nc=15,cluster_methods=c("kmeans","pam","hclust","fuzzy","mclust","apclust","hdbscan","MCL","specc","kkmeans","skmeans","nmf","som"),base_cluster_method){
  scale=match.arg(scale)
  Best.partition=NULL
  if(missing(bestnumberofclusters)){
    bnc<-estimate_bestNumberofClusters(data,scale=scale,data_preTreat=data_preTreat,removeVar = removeVar, variance_explained_cutoff = variance_explained_cutoff,method = nbclust_method,min.nc=min.nc,max.nc=max.nc)
    bestnumberofclusters<-bnc$Best.NumberofCluster
    Best.partition=bnc$Best.nc$Best.partition
    cat("The best number of clusters is ",bestnumberofclusters,"\n\n")
  }
  data_o<-data
  if(scale=="row"){
    data<-t(scale(t(data)))
  }
  if(scale=="column"){
    data=t(scale(data))
  }
  kmeans_clusters<-NULL
  pam_clusters<-NULL
  hclust_clusters<-NULL
  fuzzy_clusters<-NULL
  mclust_clusters<-NULL
  apcluster_clusters<-NULL
  hdbscan_clusters<-NULL
  mcl_clusters<-NULL
  specc_clusters<-NULL
  kkmeans_clusters<-NULL
  skmeans_clusters<-NULL
  nmf_clusters<-NULL
  som_clusters<-NULL

  if("kmeans" %in% cluster_methods){
    kmeans_clusters<-kmeansCluster(data,k = bestnumberofclusters)
  }
  if("pam" %in% cluster_methods){
    pam_clusters<-pamCluster(data,k = bestnumberofclusters)
  }
  if("hclust" %in% cluster_methods){
    hclust_clusters<-hclustCluster(data,k=bestnumberofclusters)
  }
  if("fuzzy" %in% cluster_methods){
    fuzzy_clusters<-fuzzyCluster(data,k=bestnumberofclusters)
  }
  if("mclust" %in% cluster_methods){
    mclust_clusters<-mclustCluster(data,k=bestnumberofclusters)
  }

  if("apclust" %in% cluster_methods){
    apclust_clusters<-apclustCluster(data,k=bestnumberofclusters)
  }
  if("hdbscan" %in% cluster_methods){
    hdbscan_clusters<-hdbscanCluster(data,k = bestnumberofclusters)
  }
  if("MCL" %in% cluster_methods){
    mcl_clusters<-mclCluster(data,k=bestnumberofclusters)
  }
  if("specc" %in% cluster_methods){
    specc_clusters<-speccCluster(data,k=bestnumberofclusters)
  }
  if("kkmeans" %in% cluster_methods){
    kkmeans_clusters<-kkmeansCluster(data,k=bestnumberofclusters)
  }
  if("skmeans" %in% cluster_methods){
    skmeans_clusters<-skmeansCluster(data,k=bestnumberofclusters)
  }
  if("nmf" %in% cluster_methods){
    nmf_clusters<-nmfCluster(data_o,k=bestnumberofclusters)
  }
  if("som" %in% cluster_methods){
    som_clusters<-somCluster(data,k=bestnumberofclusters)
  }
  res<-rbind(kmeans_clusters,pam_clusters,hclust_clusters,fuzzy_clusters,mclust_clusters,apclust_clusters,hdbscan_clusters,mcl_clusters,specc_clusters,kkmeans_clusters,skmeans_clusters,nmf_clusters,som_clusters)
  rownames(res)<-cluster_methods

  if(missing(base_cluster_method)){base_cluster_method=names(which.max(colSums(cor(t(res)))))}
  res<-as.data.frame(t(as.data.frame(lapply(as.data.frame(t(res)),function(col){map_clusters(col,res[base_cluster_method,],bestnumberofclusters = bestnumberofclusters)[col]}))))
  res_<-as.data.frame(matrix(paste("Cluster_",as.matrix(res),sep=""),nrow=nrow(res)))
  rownames(res_)<-rownames(res)
  colnames(res_)<-colnames(data)
  return(list(Best.partition=Best.partition,CoClusters=res_))
}


#' consensusCluster
#' consensus clustering using bootstrap or(and) noise addition of expression

#' @param data, dataframe or matrix, no default, gene expression data(or matrix), must be provided
#' @param scale, character, default ="row",direction for scale data

#' @param method, character, default="bootstrap",  method used to produce subset expression for clustering
#' @param subFeatureSize, numeric, default=0.8, feature pencentage of subFeatureSize will be bootstrapped
#' @param subSampleSize, numeric, default=1, sample pencentage of subSampleSize will be bootstrapped
#' @param noise, numeric, default=1, noise with variance of noise defined unit will be added onto expression

#' @param cutFUN, function vector, no default, clustering function, must be provided, such as cutHclust, cutKmeans, cutPam, and cutRepeatedKmeans, see ClassDiscovery for details or kmeansCluster,pamCluster,hclustCluster,fuzzyCluster,mclustCluster,apclustCluster,hdbscanCluster,mclCluster,speccCluster,kkmeansCluster,skmeansCluster,nmfCluster,somCluster
#' @param nTimes, integer, default=100, times of iteration of Clustering
#' @param clusters, integer vector, default=2, predefined number of clusters

#' @param verbose, logic, default FALSE, if TRUE, print detailed process information

#' @param ..., list, no default, params passed to cutFUN
#'
#' @return data.frame, containing possibility of co-clustering
#' @export
#'


consensusCluster<-function(data,scale=c("row","column","none"),method=c("bootstrap","perturb","combine"),subFeatureSize=0.8,subSampleSize=1,noise=1,cutFUN,nTimes=100,clusters=2,verbose=F,...){
  #	A function that, given a data matrix, returns a vector of cluster assignments. Examples of functions with this behavior are cutHclust, cutKmeans, cutPam, and cutRepeatedKmeans, or kmeansCluster,pamCluster,hclustCluster,fuzzyCluster,mclustCluster,apclustCluster,hdbscanCluster,mclCluster,speccCluster,kkmeansCluster,skmeansCluster,nmfCluster,somCluster
  scale=match.arg(scale)
  if(scale=="row"){
    data<-t(scale(t(data)))
  }
  if(scale=="column"){
    data=t(scale(data))
  }
  method=match.arg(method)
  if(missing(cutFUN)){cutFUN=c(kmeansCluster,pamCluster,hclustCluster,fuzzyCluster,mclustCluster,apclustCluster,hdbscanCluster,mclCluster,speccCluster,kkmeansCluster,skmeansCluster,nmfCluster,somCluster)}
  N <- ncol(data)
  subFeatureSize <- as.integer(nrow(data)*subFeatureSize)
  subSampleSize <- as.integer(ncol(data)*subSampleSize)
  #  stableSampling<-
  stableMatch <- matrix(0, nrow = N, ncol = N,)
  rownames(stableMatch)<-colnames(data)
  colnames(stableMatch)<-colnames(data)
  for (i1 in 1:nTimes) {
    if(method=="bootstrap"){
      tempData <- data[sample(1:nrow(data), subFeatureSize, replace = F),sample(1:ncol(data), subSampleSize, replace = F)]
    }
    if(method=="perturb"){
      tempData <- data + matrix(rnorm(N * nrow(data), 0, noise),ncol = N)
    }
    if(method=="combine"){
      tempData <- data[sample(1:nrow(data), subFeatureSize, replace = F),sample(1:ncol(data), subSampleSize, replace = F) ]
      tempData <- tempData + matrix(rnorm(ncol(tempData) * nrow(tempData), 0, noise),ncol = ncol(tempData))
    }

    if (verbose) {
      cat(paste("[", i1, "] ", nrow(tempData), " ", sep = ""))
      if (i1%%10 == 0)
        cat("\n")
    }
    for(k in clusters){
      for(cutfun in cutFUN){
        tempCut <- cutfun(tempData, k=k,...)
        tempMatch <- matrix(0, nrow = N, ncol = N)
        rownames(tempMatch)<-colnames(data)
        colnames(tempMatch)<-colnames(data)

        for (i2 in 1:k) {
          for(samp1 in names(tempCut)){
            for(samp2 in names(tempCut)){
              tempMatch[samp1, samp2] <- ifelse(tempCut[samp1]==tempCut[samp2],1,0)
            }
          }
        }
        stableMatch <- stableMatch + tempMatch
      }
    }
  }
  if (verbose)
    cat("\n")
  result=stableMatch/stableMatch[row(stableMatch)==col(stableMatch)]
  return(result)
}

#' stableCluster
#' stable clustering using bootstrap or(and) noise addition of expression

#' @param data, dataframe or matrix, no default, gene expression data(or matrix), must be provided
#' @param scale, character, default ="row",direction for scale data

#' @param method, character, default="bootstrap",  method used to produce subset expression for clustering
#' @param subFeatureSize, numeric, default=0.8, feature pencentage of subFeatureSize will be bootstrapped
#' @param subSampleSize, numeric, default=1, sample pencentage of subSampleSize will be bootstrapped
#' @param noise, numeric, default=1, noise with variance of noise defined unit will be added onto expression

#' @param cutFUN, function vector, no default, clustering function, must be provided, such as cutHclust, cutKmeans, cutPam, and cutRepeatedKmeans, see ClassDiscovery for details or kmeansCluster,pamCluster,hclustCluster,fuzzyCluster,mclustCluster,apclustCluster,hdbscanCluster,mclCluster,speccCluster,kkmeansCluster,skmeansCluster,nmfCluster,somCluster
#' @param nTimes, integer, default=100, times of iteration of Clustering
#' @param clusters, integer vector, default=2, predefined number of clusters

#' @param verbose, logic, default FALSE, if TRUE, print detailed process information

#' @param ..., list, no default, params passed to cutFUN
#'
#' @return data.frame, containing percentage of co-clustering
#' @export
#'


stableCluster<-function(data,scale=c("row","column","none"),method=c("bootstrap","perturb","combine"),subFeatureSize=0.8,subSampleSize=1,noise=1,cutFUN,nTimes=100,clusters=2,verbose=F,...){
  #	A function that, given a data matrix, returns a vector of cluster assignments. Examples of functions with this behavior are cutHclust, cutKmeans, cutPam, and cutRepeatedKmeans, or kmeansCluster,pamCluster,hclustCluster,fuzzyCluster,mclustCluster,apclustCluster,hdbscanCluster,mclCluster,speccCluster,kkmeansCluster,skmeansCluster,nmfCluster,somCluster
  scale=match.arg(scale)
  if(scale=="row"){
    data<-t(scale(t(data)))
  }
  if(scale=="column"){
    data=t(scale(data))
  }
  method=match.arg(method)
  if(missing(cutFUN)){cutFUN=c(kmeansCluster,pamCluster,hclustCluster,fuzzyCluster,mclustCluster,apclustCluster,hdbscanCluster,mclCluster,speccCluster,kkmeansCluster,skmeansCluster,nmfCluster,somCluster)}
  N <- ncol(data)
  subFeatureSize <- as.integer(nrow(data)*subFeatureSize)
  subSampleSize <- as.integer(ncol(data)*subSampleSize)
  stableSampling<-matrix(0, nrow = N, ncol = N,)
  rownames(stableSampling)<-colnames(data)
  colnames(stableSampling)<-colnames(data)

  stableMatch <- matrix(0, nrow = N, ncol = N,)
  rownames(stableMatch)<-colnames(data)
  colnames(stableMatch)<-colnames(data)

  for (i1 in 1:nTimes) {
    if(method=="bootstrap"){
      tempData <- data[sample(1:nrow(data), subFeatureSize, replace = F),sample(1:ncol(data), subSampleSize, replace = F)]
    }
    if(method=="perturb"){
      tempData <- data + matrix(rnorm(N * nrow(data), 0, noise),ncol = N)
    }
    if(method=="combine"){
      tempData <- data[sample(1:nrow(data), subFeatureSize, replace = F),sample(1:ncol(data), subSampleSize, replace = F) ]
      tempData <- tempData + matrix(rnorm(ncol(tempData) * nrow(tempData), 0, noise),ncol = ncol(tempData))
    }

    if (verbose) {
      cat(paste("[", i1, "] ", nrow(tempData), " ", sep = ""))
      if (i1%%10 == 0)
        cat("\n")
    }
    for(samp1 in colnames(tempData)){
      for(samp2 in colnames(tempData)){
        stableSampling[samp1, samp2] <- stableSampling[samp1, samp2]+1
      }
    }

    for(k in clusters){
      for(cutfun in cutFUN){
        tempCut <- cutfun(tempData, k=k,...)
        tempMatch <- matrix(0, nrow = N, ncol = N)
        rownames(tempMatch)<-colnames(data)
        colnames(tempMatch)<-colnames(data)

        for (i2 in 1:k) {
          for(samp1 in names(tempCut)){
            for(samp2 in names(tempCut)){
              tempMatch[samp1, samp2] <- ifelse(tempCut[samp1]==tempCut[samp2],1,0)
            }
          }
        }
        stableMatch <- stableMatch + tempMatch
      }
    }
  }
  if (verbose)
    cat("\n")
  result=stableMatch/length(clusters)/length(cutFUN)/stableSampling
  return(result)
}


#' hCluster_Surv
#' overall survival analysis for clustering (grouping)

#' @param heatmap, ComplexHeatmap object, no default, a complexheatmap object created by ComplexHeatmap::Heatmap,  must be provided

#' @param clinics, data.frame, no default,  clinical information, must be provided
#' @param survival_col, character, default="OverallSurvival", overall survival column
#' @param status_col, character, default="VitalStatus", vital status column

#' @param contrasts, character vector, default missing, cluster contrasts vector for logrank test

#' @param palette, character vector, default=c("blue","green","red"), colors for KM_curve plot

#' @param ..., list, no default, params passed to kaplan_meier_plot
#'
#' @return ggplot, KM_plot stratified by clusters
#' @export
#'



hCluster_Surv<-function(heatmap,clinics,survival_col="OverallSurvival",status_col="VitalStatus",contrasts,palette=c("blue","green","red"),...){
  colnames(clinics)[colnames(clinics)==survival_col]<-"Survival_"
  colnames(clinics)[colnames(clinics)==status_col]<-"Status_"

  clusters=ComplexHeatmap::column_order(heatmap)
  names(clusters)<-paste("Cluster_",1:length(clusters),sep="")
  clusters<-stack(clusters)
  clusters<-clusters[order(clusters[["values"]]),]

  clinics[["Cluster"]]<-as.character(clusters[["ind"]])

  if(missing(contrasts)){
    stopifnot("number of palette shoud be equal number of clusters"=length(palette)==length(unique(clinics[["Cluster"]])))
    Surv<-clinics %>% survivalAnalysis::analyse_survival(dplyr::vars(Survival_,Status_),by=Cluster)
    kp<-survivalAnalysis::kaplan_meier_plot(Surv,
                          break.time.by="breakByMonthYear",
                          xlab="Survival (month)",
                          legend.title="Cluster",
                          hazard.ratio=TRUE,
                          risk.table=TRUE,
                          table.layout="clean",
                          ggtheme=ggplot2::theme_bw(10),
                          palette=palette,...)
  } else {
    palette<-palette[match(contrasts,paste("Cluster_",1:length(unique(clinics[["Cluster"]])),sep=""))]
    clinics<-clinics[clinics[["Cluster"]] %in% contrasts,]
    Surv<-clinics %>% survivalAnalysis::analyse_survival(dplyr::vars(Survival_,Status_),by=Cluster)
    kp<-survivalAnalysis::kaplan_meier_plot(Surv,
                          break.time.by="breakByMonthYear",
                          xlab="Survival (month)",
                          legend.title="Cluster",
                          hazard.ratio=TRUE,
                          risk.table=TRUE,
                          table.layout="clean",
                          ggtheme=ggplot2::theme_bw(10),
                          palette=palette,...)
  }
  return(kp)
}

#' check_low_expression
#'
#' check low expressed gene percentage per sample
#'
#' @param expressions data.frame. mRNA expression data.frame.
#' @param low_expression_cutoff numeric. mRNA expression lower than value will be
#' @param low_expression_pct_outlier_factor numeric. low_expression_pct_outlier_factor times cohort average low expressed gene percentage will be used to determine whether sample with too much low expressed genes
#'
#' @return low expressed gene percentage per sample
#' @export
#'

check_low_expression<-function(expressions,low_expression_cutoff=1,low_expression_pct_outlier_factor=1.5){
  tatal_low_expression<-sum(expressions<low_expression_cutoff,na.rm=T)
  average_pct_low_expression<-tatal_low_expression/(nrow(expressions)*ncol(expressions))*100
  cat("On average, every sample have ",average_pct_low_expression,"% low expression genes.\n\n")
  sample_pct_low_expression<-colSums(expressions<low_expression_cutoff)/nrow(expressions)*100
  outlier_sample_pct_low_expression<-sample_pct_low_expression[sample_pct_low_expression>average_pct_low_expression*low_expression_pct_outlier_factor]
  if(length(outlier_sample_pct_low_expression)==0){
    cat("distribution of low expression gene for every sample is similar.")
  } else{
    cat("sample",paste(names(outlier_sample_pct_low_expression),collapse = ","),"looks having too many low expression genes: ",paste(outlier_sample_pct_low_expression,collapse=","),"% respectively.\n\n")
  }
  return(sample_pct_low_expression)
}


#' pathway_gene_table
#' produce a table containing log2 value of fold change of gene for each pathway, internally used by gsea

#'
#' @param pathways list or gmtpathway. signaling pathway or geneset
#' @param stats numeric. a numeric vector of stats , such as foldchange.
#'
#' @return data.frame. results with pathway as column names, with gene as rownames, with stats as filled value
#' @export
#'

pathway_gene_table<-function(pathways,stats){
  stats<-data.frame(Gene_ID=names(stats),logFC=stats)
  genes_ordered_by_freq<-names(genes_freq<-sort(table(Reduce(c,pathways))[intersect(stats[["Gene_ID"]],unique(Reduce(c,pathways)))],decreasing = T))
  results<-data.frame(Gene=genes_ordered_by_freq)
  for(pathway in names(pathways)){
    genes_of_pathway<-intersect(genes_ordered_by_freq,pathways[[pathway]])
    results[[pathway]]=NA
    results[[pathway]][match(genes_of_pathway,genes_ordered_by_freq)]<-stats[["logFC"]][match(genes_of_pathway,stats[["Gene_ID"]])]
  }
  return(results)
}

#' fgseatableplot
#' produce a gsea tableplot,including"Pathway", "Gene ranks", "NES", "pval", "padj" columns, internally used by gsea
#' replacement for fgsea::plotGseaTable

#' @param pathways list or gmtpathway. signaling pathway or geneset
#' @param stats numeric. a numeric vector of stats , such as foldchange.
#' @param fgseaRes data.frame. result from fgsea
#' @param gseaParam  numeric. parameter like distance dimension
#' @param colwidths numeric. column width for layout.
#' @param render logic. plot or not.
#'
#' @return ggplot. modified gsea table plot
#' @export
#'

fgseatableplot<-function (pathways, stats, fgseaRes, gseaParam = 1, colwidths = c(5, 3, 3, 1.2, 1.2), render = TRUE)
{
  rnk <- rank(-stats)
  ord <- order(rnk)
  statsAdj <- stats[ord]
  statsAdj <- sign(statsAdj) * (abs(statsAdj)^gseaParam)
  statsAdj <- statsAdj/max(abs(statsAdj))
  pathways <- lapply(pathways, function(p) {
    unname(as.vector(na.omit(match(p, names(statsAdj)))))
  })

  pathways <- pathways[sapply(pathways, length) > 0]
  ps <- lapply(names(pathways), function(pn) {
    p <- pathways[[pn]]
    annotation <- fgseaRes[match(pn, fgseaRes$pathway), ]
    list(grid::textGrob(pn, just = "right", x = grid::unit(0.95, "npc")),
         ggplot2::ggplot() +
           ggplot2::geom_segment(ggplot2::aes(x = p, xend = p, y = 0, yend = statsAdj[p]), size = 0.2) +
           ggplot2::scale_x_continuous(limits = c(0, length(statsAdj)), expand = c(0, 0)) +
           ggplot2::scale_y_continuous(limits = c(-1, 1), expand = c(0, 0)) +
           ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
           ggplot2::theme(panel.background = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                 axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                 panel.grid = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                 plot.margin = rep(grid::unit(0, "null"), 4), panel.spacing = rep(grid::unit(0, "null"), 4)),
         #if preper point, use following code
         #ggplot2::ggplot()+ggplot2::geom_point(ggplot2::aes(x=fgseaRes$NES[fgseaRes$pathway==pn],y=0,color=I(ifelse(sign(fgseaRes$NES[fgseaRes$pathway==pn])==1,"green","red")))) +
         # ggplot2::scale_x_continuous(limits = c(min(fgseaRes$NES,na.rm=T)*1.1, max(max(fgseaRes$NES,na.rm=T)*1.1,0)), expand = c(0, 0)) +
         #ggplot2::scale_y_continuous(limits = c(-1, 1), expand = c(0, 0)) +
         #ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
         #ggplot2::theme((panel.background = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
         #axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
         #panel.grid = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
         #plot.margin = rep(grid::unit(0, "null"), 4), panel.spacing = rep(grid::unit(0, "null"), 4)),
         ggplot2::ggplot()+ggplot2::geom_rect(ggplot2::aes(xmin=0,xmax=fgseaRes$NES[fgseaRes$pathway==pn],ymin=-0.6,ymax=0.6),fill=ifelse(sign(fgseaRes$NES[fgseaRes$pathway==pn])==1,"green","red")) +
           ggplot2::scale_x_continuous(limits = c(min(fgseaRes$NES,na.rm=T)*1.1, max(max(fgseaRes$NES,na.rm=T)*1.1,0)), expand = c(0, 0)) +
           ggplot2::scale_y_continuous(limits = c(-1, 1), expand = c(0, 0)) +
           ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
           ggplot2::theme(panel.background = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                 axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                 panel.grid = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                 plot.margin = rep(grid::unit(0, "null"), 4), panel.spacing = rep(grid::unit(0, "null"), 4)),
         #textGrob(sprintf("%.2f", annotation$NES)),
         grid::textGrob(sprintf("%.1e", annotation$pval)),
         grid::textGrob(sprintf("%.1e", annotation$padj)))
  })
  rankPlot_segment <- ggplot2::ggplot() + ggplot2::geom_blank() + ggplot2::scale_x_continuous(limits = c(0, length(statsAdj)), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(-1,1), expand = c(0, 0)) + ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
    ggplot2::theme(panel.background = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),axis.title = ggplot2::element_blank(), plot.margin = grid::unit(c(0, 0, 0.5, 0), "npc"), panel.spacing = grid::unit(c(0, 0, 0, 0), "npc"))

  rankPlot_rect <- ggplot2::ggplot() + ggplot2::geom_blank() + ggplot2::scale_x_continuous(limits = c(min(fgseaRes$NES)*1.1, max(fgseaRes$NES)*1.1), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(-1,1), expand = c(0, 0)) + ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
    ggplot2::theme(panel.background = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),axis.title = ggplot2::element_blank(), plot.margin = grid::unit(c(0, 0, 0.5, 0), "npc"), panel.spacing = grid::unit(c(0, 0, 0, 0), "npc"))

  grobs <- c(lapply(c("Pathway", "Gene ranks", "NES", "pval", "padj"), grid::textGrob), unlist(ps, recursive = FALSE), list(grid::nullGrob(), rankPlot_segment, rankPlot_rect, grid::nullGrob(), grid::nullGrob()))

  grobsToDraw <- rep(colwidths != 0, length(grobs)/length(colwidths))

  p <- gridExtra::arrangeGrob(grobs = grobs[grobsToDraw], ncol = sum(colwidths != 0), widths = colwidths[colwidths != 0])
  if (render) {
    grid::grid.draw(p)
  }
  else {
    p
  }
}

#' gsea
#' gene set enrichment analysis using fast gsea

#' @param statistics, dataframe or matrix, no default, statistics from comparisions such as dge_limma,must contain logFold and p.value, must be provided
#' @param output_dir character, default current directory, data from this function will be saved under this directory

#' @param logFC_col, character, default="logFC",  column for log FoldChange
#' @param pval_col, character, default="P.Value", column for P value

#' @param pathways, list, no default, genesets for gsea, refer fgsea::gmtPathways

#' @param enrichment_padj_cutoff, numeric, default=0.05, geneset will be regarded as significant if padj value less or equal to enrichment_padj_cutoff
#' @param pathway_gene_table_file, character, no default, file name for saving gene logFC information for each significant pathway
#' @param fgseatableplot_file, character, default="fgseatableplot.tiff", file name for saving gsea table plot
#' @param enrich_pathways, character, default="up2down2", if TRUE, information about how many up-regulated(or down-regulated) geneset will be plot individually

#' @param enrichment_map, logic, default TRUE, if TRUE, enrichment of pathway will be conducted
#' @param pval_cutoff, numeric, default=0.05, genes wigh p.value less or equal to pval_cutoff will be regarded as significant changed gene and feeded onto enrichment_map
#' @param FC_cutoff, numeric, default=1.5,genes with logFC more than or equal to FC_cutoff will be regarded as up-regulated gene, similarly, genes with logFC less than or equal to negative FC_cutoff will be regarded as down-regulated gene
#' @param kappa_cutoff, numeric, default=0.3,pathways with kappa values more than or equal to kappa_cutoff will be regared as close pathways,otherwise, they are seperated

#' @param ..., list, no default, params passed to fgsea
#'
#' @return list, containing gsea table, plot,pathway gene table,plot and enrichmap table ,plot
#' @export
#'


gsea<-function(statistics,output_dir=".",logFC_col="logFC",pval_col="P.Value",pval_cutoff=0.05,pathways,enrichment_padj_cutoff=0.05,pathway_gene_table_file,fgseatableplot_file="fgseatableplot.tiff",enrich_pathways="up2down2",enrichment_map=T,FC_cutoff=1.5,kappa_cutoff=0.3,...){

  if(!dir.exists(output_dir)){dir.create(output_dir)}
  if(inherits(statistics,"data.frame")){
    stats<-statistics[[logFC_col]]
    names(stats)<-rownames(statistics)
  } else {
    stats<-statistics
  }
  fgseaRes <-fgsea::fgsea(pathways = pathways, stats = stats,minSize=15,maxSize=500,nPermSimple=10000,...)
  fgseaRes<-fgseaRes[order(fgseaRes$NES,decreasing=T),]
  sig_pathways<-pathways[fgseaRes$pathway[fgseaRes$padj<=enrichment_padj_cutoff & (!is.na(fgseaRes$padj))]]
  if(length(sig_pathways)==0) {
    cat("no significant signaling pathway was found.")
    return(NULL)
  }
  if(sum(fgseaRes$padj<=enrichment_padj_cutoff  & (!is.na(fgseaRes$padj)))>30){
    sig_pathways<-pathways[fgseaRes$pathway[order(fgseaRes$padj)][1:30]]
  }
  pathway_gene_table=pathway_gene_table(sig_pathways,stats)
  if(missing(pathway_gene_table_file)){
    pathway_gene_table_file="pathway_gene_table.csv"
  }
  write.csv(pathway_gene_table,file.path(output_dir,pathway_gene_table_file))

  tiff(filename = file.path(output_dir,fgseatableplot_file),units="in", width=15, height=5, res=300, compression = 'lzw')
  fgseatableplot(pathways = sig_pathways,stats = stats,fgseaRes = fgseaRes)
  dev.off()

  if(!is.na(enrich_pathways)){
    up_enrich_pathways<-NULL
    down_enrich_pathways<-NULL
    enrich_pathways_<-NULL
    if(grepl("up",enrich_pathways)){
      n_up_pathways<-as.numeric(unlist(regmatches(enrich_pathways,gregexpr("(?<=up)[0-9]+",enrich_pathways,perl=T))))
      up_enrich_pathways<-head(fgseaRes$pathway,n_up_pathways)
      enrich_pathways_<-c(up_enrich_pathways,down_enrich_pathways)
    }
    if(grepl("down",enrich_pathways)){
      n_down_pathways<-as.numeric(unlist(regmatches(enrich_pathways,gregexpr("(?<=down)[0-9]+",enrich_pathways,perl=T))))
      down_enrich_pathways<-tail(fgseaRes$pathway,n_down_pathways)
      enrich_pathways_<-c(up_enrich_pathways,down_enrich_pathways)
    }
    if(is.null(enrich_pathways_)){enrich_pathways_<-enrich_pathways}
  }
  enrichpathwaysplot<-list()
  for(enrich_pathway in enrich_pathways_){
    enrich_filename= paste(enrich_pathway,".tiff",sep="")
    tiff(filename = file.path(output_dir,enrich_filename),units="in",width=6,height=4,res=300,compression='lzw')
    plot_enrichment<-fgsea::plotEnrichment(pathways[[enrich_pathway]],stats)+ggplot2::labs(title=enrich_pathway)
    print(plot_enrichment)
    dev.off()
    enrichpathwaysplot[[enrich_pathway]]<-paste(enrich_pathway,".tiff",sep="")
  }
  enrichment_map_data<-NULL
  if(enrichment_map){
    sig_genes<-rownames(statistics)[statistics[[pval_col]]<=pval_cutoff]
    enrichment_map_data<-fgseaRes[fgseaRes$padj<=enrichment_padj_cutoff & (!is.na(fgseaRes$padj)),]
    enrichment_map_data<-data.frame(ID=paste("pathway",1:nrow(enrichment_map_data),sep="_"),
                                    Term_Description=enrichment_map_data[["pathway"]],
                                    lowest_p=enrichment_map_data[["padj"]])
    changed_genes<-sapply(enrichment_map_data[["Term_Description"]],function(path){up_regulated=na.omit(pathway_gene_table[["Gene"]][pathway_gene_table[[path]]>=FC_cutoff]);
    up_regulated<-up_regulated[up_regulated %in% sig_genes];
    down_regulated=na.omit(pathway_gene_table[["Gene"]][pathway_gene_table[[path]]<=(-FC_cutoff)]);
    down_regulated<-down_regulated[down_regulated %in% sig_genes];
    return(c("Up_regulated"=paste(up_regulated,collapse = ", "),"Down_regulated"=paste(down_regulated,collapse = ", ")))
    })
    changed_genes<-as.data.frame(t(changed_genes))
    assertthat::are_equal(enrichment_map_data$Term_Description,rownames(changed_genes))
    enrichment_map_data<-cbind(enrichment_map_data,changed_genes)
    enrichment_map_data<-enrichment_map_data[(enrichment_map_data[["Up_regulated"]]!="") | (enrichment_map_data[["Down_regulated"]]!=""),]
    if(nrow(enrichment_map_data)>=2 & (length(unique(enrichment_map_data$Up_regulated))>2 | length(unique(enrichment_map_data$Down_regulated))>2)){
      tiff(filename = file.path(output_dir,"enrichment_map.tiff"),units="in", width=8, height=8, res=300, compression = 'lzw')
      require(pathfindR)
      enrichment_map_data<-pathfindR::cluster_enriched_terms(enrichment_map_data,use_description = T,plot_clusters_graph = T,plot_dend=T,kappa_threshold=kappa_cutoff)
      dev.off()
    } else{
      cat("rows of enrichment_map_data is less than 2. therefore, no enriched terms plot will be produced.")
    }
  }

  return(list(fgseatable=fgseaRes,sig_pathways=sig_pathways,pathway_gene_table=pathway_gene_table,enrichment_map_data=enrichment_map_data,pathway_gene_table_file=pathway_gene_table_file,fgseatableplot_file=fgseatableplot_file,enrichpathwaysplot=enrichpathwaysplot))
}


#' goEnrich
#' enrich analysis based on overpresentation of GO

#' @param statistics, dataframe, no default, limma comparison results
#' @param pval_col, character vector, default c("P.Value","adj.P.Val"), column for pvalue
#' @param logFC_col, character vector, default "logFC", column for log Fold Change
#' @param pval_cutoff, numeric vector, default 0.05,  pvalue cutoff
#' @param logFC_cutoff, numeric vector, default 1,  logFC cutoff

#' @param genes, character vector, no default, gene symbol list
#' @param up_genes, character vector, no default, gene symbol list , must be provided if genes not provided
#' @param down_genes, character vector, no default, gene symbol list , must be provided if genes not provided
#' @param padj_cutoff numeric. cutoff of adjusted p value.
#' @param output_dir character. output directory.

#' @param ont, character, default ="BP",GO ontology,such as "MF","BP","CC"
#' @param enrichGO_params, list, default NULL, parameters passed to clusterProfiler::enrichGO, for details see clusterProfiler::enrichGO

#' @param rendergodagplot, logic, default TRUE, if TRUE GO DAG plot will be drawed
#' @param dagplot_params, list, default NULL, parameters passed to enrichplot::goplot, for details see enrichplot::goplot

#' @param renderdotplot, logic, default TRUE, if TRUE GO dot plot will be drawed
#' @param dotplot_params, list, default NULL, parameters passed to enrichplot::dotplot, for details see enrichplot::dotplot

#' @param rendersemanticemapplot, logic, default TRUE, if TRUE GO semantic enrich map plot will be drawed
#' @param emapplot_params, list, default NULL, parameters passed to enrichplot::emapplot, for details see enrichplot::emapplot

#' @param rendercnetplot, logic, default TRUE, if TRUE GO gene-term network plot will be drawed
#' @param cnetplot_params, list, default NULL, parameters passed to enrichplot::cnetplot, for details see enrichplot::cnetplot

#' @param qvalue_cutoff, numeric, default=0.05, GO term with less than qvalue_cutoff will be regarded as significant term
#' @param similarity_obj, character vector, default=c("gene","term"), term similarity matrix will be calculated based on significant gene or term gene
#' @param term_similarity_params, list, default NULL, parameters passed to simplifyEnrichment::term_similarity(or GO_similarity), for details see simplifyEnrichment::term_similarity(or GO_similarity)

#' @param simplifygo, logic, default TRUE, if TRUE simplified GO analysis will be run and simplified GO cluste plot will be drawed
#' @param simplifygo_params, list, default NULL, parameters passed to simplifyEnrichment::simplifyGO, for details see  simplifyEnrichment::simplifyGO

#' @param enrichmap, logic, default TRUE, if TRUE GO enrichmap plot will be drawed
#' @param termsimilarity_cutoff, numeric, default=0.2, termsimilarity graph edge with weight less than the value will be discarded
#' @param enrichmap_params, list, default NULL, parameters passed to igraph::plot.igraph, for details see igraph::plot.igraph
#'
#' @return list, containing go results, termsimilarities, go term cluster, and enrichmap graph
#' @export
#'

goEnrich<-function(statistics,pval_col=c("P.Value","adj.P.Val"),logFC_col="logFC",pval_cutoff=0.05,logFC_cutoff=1,
                   genes,up_genes,down_genes,padj_cutoff = 0.01,
                   output_dir=".",ont="BP",enrichGO_params=NULL,rendergodagplot=T,dagplot_params=NULL,renderdotplot=T,dotplot_params=NULL,rendersemanticemapplot=T,emapplot_params=NULL,rendercnetplot=T,cnetplot_params=NULL,qvalue_cutoff=0.05,similarity_obj=c("gene","term"),term_similarity_params=NULL,simplifygo=T,simplifygo_params=NULL,enrichmap=T,termsimilarity_cutoff=0.2,enrichmap_params=NULL){
  if((!missing(up_genes)) & (!missing(down_genes))){
    genes<-c(up_genes,down_genes)
    genes<-na.omit(genes[!duplicated(genes)])
  } else if(!missing(genes)){
    genes<-na.omit(genes[!duplicated(genes)])
    up_genes<-NULL
    down_genes<-NULL
  }
  else{
    sig_statistics<-statistics[(statistics[[pval_col]]<=pval_cutoff) & (abs(statistics[[logFC_col]])>=logFC_cutoff),]
    genes<-rownames(sig_statistics)
    up_genes<-rownames(sig_statistics)[sig_statistics[[logFC_col]]>=logFC_cutoff]
    down_genes<-rownames(sig_statistics)[sig_statistics[[logFC_col]]<=-logFC_cutoff]
  }

  if((!is.null(up_genes)) & (!is.null(down_genes))){
    go_up<-do.call(clusterProfiler::enrichGO, c(list(gene=up_genes,OrgDb = org.Hs.eg.db, keyType = "SYMBOL",ont= ont),enrichGO_params))
    go_down<-do.call(clusterProfiler::enrichGO, c(list(gene=down_genes,OrgDb = org.Hs.eg.db, keyType = "SYMBOL",ont= ont),enrichGO_params))
    up_results<-go_up@result[go_up@result$p.adjust<=padj_cutoff,]
    down_results<-go_down@result[go_down@result$p.adjust<=padj_cutoff,]
    if(nrow(up_results)==0 & nrow(down_results)==0){
      cat("No significant up/down GO term found!")
      return(NULL)}
    go_df<-data.frame(Cluster=factor(rep(c("Up_regulated","Down_regulated"),times=c(nrow(up_results),nrow(down_results)))),
                      Category="GO:BP",
                      ID=c(up_results$ID,down_results$ID),
                      Description=c(up_results$Description,down_results$Description),
                      p.adjust=c(up_results$p.adjust,down_results$p.adjust),
                      query_size=as.integer(c(gsub("[0-9]+\\/","",up_results$GeneRatio,perl=T),gsub("[0-9]+\\/","",down_results$GeneRatio,perl=T))),
                      Count=c(up_results$Count,down_results$Count),
                      term_size=as.integer(c(gsub("\\/[0-9]+","",up_results$BgRatio,perl=T),gsub("\\/[0-9]+","",down_results$BgRatio,perl=T))),
                      effective_domain_size=as.integer(c(gsub("[0-9]+\\/","",up_results$BgRatio,perl=T),gsub("[0-9]+\\/","",down_results$BgRatio,perl=T))),
                      geneID=c(up_results$geneID,down_results$geneID),
                      GeneRatio=c(up_results$GeneRatio,down_results$GeneRatio),
                      BgRatio=c(up_results$BgRatio,down_results$BgRatio)
    )
    go_df<-go_df[!duplicated(go_df$ID),]
    row.names(go_df) = go_df$ID
    go_df_cluster = new("compareClusterResult", compareClusterResult = go_df)
    tiff(filename = file.path(output_dir,"goclusterdotplot.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    goclusterdotplot<-enrichplot::dotplot(go_df_cluster)
    print(goclusterdotplot)
    dev.off()
  }

  similarity_obj<-match.arg(similarity_obj)
  go<-do.call(clusterProfiler::enrichGO, c(list(gene=genes,OrgDb = org.Hs.eg.db, keyType = "SYMBOL",ont= ont),enrichGO_params))
  write.csv(go@result,file = file.path(output_dir,"goEnrich_statistics.csv"),row.names = F)
  if(length(genes)>500) {rendergodagplot=F}
  if(all(go@result$p.adjust>=0.05)){return(NULL)}
  if(rendergodagplot){
    tiff(filename = file.path(output_dir,"godagplot.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    goPlot<-do.call(enrichplot::goplot,c(list(x=go),dagplot_params))
    print(goPlot)
    dev.off()
  }
  if(renderdotplot){
    tiff(filename = file.path(output_dir,"godotplot.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    dotPlot<-do.call(enrichplot::dotplot,c(list(object=go),dotplot_params))
    print(dotPlot)
    dev.off()
  }
  if(rendersemanticemapplot){
    semanticsimilarities=enrichplot::pairwise_termsim(go)
    tiff(filename = file.path(output_dir,"gosemanticenrichmap.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    emapPlot<-do.call(enrichplot::emapplot,c(list(x=semanticsimilarities),emapplot_params))
    print(emapPlot)
    dev.off()
  }

  if(rendercnetplot){
    tiff(filename = file.path(output_dir,"gocnetplot.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    cnetPlot<-do.call(enrichplot::cnetplot,c(list(x=go),cnetplot_params))
    print(cnetPlot)
    dev.off()
  }
  sig_goid<-go@result$ID[go@result$qvalue<=qvalue_cutoff]
  if(similarity_obj=="gene"){
    gotable<-GOSemSim::godata(OrgDb=org.Hs.eg.db,keytype='SYMBOL',ont="BP")@geneAnno
    gotable<-gotable[(gotable$SYMBOL %in% genes) & (gotable$GO %in% sig_goid),]
    gol<-lapply(unique(gotable$GO),function(id){return(gotable$SYMBOL[gotable$GO==id])})
    names(gol)<-unique(gotable$GO)
    termsimilarities<-do.call(simplifyEnrichment::term_similarity,c(list(gl=gol),term_similarity_params))
  } else {
    termsimilarities<-do.call(simplifyEnrichment::GO_similarity,c(list(go_id=sig_go,ont=ont),term_similarity_params))
  }
  if(simplifygo){
    tiff(filename = file.path(output_dir,"goclusterplot.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    df = do.call(simplifyEnrichment::simplifyGO,c(list(mat=termsimilarities),simplifygo_params))
    dev.off()
  }

  if(enrichmap){
    termsimilarities_<-termsimilarities
    diag(termsimilarities_)<-0
    sig_go_result<-go@result[go@result$qvalue<=qvalue_cutoff,][colnames(termsimilarities_),]
    graph<-igraph::graph.adjacency(termsimilarities_,weighted=T,mode="lower")
    graph <- igraph::delete.edges(graph, igraph::E(graph)[ igraph::E(graph)$weight < termsimilarity_cutoff ])
    tiff(filename = file.path(output_dir,"enrichmapplot.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    enrichmapPlot=do.call(igraph::plot.igraph,c(list(x=graph,vertex.color=rainbow(n=max(df$cluster))[df$cluster],
                                                     vertex.size=-log10(sig_go_result$qvalue),
                                                     vertex.label=sig_go_result$Description),enrichmap_params))
    print(enrichmapPlot)
    dev.off()
  }
  if(!missing(statistics)){
    sig_go_result<-go@result[go@result$p.adjust<=padj_cutoff,]

    circ_terms<-data.frame(Category="BP",ID=sig_go_result$ID,Term=sig_go_result$Description,Genes=gsub("\\/",",",sig_go_result$geneID),adj_pval=sig_go_result$p.adjust)
    circ_genes<-data.frame(ID=rownames(sig_statistics),sig_statistics[,-c(1,2)],check.names = F)
    colnames(circ_genes)<-gsub(".*:","",colnames(circ_genes),perl=T)
    circ<-GOplot::circle_dat(circ_terms,circ_genes)
    tiff(filename = file.path(output_dir,"gobar.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    gobarplot<-GOplot::GOBar(circ)
    print(gobarplot)
    dev.off()
    tiff(filename = file.path(output_dir,"gobubble.tiff"),width = 12,height=8,units = "in",res=300,compression = "lzw")
    pval_cutoff=ifelse(all(-log10(circ$adj_pval)<5),10^(-2),10^(-5))
    gobubbleplot<-GOplot::GOBubble(circ,labels=pval_cutoff)
    print(gobubbleplot)
    dev.off()
  }
  if((!missing(up_genes)) & (!missing(down_genes)) | (!missing(statistics))){
    return(list(go_cluster_df=go_df,go=go,termsimilarities=termsimilarities,gocluster=df,enrichmap_graph=graph) )
  } else {
    return(list(go=go,termsimilarities=termsimilarities,gocluster=df,enrichmap_graph=graph))
  }
}

#' ggvolcano
#'
#' volcano plot with ggplot2
#'
#' @param statistics dataframe. no default, limma comparison results
#' @param x_col character. column for x-axis
#' @param y_col character. column for y-axis
#' @param p_Cutoff numeric. pvalue less than value will be regarded as significant
#' @param FC_Cutoff numeric. fold change greater than value will be regarded as significant change
#' @param pointSize numeric. size for shape
#' @param pointColors character.color for shape.
#' @param pointFill characte. fill color for shape.
#' @param pointAlpha numeric. alpha for shape color
#' @param pointShape numeric. shape value.
#' @param pathways list, no default, genesets for gsea, refer fgsea::gmtPathways
#' @param pathway_colors character. colors for pathways
#' @param labelCancergene logic. label cancer genes or not.
#' @param cancergenes character. cancer genes character vector
#' @param label_sig_pathway_genes logic. label significant pathway genes or not
#' @param labelSize numeric. label size
#' @param force numeric. repel force.
#' @param title character. plot title
#' @param xlab character. plot x-axis label
#' @param ylab character. plot y-axis label
#'
#' @return ggplot. volcano plot
#' @export
#'

ggvolcano<-function(statistics,x_col="logFC",y_col="adj.P.Val",
                    p_Cutoff=0.05,FC_Cutoff=1.5,
                    pointSize=1,pointColors=c("grey","blue","green","red"),pointFill=NA,pointAlpha=0.3,pointShape=21,
                    pathways,pathway_colors,
                    labelCancergene=T,cancergenes,
                    label_sig_pathway_genes=T,labelSize=6,force=3,
                    title="gene expression change",xlab="log2(FC)",ylab="-log10(adj.P.Val)"){
  if(missing(pathway_colors) & (!missing(pathways))){
    pathway_colors<-sample(c("#006400","#00008b","#b03060","#ff4500","#ffd700","#7fff00","#00ffff","#ff00ff","#6495ed","#ffdab9"),length(pathways))
    names(pathway_colors)<-names(pathways)}
  data<-data.frame(log2FC=statistics[[x_col]],log10P=-log10(statistics[[y_col]]),row.names = rownames(statistics))
  data[["pointColor"]]<-pointColors[1]
  data[["pointColor"]][(abs(data[["log2FC"]])<FC_Cutoff) & (data[["log10P"]]>(-log10(p_Cutoff)))]<-pointColors[2]
  data[["pointColor"]][abs(data[["log2FC"]])>=FC_Cutoff]<-pointColors[3]
  data[["pointColor"]][(abs(data[["log2FC"]])>=FC_Cutoff) & (data[["log10P"]]>(-log10(p_Cutoff)))]<-pointColors[4]
  data[["pathway"]]<-NA
  data[["pointSize"]]<-pointSize
  data[["pointAlpha"]]<-pointAlpha
  data[["pointLabel"]]<-""
  if((!missing(pathways))&(!missing(pathway_colors))){
    stopifnot(all(names(pathways) %in% names(pathway_colors)))
    pathway_genes<-data.frame(pathway='pathway',gene="gene")[FALSE,]
    for (pathway in names(pathways)){
      pathway_genes<-rbind(pathway_genes,data.frame(pathway=pathway,gene=pathways[[pathway]]))
    }
    pathway_genes<-pathway_genes %>% dplyr::group_by(gene) %>% dplyr::mutate(freq=dplyr::n())
    pathway_genes<-as.data.frame(pathway_genes)
    pathway_genes<-pathway_genes[!duplicated(pathway_genes),]
    pathway_genes$pathway[pathway_genes$freq!=1]<-"Overlapping_Pathways"
    data[intersect(rownames(data),pathway_genes$gene),"pathway"]<-pathway_genes$pathway[match(intersect(rownames(data),pathway_genes$gene),pathway_genes$gene)]
    data_pathway<-data[intersect(rownames(data),pathway_genes$gene),]
    data_pathway[["pointSize"]][(abs(data_pathway[["log2FC"]])<FC_Cutoff) & (data_pathway[["log10P"]]>(-log10(p_Cutoff)))]<-pointSize*1.5
    data_pathway[["pointSize"]][abs(data_pathway[["log2FC"]])>=FC_Cutoff]<-pointSize*1.5
    data_pathway[["pointSize"]][(abs(data_pathway[["log2FC"]])>=FC_Cutoff) & (data_pathway[["log10P"]]>(-log10(p_Cutoff)))]<-pointSize*3
    data_pathway[["pointAlpha"]][(abs(data_pathway[["log2FC"]])>=FC_Cutoff) & (data_pathway[["log10P"]]>(-log10(p_Cutoff)))]<-pointAlpha*3
    data_pathway[["pointLabel"]][(abs(data_pathway[["log2FC"]])>=FC_Cutoff) & (data_pathway[["log10P"]]>(-log10(p_Cutoff)))]<-rownames(data_pathway[(abs(data_pathway[["log2FC"]])>=FC_Cutoff) & (data_pathway[["log10P"]]>(-log10(p_Cutoff))),])
    if(labelCancergene){
      data_pathway[["pointLabel"]][data_pathway[["pointLabel"]] %in% cancergenes]<-paste("#",data_pathway[["pointLabel"]][data_pathway[["pointLabel"]] %in% cancergenes],sep=" ")
    }
    data_<-data[setdiff(rownames(data),pathway_genes$gene),]
  } else {
    data_<-data
  }

  p <- ggplot2::ggplot(data = data_,ggplot2::aes(x = log2FC,y = log10P)) +ggplot2::geom_point(ggplot2::aes(color=I(pointColor),size=I(pointSize),alpha=I(pointAlpha)),fill=pointFill,shape=pointShape)
  if(!missing(pathways)){
    p<-p+ggplot2::geom_point(data=data_pathway,ggplot2::aes(x=log2FC,y=log10P,fill=pathway,size=I(pointSize),alpha=I(pointAlpha)),shape=pointShape)+ggplot2::scale_fill_manual(values=pathway_colors)
    if(label_sig_pathway_genes){
      p<-p+ggrepel::geom_label_repel(data = data_pathway,ggplot2::aes(label = pointLabel),force=force,fill=ggplot2::alpha(pathway_colors[data_pathway$pathway],0.2),size=labelSize)
    }
  }
  p<-p+ggplot2::geom_hline(yintercept = -log10(p_Cutoff),linetype = "dashed") + ggplot2::geom_vline(xintercept = c(-FC_Cutoff, FC_Cutoff),linetype = "dashed")+
    ggplot2::scale_x_continuous(limits = c(-max(c(data[["log2FC"]],FC_Cutoff+1)), max(c(data[["log2FC"]],FC_Cutoff+1))))+
    ggplot2::labs(title = title,x = xlab,y = ylab)+
    ggplot2::theme_bw() +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill = NA, size= 0.5),
          panel.grid.minor = ggplot2::element_blank(),
          panel.grid.major = ggplot2::element_blank(),
          legend.key.size = grid::unit(1,"cm"))
  print(p)
  if(missing(pathways)){
    return(list(basic_data=data_))
  } else {
    return(list(basic_data=data_,pathway_gene_data=data_pathway))
  }
}
#' gsea_heatmap
#'
#' heatmap with gsea pathway gene table plot
#'
#' @param sig_expressions data.frame. significant changed mRNA expression
#' @param scale logic.if TRUE, row scale of expression
#' @param pathway_gene_table data.frame. pathway gene table.
#' @param pathway_font_size numeric. font size for pathway label
#' @param pathway_gene_heatmap_width numeric. width for pathway gen table plot
#' @param ... list. extra parameter passed to ComplexHeatmap::Heatmap
#'
#' @return list.contains heatmap data and pathway gene table data.
#' @export
#'

gsea_heatmap<-function(sig_expressions,scale=TRUE,pathway_gene_table,pathway_font_size=3,pathway_gene_heatmap_width=grid::unit(3,"cm"),...){
  if(scale){sig_expressions<-t(scale(t(sig_expressions)))}
  pathway_gene_table<-set_column_as_rownames(pathway_gene_table,"Gene")
  sig_pathway_gene_table<-pathway_gene_table[intersect(rownames(sig_expressions),rownames(pathway_gene_table)),]
  rest_gene_table<-matrix(NA,nrow=length(setdiff(rownames(sig_expressions),rownames(pathway_gene_table))),ncol=ncol(pathway_gene_table))
  colnames(rest_gene_table)<-colnames(pathway_gene_table)
  rownames(rest_gene_table)<-setdiff(rownames(sig_expressions),rownames(pathway_gene_table))
  pathway_gene_table<-rbind(pathway_gene_table,rest_gene_table)[rownames(sig_expressions),,drop=F]
  assertthat::are_equal(rownames(sig_expressions),rownames(pathway_gene_table))
  #browser()
  heatmap_expressions<-ComplexHeatmap::Heatmap(sig_expressions,...)
  row_orders<-ComplexHeatmap::row_order(heatmap_expressions)
  column_orders<-ComplexHeatmap::column_order(heatmap_expressions)
  if(is.list(row_orders)){row_orders=unname(unlist(row_orders))}
  if(is.list(column_orders)){column_orders=unname(unlist(column_orders))}
  heatmap_data<-sig_expressions[row_orders,column_orders]

  if(!missing(pathway_gene_table)){
    col_fun<-circlize::colorRamp2(c(-1,0,1),c("blue","white","red"))
    pathway_gene_heatmap<-ComplexHeatmap::Heatmap(pathway_gene_table,width=pathway_gene_heatmap_width,column_names_side = "top",name="FoldChange",col=col_fun,na_col = "#e6e8e7",cluster_rows = F,cluster_columns = F,show_row_names = F,column_names_gp = grid::gpar(fontsize=pathway_font_size))
    pathway_gene_heatmap_data<-pathway_gene_table[rownames(heatmap_data),,drop=F]
    heatmap_o<-heatmap_expressions + pathway_gene_heatmap
  } else {
    heatmap_o<-heatmap_expressions
  }
  print(heatmap_o)
  return(list(heatmap_data=heatmap_data,pathway_gene_heatmap_data=pathway_gene_heatmap_data))
}
#' sankey_heatmap
#'
#' heatmap with sankey plot
#'
#' @param sig_expressions data.frame. significant changed mRNA expression
#' @param scale logic.if TRUE, row scale of expression
#' @param pathways list, no default, genesets for gsea, refer fgsea::gmtPathways
#' @param keep_other logic. whether keep "Other" pathway
#' @param other_color character. color for "Other" pathway
#' @param pathway_colors character. colors for pathways
#' @param sankey_width numeric. width for sankey plot.
#' @param line_size numeric. line size for sankey plot
#' @param text_size numeric. text size for sankey plot
#' @param up_genes character. up regulated genes
#' @param down_genes character. down regulated genes
#' @param sankey_anno_text_side character. text side for sankey plot.
#' @param ... list. extra parameter passed to ComplexHeatmap::Heatmap
#'
#' @return None. just plot
#' @export
#'

sankey_heatmap<-function(sig_expressions,scale=TRUE,pathways,keep_other=TRUE,other_color="gray",pathway_colors,sankey_width=grid::unit(10, "cm"),line_size=1,text_size=6,up_genes=NULL,down_genes=NULL,sankey_anno_text_side="inner",...){
  if(scale){
    sig_expressions<-t(scale(t(sig_expressions)))
  }
  if(missing(pathway_colors)){
    pathway_colors<-sample(c("#006400","#00008b","#b03060","#ff4500","#ffd700","#7fff00","#00ffff","#ff00ff","#6495ed","#ffdab9"),length(pathways))
    names(pathway_colors)<-names(pathways)}
  pathways<-data.frame(gene=unname(unlist(pathways)),pathway=rep(names(pathways),times=sapply(pathways,length)))
  sankey_df<-pathways[pathways[["gene"]] %in% rownames(sig_expressions),]
  sankey_df<-sankey_df[!duplicated(sankey_df),]
  if(keep_other){
    sankey_df_other<-data.frame(gene=setdiff(rownames(sig_expressions),sankey_df[["gene"]]),pathway="Other")
    sankey_df<-rbind(sankey_df,sankey_df_other)
    pathway_colors<-c(pathway_colors,"Other"=other_color)
  }
  rect_width=0.05
  if(sankey_anno_text_side=="inner"){
    rect_x=0.95
    text_just="right"
    text_x=rect_x-0.01
  } else {
    rect_x=0.6
    text_just="left"
    text_x=rect_x+rect_width+0.01
  }
  sankey_anno = ComplexHeatmap::HeatmapAnnotation(sankey= ComplexHeatmap::anno_empty(border = F, width = sankey_width),which = "row")
  ht = ComplexHeatmap::Heatmap(sig_expressions, right_annotation = sankey_anno,...)
  ht = ComplexHeatmap::draw(ht)
  h_genes = data.frame(gene=rownames(sig_expressions)[ComplexHeatmap::row_order(ht)])
  h_genes[["h_order"]]=nrow(h_genes):1
  sankey_df[["h_order"]]<-h_genes[["h_order"]][match(sankey_df[["gene"]],h_genes[["gene"]])]
  sankey_df<-sankey_df[order(sankey_df[["pathway"]],sankey_df[["h_order"]],decreasing=T),]
  sankey_df[["point_color"]]<-pathway_colors[sankey_df[["pathway"]]]
  sankey_df<-as.data.frame(sankey_df %>% dplyr::group_by(gene) %>% dplyr::mutate(n_pathway=1:dplyr::n()))
  max_n_pathway<-max(sankey_df[["n_pathway"]])
  sankey_df[["point_x"]]=0.02*(max_n_pathway+1-sankey_df[["n_pathway"]])
  sankey_df[["point_y"]]=sankey_df[["h_order"]]
  # sankey_df[['point_color']][which(sankey_df[["gene"]] %in% sankey_df[["gene"]][duplicated(sankey_df[["gene"]])])]<-"black"
  sankey_df[["rect_x"]]=rect_x
  sankey_df[["rect_y"]]=nrow(sankey_df):1/nrow(sankey_df)*nrow(sig_expressions)
  sankey_df[["rect_width"]]=rect_width
  sankey_df[["rect_height"]]=1*nrow(sig_expressions)/nrow(sankey_df)
  sankey_df[["curve_x_start"]]<-0.02*(max_n_pathway+1)
  sankey_df[["curve_x_end"]]<-rect_x-0.01
  sankey_df[["curve_y_start"]]<-sankey_df[["h_order"]]
  sankey_df[["curve_y_end"]]<-sankey_df[["rect_y"]]
  sankey_df[["text_x"]]=text_x
  sankey_df<-as.data.frame(sankey_df %>% dplyr::group_by(pathway) %>% dplyr::mutate(text_y=mean(rect_y)))
  sankey_df[duplicated(sankey_df[,c("pathway","text_x",'text_y')]),c("text_x",'text_y')]<-NA
  sankey_df[["color"]]<-pathway_colors[sankey_df[["pathway"]]]
  sankey_df[["alpha"]]<-0.2
  if(!is.null(up_genes)){sankey_df[["alpha"]][sankey_df$gene %in% up_genes]<-0.5}
  ComplexHeatmap::decorate_annotation("sankey", {
    grid::pushViewport(grid::viewport(xscale = c(0, 1),yscale = c(0.5, nrow(sig_expressions)+0.5)))
    sigmoid=1 / (1 + exp(-seq(-5,5,length=100)))
    sigmoid<-(sigmoid-sigmoid[1])/(sigmoid[100]-sigmoid[1])
    for(i in 1:nrow(sankey_df)){
      grid::grid.circle(x=sankey_df[i,"point_x"], y=sankey_df[i,"point_y"], r=grid::unit(0.5,"mm"),gp = grid::gpar(col="black",fill = sankey_df[i,"point_color"],alpha=0.5), default.units = "native")
      grid::grid.lines(x=seq(sankey_df[i,"curve_x_start"],sankey_df[i,"curve_x_end"],length=100),y=(sankey_df[i,"curve_y_start"]+sigmoid)+sigmoid*(sankey_df[i,"curve_y_end"]-sankey_df[i,"curve_y_start"]-1),gp=grid::gpar(col= sankey_df[i,"color"],alpha=sankey_df[i,"alpha"],lwd=line_size),default.units = "native")
      grid::grid.rect(x=sankey_df[i,"rect_x"],y=sankey_df[i,"rect_y"],width=sankey_df[i,"rect_width"],height=sankey_df[i,"rect_height"],gp=grid::gpar(fill=sankey_df[i,"color"],col=NA,alpha=1),just="left",default.units = "native")
      #grid.text(label=sankey_df[i,"pathway"],x=sankey_df[i,"text_x"],y=sankey_df[i,"text_y"],just = "left",gp=grid::gpar(fontsize=text_size),default.units = "native")
    }
    for(i in 1:nrow(sankey_df)){
      #grid.circle(x=sankey_df[i,"point_x"], y=sankey_df[i,"point_y"], r=grid::unit(0.5,"mm"),gp = grid::gpar(col="black",fill = sankey_df[i,"point_color"],alpha=0.5), default.units = "native")
      #grid.lines(x=seq(sankey_df[i,"curve_x_start"],sankey_df[i,"curve_x_end"],length=100),y=(sankey_df[i,"curve_y_start"]+sigmoid)+sigmoid*(sankey_df[i,"curve_y_end"]-sankey_df[i,"curve_y_start"]-1),gp=grid::gpar(col= sankey_df[i,"color"],alpha=sankey_df[i,"alpha"],lwd=line_size),default.units = "native")
      #grid.rect(x=sankey_df[i,"rect_x"],y=sankey_df[i,"rect_y"],width=sankey_df[i,"rect_width"],height=sankey_df[i,"rect_height"],gp=grid::gpar(fill=sankey_df[i,"color"],col=NA,alpha=1),just="left",default.units = "native")
      grid::grid.text(label=sankey_df[i,"pathway"],x=sankey_df[i,"text_x"],y=sankey_df[i,"text_y"],just = text_just,gp=grid::gpar(fontsize=text_size),default.units = "native")
    }
    grid::popViewport()
  })
}


#' geneset_activity
#'calculation of sample based geneset activity
#'
#' @param expressions data.frame. gene expressions
#' @param scale character. direction used for scale expressions
#' @param genesets list. list of geneset, containing geneset name and members.
#' @param methods character. method used for calculated activity.
#' @param aggregate logic. whether to combine all various outcomes from various methods.
#'
#' @return list. containing activity from various methods.
#' @export
#'

geneset_activity<-function(expressions,scale=c("row","column","none"),genesets,methods=c("ssgsea","gsva","zscore"),aggregate=T){
  scale=match.arg(scale)
  if(scale=="row"){
    expressions<-t(scale(t(expressions)))
  }
  if(scale=="column"){
    expressions=t(scale(expressions))
  }
  ssgsea_activity=NULL
  gsva_activity=NULL
  zscore_activity=NULL
  agg_activity=NULL
  if("ssgsea" %in% methods){
    ssgsea_activity=corto::ssgsea(expressions,genesets)
    colnames(ssgsea_activity)<-colnames(expressions)
  }
  if("gsva" %in% methods){
    gsva_activity=GSVA::gsva(expressions,genesets)
    colnames(gsva_activity)<-colnames(expressions)
  }
  if("zscore" %in% methods){
    zscore_activity<-expressions[FALSE,]
    for(gs in names(genesets)){
      gs_activity<-colMeans(expressions[intersect(rownames(expressions),genesets[[gs]]),],na.rm=T)
      zscore_activity<-rbind(zscore_activity,gs_activity)
    }
    rownames(zscore_activity)<-names(genesets)
    colnames(zscore_activity)<-colnames(expressions)
  }
  if(aggregate){
    agg_activity=data.frame(matrix(0,nrow=length(genesets),ncol = ncol(expressions)))
    rownames(agg_activity)<-names(genesets)
    colnames(agg_activity)<-colnames(expressions)
    for(method in methods){
      agg_activity<-agg_activity+list(ssgsea_activity=ssgsea_activity,gsva_activity=gsva_activity,zscore_activity=zscore_activity)[[paste(method,"activity",sep="_")]]
    }
    agg_activity<-agg_activity/length(methods)
  }
  return(list(ssgsea_activity=ssgsea_activity,gsva_activity=gsva_activity,zscore_activity=zscore_activity,agg_activity=agg_activity))
}


#' survival_related_genesetact
#' extract survival most contributed geneset activity
#' @param clinics data.frame. no default,  clinical information, must be provided
#' @param survival_column character. default="OverallSurvival", overall survival column
#' @param status_column character. default="VitalStatus", vital status column
#' @param sample_id_column character. default="Sample_ID", Sample_ID column
#' @param geneset_activities dataframe or matrix. no default, geneset activities, must be provided
#' @param test character. default =c("logrank","coxph","cor"),method used to calculate pvalue
#' @param pval_cutoff numeric. default=0.05,geneset with pvalue less than or equal to pval_cutoff will be kept
#' @param cor_cutoff numeric. default=0.3,geneset with absolutecorrelation coefficient more than or equal to cor_cutoff will be kept

#'
#' @return list. containing tests and sigificant tests
#' @export
#'
survival_related_genesetact<-function(clinics,survival_column="OverallSurvival",status_column="VitalStatus",sample_id_column="Sample_ID",geneset_activities,tests=c("logrank","coxph","cor"),pval_cutoff=0.05,cor_cutoff=0.3){
  stopifnot("sample id in clinics is not consistent with column names of geneset activitis"=all(clinics[[sample_id_column]]==colnames(geneset_activities)))
  logrank_tests<-NULL
  sig_logrank_tests=NULL
  coxph_tests<-NULL
  sig_coxph_tests=NULL
  cor_tests<-NULL
  sig_cor_tests=NULL

  if("logrank" %in% tests){
    logrank_tests<-apply(geneset_activities,1,function(gsa){fit<-survival::survdiff(survival::Surv(clinics[[survival_column]],clinics[[status_column]])~cut(as.numeric(gsa),breaks=c(-Inf,median(as.numeric(gsa)),Inf),labels=c("Low","High")));return(fit$pvalue)})
    sig_logrank_tests<-logrank_tests[logrank_tests<=pval_cutoff]
  }
  if("coxph" %in% tests){
    coxph_tests<-apply(geneset_activities,1,function(gsa){fit<-survival::coxph(survival::Surv(clinics[[survival_column]],clinics[[status_column]])~as.numeric(gsa));return(summary(fit)$coefficients[1,"Pr(>|z|)"])})
    sig_coxph_tests<-coxph_tests[coxph_tests<=pval_cutoff]
  }
  if("cor" %in% tests){
    cor_tests<-apply(geneset_activities,1,function(gsa){fit<-survival::survfit(survival::Surv(clinics[[survival_column]],clinics[[status_column]])~1);
    prob<-fit$surv[match(clinics[[survival_col]],fit$time)];
    cor_test=cor.test(prob,as.numeric(gsa)); return(c(cor_test$estimate,"pvalue"=cor_test$p.value))})
    sig_cor_tests<-cor_tests[,(abs(as.numeric(cor_tests[1,]))>=cor_cutoff & as.numeric(cor_tests[2,])<=pval_cutoff)]
  }
  return(list(logrank_tests=logrank_tests,sig_logrank_tests=sig_logrank_tests,coxph_tests=coxph_tests,sig_coxph_tests=sig_coxph_tests,cor_tests=cor_tests,sig_cor_tests=sig_cor_tests))
}

#' predict_stemness
#' predict stemness based on the transcripts (mRNAsi, see paper PMID: 29625051)
#'
#' @param gene_expressions data.frame. gene expressions.
#' @param log logic. whether log2 transformation of gene expressions.
#' @param center logic. whether centerlize gene expressions.
#' @param stemness_weights numeric. a named stemness weights.
#'
#' @return numeric. a named stemness score
#' @export
#'
predict_stemness<-function(gene_expressions,log=T,center=T,stemness_weights=NULL){
  common_genes<-stats::na.omit(names(stemness_weights),rownames(gene_expressions))
  gene_expressions<-gene_expressions[common_genes,,drop=F]
  stemness_weights<-stemness_weights[common_genes]

  if(log){gene_expressions=log2(gene_expressions+0.00001)}
  if(center){
    mean_gene_expressions<-apply(gene_expressions,1,mean)
    gene_expressions<-gene_expressions-mean_gene_expressions
  }

  stemness_scores <- apply( gene_expressions, 2, function(z) {cor( z, stemness_weights, method = "sp", use = "complete.obs" )} )

  ## Scale the scores to be between 0 and 1
  stemness_scores <- stemness_scores - min(stemness_scores)
  stemness_scores <- stemness_scores / max(stemness_scores)

  return(stemness_scores)
}
