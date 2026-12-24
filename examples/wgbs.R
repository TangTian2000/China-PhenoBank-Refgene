# Use small sample sets and aggregate bin counts. No site matrices are generated.
generate_wgbs <- function(root) {
  set.seed(410)
  save_table <- function(path, ...) write_tsv(data.frame(...),file.path(root,paste0(path,".tsv")))
  id <- sprintf("demo%02d",1:24)
  save_table("WGBS_QC_sample_metrics",sampleID=id[-24],yield_Gb=runif(23,210,490),
             R1_Q30_pct=runif(23,90,97),R2_Q30_pct=runif(23,84,93))
  qc <- function(name,...) save_table(paste0("02_quality_control/",name),...)
  qc("CpG_coverage_by_sample",Sample_ID=rep(id,5),
     Depth_Threshold=rep(c(">=1x",">=5x",">=10x",">=20x",">=30x"),each=24),
     Coverage_Pct=rep(c(97,89,71,41,15),each=24)+runif(120,-3,3))
  total <- 18006145
  final <- 15502416
  bins <- function(n,p) as.vector(rmultinom(1,n,p))
  # At n=24, one missing sample already represents 4.17% of a site.
  # Use the same grouped missing observations for panels d, e and f.
  k <- c(0,0,0,0,total-final,0)
  k[c(1,3,4)] <- bins(final,c(40,29,17))
  miss <- numeric(length(id))
  for (j in c(3,4,5)) {
    missing_per_site <- c(0,0,1,2,4,0)[j]
    blocks <- bins(k[j],rep(1,120))
    for (size in blocks) {
      idx <- sample.int(length(id),missing_per_site)
      miss[idx] <- miss[idx] + size
    }
  }
  qc("postQC_completeness_by_sample",Sample_ID=id,Total_QC_CpGs=total,
     Valid_CpGs=total-miss,Missing_CpGs=miss,Completeness_Pct=100*(total-miss)/total)
  qc("postQC_site_missingness",Missingness_Group=c("0%","(0,1%]","(1,5%]","(5,10%]","(10,25%]",">25%"),
     CpG_Count=k,Percentage=100*k/total)
  x <- seq(.0025,.7175,.005)
  k <- bins(final,dgamma(x,1.6,23))
  qc("SD_histogram_bins",SD_Midpoint=x,CpG_Count=k,Percentage=100*k/final)
  lower <- c(0,.02,.05,.1)
  tier <- as.numeric(tapply(k,findInterval(x,lower),sum))
  qc("SD_tiers",SD_Min_Inclusive=lower,CpG_Count=tier,Proportion_Pct=100*tier/final)
  f <- c(2000000,8400000,final-10400000,2300000,1100000,1600000,900000,final-3600000)
  # Gene annotations and CpG contexts each partition the reference set.
  extra <- 27852739 - final
  r <- f + c(bins(extra,c(.1,.55,.35)),1200000,bins(extra,c(.04,.10,.12,.74)))
  save_table("03_annotation/functional_coverage",
    Region=c("Promoter","Gene body","Intergenic","Enhancer","CpG island","Shore","Shelf","Open sea"),
    Annotation=c(rep("Gene annotation",3),"Regulatory element",rep("CpG context",4)),
    Reference_Coverage_Pct=100*f/r,Final_CpGs=f,Reference_CpGs=r)
  arr <- function(name,...) save_table(paste0("04_array_comparison/",name),...)
  n <- c(final-700000,34000,125000,50000,350000,115000,300000)
  arr("three_way_overlap",Region=c("WGBS only","450K only","EPIC v2 only","WGBS & 450K only",
       "WGBS & EPIC v2 only","450K & EPIC v2 only","All three"),CpG_Count=n)
  arr("set_sizes",Set=c("WGBS","450K","EPIC v2","Two-array union"),
      CpG_Count=c(final,sum(n[c(2,4,6,7)]),sum(n[c(3,5,6,7)]),sum(n[-1])))
  x <- seq(.01,.99,.02)
  k <- c(bins(700000,dbeta(x,.6,.7)),bins(n[1],dbeta(x,2,.7)))
  totals <- rep(c(700000,n[1]),each=50)
  arr("mean_beta_distribution",Group=rep(c("Shared with arrays","WGBS-only"),each=50),
      Mean_Beta_Bin_Mid=rep(x,2),Total_Group_CpGs=totals,CpG_Count=k,Pct_of_Group=100*k/totals)
}

