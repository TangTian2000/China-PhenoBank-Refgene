generate_wgs <- function(root) {
  set.seed(304)
  id <- sprintf("demo%03d",1:36)
  save_table <- function(name,x) write_tsv(x,file.path(root,paste0(name,".tsv")))
  yield <- rlnorm(36,5,.17)
  save_table("WGS_common_sample_metrics",data.frame(volunteerID=id,yield_Gb=yield,
    chrA_COVERAGE=yield*.28,PERCENT_DUPLICATION=rlnorm(36,1,.5),
    PCT_MAPPED=runif(36,99.75,100),PCT_PROPERLY_PAIRED=runif(36,97,99.5)))
  q <- expand.grid(volunteerID=id,read_end=c("R1","R2"),position=seq(1,100,3))
  q$Base <- q$position
  q$mean_phred <- 36-3*exp(-q$position/4)-.012*q$position-(q$read_end=="R2")+
                  rnorm(nrow(q),sd=.35)
  save_table("plot_B_per_base_quality",q)
  gc <- expand.grid(volunteerID=id,GC=0:100)
  w <- dnorm(gc$GC,rnorm(36,42,1.2)[as.integer(gc$volunteerID)],9)
  gc$percent <- 100*w/ave(w,gc$volunteerID,FUN=sum)
  save_table("plot_C_sample_GC_distribution",gc)
  source("wgs/af_bins.R")
  # Independent synthetic variant cohort represented by ten weighted rows.
  variants <- data.frame(type=rep(c("SNV","INDEL"),each=5),AC=rep(c(1,2,7,10,101),2),
    AN=2000,count=c(16000,3700,5600,4700,6000,2000,450,850,1700,2100))
  save_table("variant_counts",variants)
  af <- count_af_bins(variants)
  save_table("af_counts",af)
  counts <- function(group,categories,totals,remaining) {
    x <- expand.grid(group=group,category=categories,maf_bin=c("low","middle","high"),
                     stringsAsFactors=FALSE)
    stopifnot(sum(totals)==sum(remaining))
    cells <- matrix(0,length(totals),3)
    for (i in seq_along(totals)) {
      lo <- rhyper(1,remaining[1],sum(remaining[2:3]),totals[i])
      mid <- rhyper(1,remaining[2],remaining[3],totals[i]-lo)
      cells[i,] <- c(lo,mid,totals[i]-lo-mid)
      remaining <- remaining-cells[i,]
    }
    x$count <- as.vector(cells)
    x
  }
  # In this example the counted allele is always the minor allele.
  maf <- c(sum(af$count[af$bin %in% c("AC1","AC2","other_low")]),
           sum(af$count[af$bin=="middle"]),sum(af$count[af$bin=="high"]))
  coding_bins <- c(398,45,57)
  coding <- counts("coding",c("Nonsynonymous","Synonymous","Frameshift insertion","Frameshift deletion",
    "Nonframeshift insertion","Nonframeshift deletion","Stopgain","Stoploss","Startloss","Unknown"),
    c(275,155,9,12,8,10,15,1,2,13),coding_bins)
  location <- counts("location",c("Intergenic","Intronic","ncRNA","UTR5/UTR3","Upstream/downstream"),
                     c(sum(af$count)-19500,15000,2700,600,700),maf-coding_bins)
  combined <- aggregate(count~maf_bin,coding,sum)
  combined$group <- "location"
  combined$category <- "Coding and splicing regions"
  save_table("annotation_counts",rbind(location,combined,coding))
}
