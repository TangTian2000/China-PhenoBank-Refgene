# Run from the repository root. The annotation panels use pre-binned counts.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
if (!length(args) %in% 2:3 || (length(args)==3 && !args[3] %in% c("--qc-only","--annotations-only")))
  stop("Usage: Rscript wgs/plot.R TABLES OUTPUT [--qc-only|--annotations-only]")
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_input <- function(name,cols) {
  x <- read.delim(file.path(args[1],paste0(name,".tsv")),colClasses="character",
                  na.strings="",check.names=FALSE)
  if (!all(cols %in% names(x))) stop("Check columns in ",name)
  x <- x[cols]
  for (k in intersect(names(x),c("PERCENT_DUPLICATION","PCT_MAPPED","PCT_PROPERLY_PAIRED",
                                  "chrA_COVERAGE","yield_Gb","position","mean_phred","GC","percent","count"))) {
    x[[k]] <- as.numeric(x[[k]])
    if (!all(is.finite(x[[k]]))) stop("Invalid ",k)
  }
  if (!nrow(x) || anyNA(x)) stop("Missing data in ",name)
  x
}
save_panel <- function(panel,name,w=6.5,h=4.5) {
  if (Sys.getenv("CPB_EXAMPLE")=="1") panel <- panel + labs(caption="Synthetic example")
  for (ext in c("pdf","png")) ggsave(file.path(out,paste0(name,".",ext)),panel,
    width=w,height=h,bg="white",dpi=300,device=if(ext=="pdf") grDevices::cairo_pdf else ragg::agg_png)
}
if (length(args)==2 || args[3]=="--qc-only") {
  metrics <- read_input("WGS_common_sample_metrics",c("volunteerID","yield_Gb","chrA_COVERAGE",
                           "PERCENT_DUPLICATION","PCT_MAPPED","PCT_PROPERLY_PAIRED"))
  quality <- read_input("plot_B_per_base_quality",c("volunteerID","read_end","Base","position","mean_phred"))
  gc <- read_input("plot_C_sample_GC_distribution",c("volunteerID","GC","percent"))
  ids <- metrics$volunteerID
  N <- length(ids)
  quality <- quality[quality$volunteerID %in% ids,]
  gc <- gc[gc$volunteerID %in% ids,]
  source("wgs/qc_panels.R")
  summary_table <- data.frame(metric=names(metrics)[-1],n=N,median=vapply(metrics[-1],median,0))
  print(summary_table,row.names=FALSE)
  write.table(summary_table,file.path(out,"QC_summary.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  plots <- list(Figure3a=pF,Figure3b=pE,FigureS1a=pA,FigureS1b=pB,FigureS1c=pC,FigureS1d=pD)
  for (nm in names(plots)) save_panel(plots[[nm]],nm)
}
if (length(args)==3 && args[3]=="--qc-only") quit(status=0)

# Keep the numerical inputs and denominators available for inspection.
save_values <- function(x,name) {
  write.table(x,file.path(out,paste0(name,".tsv")),quote=FALSE,sep="\t",row.names=FALSE)
}
validate <- function(x) {
  if (any(x$count<0 | x$count!=floor(x$count)) || anyDuplicated(x[names(x)!="count"]))
    stop("Counts must be nonnegative integers with one row per combination.")
}
style <- theme_classic(base_size=11) + theme(plot.title=element_text(face="bold"),
  legend.position="bottom",panel.grid.major.y=element_line(colour="grey94",linewidth=.25))
if (length(args)==2) {
  af <- read_input("af_counts",c("bin","type","count"))
  validate(af)
  af$bin <- factor(af$bin,levels=c("AC1","AC2","other_low","middle","high"),
                   labels=c("AC = 1","AC = 2","0.005","0.05",">0.05"))
  af$type <- factor(af$type,levels=c("INDEL","SNV"))
  stopifnot(!anyNA(af),all(table(af$bin,af$type)==1))
  save_values(af,"Figure3c_counts")
  p <- ggplot(af,aes(bin,count/1e6,fill=type))+geom_col(width=.72)+
    scale_fill_manual(values=c(INDEL="#BF534A",SNV="#477DB8"))+
    labs(title="c  Variant count by AF bin",x="Allele frequency (AF)",y="Variants (millions)",fill=NULL)+style
  save_panel(p,"Figure3c")
}
ann <- read_input("annotation_counts",c("group","category","maf_bin","count"))
validate(ann)
ann$maf_bin <- factor(ann$maf_bin,levels=c("low","middle","high"))
stopifnot(!anyNA(ann),setequal(ann$group,c("location","coding")))
location <- subset(ann,group=="location")
if (length(args)==2 && sum(af$count)!=sum(location$count))
  stop("Figure 3c and the location counts must represent the same number of variants.")
parent <- subset(location,tolower(category)=="coding and splicing regions")
if (nrow(parent)!=3L || anyDuplicated(parent$maf_bin))
  stop("Supply one Coding and splicing regions count in each MAF bin.")
for (level in levels(ann$maf_bin)) {
  total <- sum(ann$count[ann$group=="coding" & ann$maf_bin==level])
  if (total!=parent$count[parent$maf_bin==level])
    stop("Coding totals do not match the parent category in bin ",level,". Check Unknown counts.")
}
for (g in c("location","coding")) {
  a <- subset(ann,group==g)
  stopifnot(all(table(a$category,a$maf_bin)==1))
  # Only the ring pools insertion/deletion subtypes and includes unclassified variants.
  donut <- a
  if (g=="coding") {
    donut$category <- sub(" (deletion|insertion)$","",donut$category)
    a <- a[tolower(a$category)!="unknown",]
  }
  sums <- aggregate(count~category,donut,sum)
  stopifnot(all(sums$count>0))
  sums <- sums[order(-sums$count),]
  sums$denominator <- sum(sums$count)
  sums$percent <- 100*sums$count/sums$denominator
  a$denominator <- ave(a$count,a$category,FUN=sum)
  if (any(a$denominator<=0)) stop("Empty MAF category in ",g)
  a$percent <- 100*a$count/a$denominator
  save_values(sums,paste0("Figure3d_",g))
  save_values(a,paste0("Figure3e_",g))
  a$category <- factor(a$category,levels=rev(unique(a$category)))
  sums$category <- factor(sums$category,levels=sums$category)
  labels <- sprintf("%s  (%.2f%%)",sums$category,sums$percent)
  subtitle <- if (g=="coding") "Coding consequences" else "Genomic location"
  ring <- ggplot(sums,aes(x=2,y=count,fill=category))+geom_col(width=1,colour="white",linewidth=.25)+
    coord_polar(theta="y")+xlim(.5,2.5)+theme_void(base_size=11)+
    scale_fill_manual(values=grDevices::hcl.colors(nrow(sums),"Dark 3"),labels=labels)+
    labs(title=paste("d ",subtitle),fill=NULL)+theme(plot.title=element_text(face="bold"))
  save_panel(ring,paste0("Figure3d_",g),8,4.5)
  cols <- if(g=="coding") c("#DAD8EE","#948DC2","#53468D") else c("#D3E3F0","#7CAAD2","#305F98")
  names(cols) <- c("low","middle","high")
  bars <- ggplot(a,aes(percent/100,category,fill=maf_bin))+geom_col(width=.9,orientation="y")+
    scale_x_continuous(labels=scales::label_percent(),expand=expansion(0))+
    scale_fill_manual(values=cols,breaks=c("high","middle","low"),
                      labels=c(">0.05","[0.005, 0.05]","<0.005"))+
    labs(title=paste("e ",subtitle,"by MAF bin"),x="Proportion",y=NULL,fill="MAF")+style+
    theme(plot.margin=margin(8,22,8,8))
  save_panel(bars,paste0("Figure3e_",g),7,4.5)
}
