# Read one reviewed FastQC ZIP per sample and read end.
args <- commandArgs(TRUE)
if (length(args)!=2) stop("Usage: Rscript wgs/fastqc_curves.R MANIFEST.tsv OUTPUT")
source("transcriptome-qc/R/fastqc.R")
x <- read.delim(args[1],colClasses="character",fileEncoding="UTF-8-BOM")
x <- x[c("volunteerID","read_end","file")]
stopifnot(nrow(x)>0,!anyNA(x),all(nzchar(x$volunteerID)),!anyDuplicated(x$file),
          setequal(x$read_end,c("R1","R2")),all(table(x$volunteerID,x$read_end)==1))
out <- args[2]
if (file.exists(out) || !dir.create(out,recursive=TRUE)) stop("Choose a new output directory.")
parse_one <- function(i) {
  f <- x$file[i]
  listing <- unzip(f,list=TRUE)
  j <- grep("(^|/)fastqc_data\\.txt$",listing$Name)
  stopifnot(length(j)==1)
  con <- unz(f,listing$Name[j],open="rb")
  on.exit(close(con))
  raw <- readBin(con,"raw",n=listing$Length[j])
  stopifnot(length(raw)==listing$Length[j])
  lines <- sub("\r$","",strsplit(rawToChar(raw),"\n",fixed=TRUE)[[1]])
  q <- fastqc_table(lines,"Per base sequence quality")
  g <- fastqc_table(lines,"Per sequence GC content")
  mid <- vapply(strsplit(q$Base,"-",fixed=TRUE),function(z) mean(as.numeric(z)),numeric(1))
  quality <- data.frame(volunteerID=x$volunteerID[i],read_end=x$read_end[i],Base=q$Base,
                        position=mid,mean_phred=as.numeric(q$Mean))
  gc <- data.frame(volunteerID=x$volunteerID[i],GC=as.numeric(g[["GC Content"]]),
                   count=as.numeric(g$Count))
  stopifnot(all(is.finite(mid)),all(is.finite(quality$mean_phred)),!anyDuplicated(q$Base),
            all(is.finite(gc$count)),all(gc$count>=0),sum(gc$count)>0,
            all(gc$GC>=0 & gc$GC<=100),!anyDuplicated(gc$GC))
  list(quality=quality,gc=gc)
}
reports <- lapply(seq_len(nrow(x)),parse_one)
quality <- do.call(rbind,lapply(reports,"[[","quality"))
gc <- aggregate(count~volunteerID+GC,do.call(rbind,lapply(reports,"[[","gc")),sum)
gc$percent <- 100*gc$count/ave(gc$count,gc$volunteerID,FUN=sum)
write.table(quality,file.path(out,"plot_B_per_base_quality.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
write.table(gc,file.path(out,"plot_C_sample_GC_distribution.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
message("Processed ",nrow(x)/2," WGS samples.")

