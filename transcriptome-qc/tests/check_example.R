# Usage: Rscript tests/check_example.R [example output directory]
args <- commandArgs(trailingOnly=TRUE)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
base <- dirname(here)
dest <- if (length(args)) args[[1]] else file.path(base,"results","example")
stopifnot(readLines(file.path(dest,"session.txt"),n=1)=="Synthetic example only")
read_result <- function(i,file) read.delim(file.path(dest,paste0("Figure",i),file))
for (i in 5:6) {
  stem <- paste0("Figure",i)
  for (ext in c(".png",".pdf")) {
    f <- file.path(dest,stem,paste0(stem,ext))
    stopifnot(file.exists(f),file.size(f)>1024)
  }
  a <- read_result(i,"audit.tsv")
  n <- setNames(a$n,a$item)
  stopifnot(n["invalid"]==0,n["ambiguous"]==0,n["selected_samples"]==35)
  if(i==6) stopifnot(n["processed"]==34,n["overlap"]==33,n["different_read_totals"]==1)
}
stopifnot(all(read_result(5,"summary.tsv")$n==35))
stopifnot(identical(read_result(6,"panel_counts.tsv")$n,c(34L,34L,35L,34L,34L,34L,34L)))
stopifnot(max(read_result(6,"base_quality.tsv")$position)<=30)
a <- read_result(6,"percent_classified.tsv")
b <- read_result(6,"percent_genome_mapped.tsv")
stopifnot(a$median[a$biotype=="miRNA"] > b$median[b$biotype=="miRNA"])
source(file.path(base,"R","prepare_whole_blood.R"))
counts <- matrix(c(0,2,3,4,3,3), ncol=2,dimnames=list(NULL,c("SYN0001","SYN0002")))
stopifnot(identical(wb_detected_genes(counts)$detected_genes,c(1L,3L)))
cat("Synthetic Figures 5 and 6 passed all checks.\n")
