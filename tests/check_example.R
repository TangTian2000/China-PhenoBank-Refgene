# Verify a full run, including the sample-set and frequency summaries.
args <- commandArgs(TRUE)
root <- if (length(args)) args[1] else "results/example"
stopifnot(file.exists(file.path(root,"SYNTHETIC.txt")))
stems <- c(paste0("Figure2/Figure2",letters[2:5]),
  paste0("Figure3/Figure3",c("a","b","c","d_location","d_coding","e_location","e_coding")),
  paste0("Figure3/FigureS1",letters[1:4]),"Figure4/WGBS_overview_A4_landscape",
  "RNA/Figure5/Figure5","RNA/Figure6/Figure6")
for (ext in c("pdf","png")) {
  paths <- file.path(root,paste0(stems,".",ext))
  stopifnot(all(file.exists(paths)),all(file.size(paths)>1000))
}
table_at <- function(path) read.delim(file.path(root,path))
m <- table_at("Figure3/QC_summary.tsv")
stopifnot(all(m$n==36),nrow(m)==5)
a <- table_at("synthetic/wgs/annotation_counts.tsv")
f <- table_at("synthetic/wgs/af_counts.tsv")
stopifnot(sum(f$count)==sum(a$count[a$group=="location"]))
af <- table_at("Figure3/Figure3c_counts.tsv")
source("wgs/af_bins.R")
boundaries <- count_af_bins(data.frame(type="SNV",AC=c(1,2,9,10,100,101),AN=2000))
stopifnot(all(boundaries$count==c(1,1,1,2,1,rep(0,5))))
stopifnot(nrow(af)==10,all(table(af$type,af$bin)==1),
          identical(as.character(af$type),as.character(f$type)),all(af$count==f$count))
for (b in unique(a$maf_bin)) {
  z <- subset(a,maf_bin==b)
  selected <- if (b=="low") c("AC1","AC2","other_low") else b
  stopifnot(sum(f$count[f$bin %in% selected])==sum(z$count[z$group=="location"]))
  stopifnot(sum(z$count[z$group=="coding"])==z$count[z$category=="Coding and splicing regions"])
}
for (g in c("location","coding")) {
  d <- table_at(paste0("Figure3/Figure3d_",g,".tsv"))
  e <- table_at(paste0("Figure3/Figure3e_",g,".tsv"))
  z <- subset(a,group==g)
  stopifnot(all(d$denominator==sum(z$count)),abs(sum(d$percent)-100)<1e-8,
            all(abs(d$percent-100*d$count/sum(z$count))<1e-8),
            all(abs(tapply(e$percent,e$category,sum)-100)<1e-8),
            all(abs(e$percent-100*e$count/e$denominator)<1e-8))
  if (g=="coding") stopifnot(d$count[d$category=="Unknown"]==13,
                             d$count[d$category=="Frameshift"]==21,
                             d$count[d$category=="Nonframeshift"]==18,
                             !("Unknown" %in% e$category),nrow(e)==27)
}
wg <- table_at("Figure4/source_data/panel_manifest.tsv")
stopifnot(identical(wg$sample_count_in_source,c(23L,23L,rep(24L,7))))
panel <- function(tag) table_at(paste0("Figure4/prepared/source_data/",tag,"_plot_data.tsv"))
wc <- panel("c")
wd <- panel("d")
we <- panel("e")
wf <- panel("f")
wg_regions <- panel("g")
wh <- panel("h")
wi <- panel("i")
stopifnot(nrow(wc)==120,nrow(wd)==24,we$CpG_Count[2]==0,we$CpG_Count[6]==0,
          sum(wd$Missing_CpGs)==sum(we$CpG_Count*c(0,0,1,2,4,0)),
          sum(we$CpG_Count[1:4])==sum(wf$CpG_Count),
          sum(wg_regions$Final_CpGs[1:3])==sum(wf$CpG_Count),
          sum(wg_regions$Final_CpGs[5:8])==sum(wf$CpG_Count),
          sum(wh$CpG_Count[c(1,4,5,7)])==sum(wf$CpG_Count),
          all(abs(tapply(wi$Pct_of_Group,wi$Group,sum)-100)<1e-8))
status <- system2(file.path(R.home("bin"),"Rscript"),
                  c("--vanilla","transcriptome-qc/tests/check_example.R",shQuote(file.path(root,"RNA"))))
stopifnot(status==0L)
message("Verified 18 PDF and PNG pairs and all example summary checks.")

