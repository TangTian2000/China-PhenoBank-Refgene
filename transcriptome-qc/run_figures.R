# Rscript run_figures.R --example [--figure 5|6|both] [--out directory] [--panels]
# Rscript run_figures.R --input directory --out directory [--figure 5|6|both]
args <- commandArgs(trailingOnly=TRUE)
base <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
suppressPackageStartupMessages(library(ggplot2))
for (name in c("prepare_whole_blood","prepare_exrna","fastqc","assemble","render","figure5","figure6"))
  source(file.path(base,"R",paste0(name,".R")),encoding="UTF-8")

option <- function(flag, default=NULL) {
  i <- which(args==flag)
  if (!length(i)) return(default)
  if (length(i)>1 || i==length(args) || startsWith(args[i+1],"--")) stop("Check ",flag)
  args[i+1]
}
demo <- "--example" %in% args
if (demo == ("--input" %in% args)) stop("Choose either --example or --input PATH.")
if (!isTRUE(capabilities("cairo"))) stop("Cairo PDF support is required.")
fig <- option("--figure","both")
if (!fig %in% c("5","6","both")) stop("Choose 5, 6 or both.")
out <- option("--out",file.path(base,"results",if (demo) "example" else "study"))
if (demo) {
  source(file.path(base,"examples","generate.R"))
  input <- generate_example(tempfile("synthetic-"))
} else input <- normalizePath(option("--input"),mustWork=TRUE)
path <- function(name) file.path(input,name)
read_tab <- function(name) read.delim(path(name),colClasses="character",quote="",check.names=FALSE)
s <- read_tab("samples.tsv")
wb_check_ids(s$sampleID)
eligible <- function(field) {
  if (!field %in% names(s)) stop("Missing eligibility field: ",field)
  s$sampleID[which(toupper(trimws(s[[field]]))=="YES")]
}
cfg <- list(id_pattern=option("--id-pattern","[0-9]{8}V[0-9]{3}|SYN[0-9]{4}"),
            batches=1:7, wb_fastqc=path("whole_blood"), ex_fastqc=path("plasma"),
            excerp=path("exceRpt"), count=path("count.rds"), expression=path("log2fpkm.rds"),
            provider=if(file.exists(path("provider.tsv"))) path("provider.tsv") else path("provider.xlsx"))
for (num in if (fig=="both") c("5","6") else fig) {
  if (num=="5") {
    cfg$whole_blood <- eligible("whole_blood")
    cfg$metadata <- read_tab("metadata.tsv")
    prepared <- assemble_five(cfg)
  } else {
    cfg$plasma <- eligible("plasma")
    prepared <- assemble_six(cfg)
  }
  dest <- file.path(out,paste0("Figure",num))
  get(paste0("figure",num))(prepared,dest,"--panels" %in% args)
  write_summary(data.frame(item=names(prepared$audit),n=unname(prepared$audit)),file.path(dest,"audit.tsv"))
}
writeLines(c(if (demo) "Synthetic example only" else "User-supplied inputs",
             capture.output(sessionInfo())),file.path(out,"session.txt"))
message("Saved to ",normalizePath(out))
