#!/usr/bin/env Rscript
# Run from the repository root. Each script gets a separate R session.
args <- commandArgs(TRUE)
if (!length(args) || !args[1] %in% c("--example","--input") ||
    (args[1]=="--input" && length(args)<2)) {
  stop("Run Rscript run.R --example or Rscript run.R --input DIR [--figure 2|3|4|5|6|all] [--out DIR]")
}
demo <- args[1]=="--example"
input <- if (!demo) normalizePath(args[2],mustWork=TRUE)
opts <- args[-seq_len(if(demo) 1L else 2L)]
keys <- opts[seq_along(opts) %% 2 == 1]
if (length(opts) %% 2 || anyDuplicated(keys) || !all(keys %in% c("--figure","--out"))) stop("Invalid options")
get_opt <- function(key,default) if (key %in% keys) opts[2*match(key,keys)] else default
figure <- get_opt("--figure","all")
if (!figure %in% c(2:6,"all")) stop("Invalid figure")
selected <- function(n) figure=="all" || figure %in% n
out <- get_opt("--out",file.path("results",if(demo) "example" else "study"))
if (!file.exists("examples/quartet.R")) stop("Run from the repository root.")
if (file.exists(out) || !dir.create(out,recursive=TRUE)) stop("Choose a new output directory with --out.")
out <- normalizePath(out,winslash="/")
if (demo) {
  input <- file.path(out,"synthetic")
  dir.create(input)
  writeLines("Synthetic examples only. Do not use for scientific inference.",file.path(out,"SYNTHETIC.txt"))
}
Sys.setenv(CPB_EXAMPLE=if(demo) "1" else "0")
run <- function(script, ...) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(c(script,...))))
  if (status != 0L) stop("Failed in ",script)
}
write_tsv <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE)
}
if (selected(2)) {
  q <- file.path(input,"quartet")
  if (demo) { source("examples/quartet.R"); generate_quartet(q) }
  for (p in letters[2:5]) run(sprintf("quartet/Fig2_%s/Fig2_%s.R",p,p),
                              file.path(q,p),file.path(out,"Figure2"))
}
if (selected(3)) {
  w <- file.path(input,"wgs")
  if (demo) { source("examples/wgs.R"); generate_wgs(w) }
  run("wgs/plot.R",w,file.path(out,"Figure3"))
}
if (selected(4)) {
  b <- file.path(input,"wgbs")
  if (demo) { source("examples/wgbs.R"); generate_wgbs(b) }
  prep <- file.path(out,"Figure4","prepared")
  run("wgbs/plotting/scripts/01_prepare.R",b,prep)
  run("wgbs/plotting/scripts/02_plot.R",prep,file.path(out,"Figure4"))
}
if (selected(5:6)) {
  mode <- if (demo) "--example" else c("--input",file.path(input,"transcriptome"))
  run("transcriptome-qc/run_figures.R",mode,"--out",file.path(out,"RNA"),
      "--figure",if(figure=="all") "both" else figure)
  if (demo && figure=="all") run("transcriptome-qc/tests/check_example.R",file.path(out,"RNA"))
}
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Finished. See ",out)

