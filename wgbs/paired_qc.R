# Rebuild the Figure 4a,b columns from a reviewed manifest of paired fqStat files.
args <- commandArgs(TRUE)
if (length(args)!=2L) stop("Supply MANIFEST.tsv and a new OUTPUT.tsv")
if (file.exists(args[2])) stop("Output already exists.")
m <- read.delim(args[1],colClasses="character",check.names=FALSE,fileEncoding="UTF-8-BOM")
if ("status" %in% names(m)) m <- m[which(m$status=="valid_unique"),]
m <- m[c("sampleID","file","source_name")]
stopifnot(nrow(m)>0,!anyNA(m),all(nzchar(m$sampleID)),!anyDuplicated(m$file),
          all(grepl("_[Rr]?[12]\\.(fq|fastq)(\\.gz)?$",m$source_name,ignore.case=TRUE)))
m$run <- sub("_[Rr]?[12]\\.(fq|fastq)(\\.gz)?$","",m$source_name,ignore.case=TRUE)
m$end <- sub("^.*_[Rr]?([12])\\.(fq|fastq)(\\.gz)?$","R\\1",m$source_name,ignore.case=TRUE)
read_counts <- function(path,name) {
  z <- sub("[\t ]+$","",readLines(path,warn=FALSE,skipNul=TRUE))
  field <- function(k) {
    v <- z[startsWith(z,paste0(k,"\t"))]
    stopifnot(length(v)==1)
    strsplit(v,"\t",fixed=TRUE)[[1]][2]
  }
  if (any(startsWith(z,"#Name\t"))) stopifnot(basename(gsub("\\","/",field("#Name"),fixed=TRUE))==name)
  reads <- as.numeric(field("#ReadNum"))
  bases <- as.numeric(field("#BaseNum"))
  n <- as.numeric(field("#N_Count"))
  header <- which(startsWith(z,"#Pos\t"))
  stopifnot(length(header)==1,reads>0,bases>0)
  cols <- strsplit(z[header],"\t",fixed=TRUE)[[1]]
  rows <- strsplit(z[seq_along(z)>header & grepl("^[0-9]+\t",z)],"\t",fixed=TRUE)
  stopifnot(length(rows)>0,all(lengths(rows)==length(cols)))
  x <- matrix(as.numeric(unlist(rows)),ncol=length(cols),byrow=TRUE,dimnames=list(NULL,cols))
  idx <- which(grepl("^[0-9]+$",cols))
  q <- x[,idx,drop=FALSE]
  nuc <- x[,c("A","C","G","T","N"),drop=FALSE]
  stopifnot(length(idx)>0,all(is.finite(q)),all(q>=0),all(nuc>=0),
            !anyDuplicated(x[,"#Pos"]),all(x[,"#Pos"]>0),
            all(rowSums(q)==rowSums(nuc)),sum(q)==bases,sum(x[,"N"])==n)
  above <- sum(q[,as.numeric(cols[idx])>=30,drop=FALSE])
  if (any(startsWith(z,"#Q30%\t"))) {
    pct <- suppressWarnings(as.numeric(field("#Q30%")))
    if (is.finite(pct)) stopifnot(abs(pct-100*above/bases)<=.021)
  }
  c(reads=reads,bases=bases,q30_bases=above)
}
v <- t(vapply(seq_len(nrow(m)),function(i) read_counts(m$file[i],m$source_name[i]),
              c(reads=0,bases=0,q30_bases=0)))
for (i in split(seq_len(nrow(m)),list(m$sampleID,m$run),drop=TRUE)) {
  stopifnot(length(i)==2,setequal(m$end[i],c("R1","R2")),length(unique(v[i,"reads"]))==1)
}
summarize_end <- function(end) {
  i <- m$end==end
  x <- rowsum(v[i,c("bases","q30_bases"),drop=FALSE],m$sampleID[i])
  x <- cbind(x,Q30_pct=100*x[,"q30_bases"]/x[,"bases"])
  colnames(x) <- paste0(end,"_",colnames(x))
  x
}
r1 <- summarize_end("R1")
r2 <- summarize_end("R2")
stopifnot(identical(rownames(r1),rownames(r2)))
out <- data.frame(sampleID=rownames(r1),r1,r2,yield_Gb=(r1[,1]+r2[,1])/1e9)
write.table(out,args[2],sep="\t",quote=FALSE,row.names=FALSE)
message(nrow(out)," samples from ",nrow(m)/2," paired runs.")

