# Deterministic, fully synthetic inputs. No study records or fitted data are used.
generate_example <- function(root) {
  set.seed(54601)
  ids <- sprintf("SYN%04d",1:36)
  n <- length(ids)
  dir.create(root,recursive=TRUE,showWarnings=FALSE)
  write_tab <- function(x,file) write.table(x,file.path(root,file),sep="\t",
      quote=FALSE,row.names=FALSE)
  write_tab(data.frame(sampleID=ids,whole_blood="YES",plasma="YES"), "samples.tsv")
  write_tab(data.frame(sampleID=ids,sex=rep(c("Female","Male"),n/2),
                       age=sample(22:78,n,replace=TRUE)), "metadata.tsv")
  write_tab(data.frame(sampleID=ids,yield_Gb=round(rlnorm(n,3.1,.18),3),
             total_reads_M=sample(52:120,n),Q30_pct=runif(n,86,96),
             GC_pct=runif(n,47,56),mapping_pct=runif(n,95.1,99.2),
             library_construction=rep(paste0("B",1:4),each=9)), "provider.tsv")
  # The count and log expression inputs intentionally have different row counts.
  counts <- matrix(rpois(1200*n,rep(runif(1200,.1,10),n) * rep(runif(n,.6,1.5),each=1200)),
                   ncol=n,dimnames=list(paste0("G",1:1200),ids))
  saveRDS(counts,file.path(root,"count.rds"))
  expr <- matrix(rnorm(300*n),ncol=n,dimnames=list(paste0("G",1:300),ids))
  expr[1:40,] <- sweep(expr[1:40,],2,rnorm(n),"+")
  saveRDS(expr,file.path(root,"log2fpkm.rds"))

  # Only the modules used by this repository are simulated.
  report <- function(group,id,mate,total,version=1L) {
    plasma <- group == "plasma"
    name <- paste0("R",10L + version,"-",id,"_",mate)
    dir <- file.path(root,group,paste0(name,"_fastqc"))
    dir.create(dir,recursive=TRUE,showWarnings=FALSE)
    x <- c(1:10,seq(11,146,5))
    end <- ifelse(x<=10,x,x+4)
    bins <- ifelse(x==end,x,paste(x,end,sep="-"))
    means <- if (plasma) 37.5-.018*x else 36.5-(x/150)^2*ifelse(mate=="R1",2,3)
    means <- round(means+rnorm(1,0,.4)+rnorm(length(x),0,.09),3)
    writeLines(c("##Synthetic FastQC example",">>Basic Statistics\tpass",
      "#Measure\tValue",paste0("Filename\t",name,".fastq.gz"),
      paste0("Total Sequences\t",total),"%GC\t50",">>END_MODULE",
      ">>Sequence Length Distribution\tpass","#Length\tCount",paste0("150\t",total),
      ">>END_MODULE",">>Per base sequence quality\tpass","#Base\tMean",
      paste(bins,means,sep="\t"),">>END_MODULE"),file.path(dir,"fastqc_data.txt"))
  }
  for (id in ids) {
    report("whole_blood",id,"R1",70000000)
    if (id!=ids[n]) report("whole_blood",id,"R2",70000000)
  }
  raw <- setNames(round(runif(n,8e6,33e6)),ids)
  for (id in ids[-1]) report("plasma",id,"R1",raw[[id]],2)
  report("plasma",ids[3],"R1",raw[[3]]-2000,1)
  for (b in 1:7) {
    # Two samples have no processed profile. One reappears in batch 7.
    s <- ids[seq(b,n-2,7)]
    if (b==7) s <- c(s,ids[2])
    folder <- file.path("exceRpt",paste0("batch",b))
    dir.create(file.path(root,folder),recursive=TRUE,showWarnings=FALSE)
    save_table <- function(x,name) write_tab(x,file.path(folder,paste0("exceRpt_",name,".txt")))
    input <- unname(raw[s])
    if (b==7) input[s==ids[2]] <- input[s==ids[2]]+5000
    post <- round(input*runif(length(s),.45,.77))
    alignment <- round(post*.93)
    mapped <- round(alignment*runif(length(s),.36,.96))
    save_table(data.frame(sample=s,input=input,genome=mapped,
       reads_used_for_alignment=alignment,rRNA=round(post*.04),
       UniVec_contaminants=round(post*.03)),"readMappingSummary")
    nt <- 18:100
    lens <- t(vapply(post,function(k) {
      p <- dnorm(nt,runif(1,21,23),runif(1,1.3,2.5))+.15*dnorm(nt,33,1.7)+.002
      as.integer(rmultinom(1,k,p))
    },integer(length(nt))))
    colnames(lens) <- as.character(nt)
    save_table(data.frame(sample=s,lens,check.names=FALSE),"ReadLengths")
    types <- c("miRNA","misc_RNA","tRNA","protein_coding","retained_intron",
               "snRNA","lincRNA","snoRNA","other")
    mat <- vapply(mapped,function(k) {
      p <- c(runif(1,.35,1.5),.04,.018,.012,.009,.006,.004,.002,.001)
      as.integer(rmultinom(1,round(k*.92),p))
    },integer(length(types)))
    colnames(mat) <- s
    save_table(data.frame(biotype=types,mat,check.names=FALSE),"biotypeCounts")
  }
  invisible(root)
}
