# Use the reference-material labels required by the study batch map.
# All measurements and genotypes represented by counts are simulated.
generate_quartet <- function(root) {
  set.seed(251)
  for (d in c("b", "c/mendelian", "d", "e")) dir.create(file.path(root,d), recursive=TRUE)
  batches <- c("1","1_b3","1_b4",18:24,"1_FP200002519","1_FP200002514")
  ids <- function(person) paste("Quartet",person,batches,sep="_")
  d5 <- ids("D5")
  d6 <- ids("D6")
  father <- ids("F7")[-10]
  mother <- ids("M8")
  mother[11:12] <- paste0(mother[11],c("_SP2106300603","_SP2106300643"))
  for (id in c(d5,d6,father,mother)) {
    x <- data.frame(Type=c("SNP","INDEL"), Filter="ALL",
                    METRIC.Precision=runif(2,c(.993,.953),c(.998,.973)),
                    METRIC.Recall=runif(2,c(.992,.95),c(.998,.975)))
    write.csv(x,file.path(root,"b",paste0(id,".summary.csv")),row.names=FALSE)
  }
  trios <- expand.grid(child=c(d5,d6),father=father,mother=mother)
  n <- nrow(trios)
  counts <- list(ngood=rep(9900,n),ngood_alt=rep(1200,n),
                 nmerr=sample(40:78,n,TRUE),nmissing=rep(5,n),nfail=rep(0,n))
  writeLines(c(with(trios,paste("TRIO",seq_len(n),child,father,mother,sep="\t")),
               vapply(names(counts),function(k) paste(c(k,counts[[k]]),collapse="\t"),"")),
             file.path(root,"c/mendelian/mendelian_counts.txt"))
  twins <- expand.grid(d5=d5,d6=d6)
  matches <- sample(940:965,nrow(twins),TRUE)
  write_tsv(data.frame(Sample_Pair=paste(twins$d5,twins$d6,sep="__VS__"),
    Filter="PASS_DP20_GQ30",N_D5=1000,N_D6=1000,Total_Common=975,
    Only_D5=25,Only_D6=25,Total_Union=1025,GT_Match=matches,GT_Mismatch=975-matches,
    Common_GT_Concordance=matches/975, Union_GT_Reproducibility=matches/1025),
    file.path(root,"c/twins_concordance_variants.txt"))
  roles <- c("D5","D6","F7","M8")
  group <- rep(1:4,length.out=47)
  pc <- data.frame("0"=c(-1,-.8,1,0)[group]+rnorm(47,0,.13),
                   "1"=c(1,.9,0,-1)[group]+rnorm(47,0,.15),
                   Sample_id=sprintf("HXDL_W_P%02d_%s_%d.cov",rep(1:11,length.out=47),
                                     roles[group],seq_len(47)),check.names=FALSE)
  write_tsv(pc,file.path(root,"d/Quartet_pcs_29w_HXDL_11Batch_47sample.csv"))
  meta <- data.frame(id=sprintf("test%02d",1:16),sample=rep(roles,4),lib=rep(1:4,each=4))
  expr <- matrix(rnorm(80*4,4),80,4)[,rep(1:4,4)] + matrix(rnorm(80*16,sd=.3),80)
  colnames(expr) <- meta$id
  saveRDS(expr,file.path(root,"e/Quartet_Phase1_log2FPKM.rds"))
  saveRDS(meta,file.path(root,"e/Quartet_Phase1_meta_log2FPKM.rds"))
}

