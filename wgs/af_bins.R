# One row per variant or per (type, AC, AN) combination with a multiplicity.
# AC is the count of the allele chosen by the caller, AN the called allele total.
# This convention is explicit for reproducible examples. It is not inferred from the figure.
count_af_bins <- function(x) {
  stopifnot(nrow(x)>0,all(c("type","AC","AN") %in% names(x)))
  if (!"count" %in% names(x)) x$count <- 1
  for (field in c("AC","AN","count")) {
    v <- x[[field]]
    if (!is.numeric(v) || any(!is.finite(v) | v<=0 | v!=floor(v))) stop("Invalid ",field)
  }
  stopifnot(all(x$type %in% c("SNV","INDEL")),all(x$AC<x$AN))
  bins <- c("AC1","AC2","other_low","middle","high")
  # Compare counts directly to avoid rounding frequencies at 0.005 and 0.05.
  group <- ifelse(x$AC==1,1L,ifelse(x$AC==2,2L,
    ifelse(200*x$AC<x$AN,3L,ifelse(20*x$AC<=x$AN,4L,5L))))
  template <- expand.grid(bin=bins,type=c("SNV","INDEL"),stringsAsFactors=FALSE)
  key <- group+5L*(x$type=="INDEL")
  total <- rowsum(as.numeric(x$count),key)
  template$count <- 0
  template$count[as.integer(rownames(total))] <- total[,1]
  stopifnot(sum(template$count)==sum(x$count))
  template
}

