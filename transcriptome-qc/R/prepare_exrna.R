# Parse supplied exceRpt tables. The raw R1 FastQC sample set is independent.
exrna_ids <- function(x) {
  x <- toupper(trimws(x))
  hits <- regmatches(x, gregexpr("[0-9]{8}V[0-9]{3}", x))
  for (i in seq_along(x)) {
    u <- unique(hits[[i]])
    if (length(u) > 1L) stop("Ambiguous sample label.")
    if (length(u)) x[i] <- u
  }
  if (!length(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x))
    stop("Missing or duplicate sample ID after normalization.")
  x
}

exrna_percent <- function(x, n) {
  ok <- is.finite(x) & is.finite(n) & n > 0
  ifelse(ok, 100 * x / n, NA_real_)
}

read_exrna_batch <- function(folder) {
  read_table <- function(stem) {
    f <- file.path(folder, paste0("exceRpt_", stem, ".txt"))
    d <- read.delim(f, check.names = FALSE, colClasses = "character",
                    quote = "", comment.char = "", row.names = NULL,
                    fileEncoding = "UTF-8-BOM", na.strings = c("", "NA", "NaN"))
    if (ncol(d) < 2 || !nrow(d)) stop("Empty input: ", stem)
    d
  }
  counts <- function(d) {
    a <- as.matrix(d[-1])
    storage.mode(a) <- "double"
    if (any(!is.finite(a)) || any(a < 0)) stop("Invalid count in exceRpt table.")
    a
  }
  mp <- read_table("readMappingSummary")
  bt <- read_table("biotypeCounts")
  ln <- read_table("ReadLengths")
  if (!all(c("input", "reads_used_for_alignment", "genome") %in% names(mp)))
    stop("Incomplete read mapping summary.")
  rownames(mp) <- exrna_ids(mp[[1]])
  bio <- counts(bt)
  colnames(bio) <- exrna_ids(names(bt)[-1])
  types <- trimws(bt[[1]])
  if (anyNA(types) || any(!nzchar(types))) stop("Missing biotype label.")
  rownames(bio) <- types
  if (anyDuplicated(types)) bio <- rowsum(bio, types, reorder = FALSE)
  len <- counts(ln)
  rownames(len) <- exrna_ids(ln[[1]])
  sizes <- as.numeric(names(ln)[-1])
  if (any(!is.finite(sizes)) || any(sizes < 0) || anyDuplicated(sizes))
    stop("Read lengths must be distinct non-negative numbers.")
  list(mapping = mp, bio = bio, lengths = len, sizes = sizes)
}

prepare_exrna <- function(root, eligible, batches = 1:7) {
  eligible <- exrna_ids(eligible)
  if (!is.numeric(batches) || !length(batches) || any(!is.finite(batches)) ||
      any(batches < 1 | batches != floor(batches)) || anyDuplicated(batches))
    stop("Provide unique positive integer batch numbers.")
  # Select the highest batch once per participant across all three sources.
  # Missing values in that batch cannot be filled from earlier batches.
  remaining <- eligible
  metrics <- bio <- lengths <- list()
  for (b in sort(batches, decreasing = TRUE)) {
    batch <- paste0("batch", b)
    z <- read_exrna_batch(file.path(root, batch))
    mp <- z$mapping
    ids <- intersect(unique(c(rownames(mp), colnames(z$bio), rownames(z$lengths))), remaining)
    if (!length(ids)) next
    remaining <- setdiff(remaining, ids)
    field <- function(name) {
      if (!name %in% names(mp)) return(rep(NA_real_, length(ids)))
      raw <- mp[[name]][match(ids, rownames(mp))]
      v <- as.numeric(raw)
      if (any(!is.na(raw) & (!is.finite(v) | v < 0))) stop("Invalid read total in ", name)
      v
    }
    m <- data.frame(sample_id = ids, batch = batch, input_reads = field("input"),
                    mapped_reads = field("genome"),
                    alignment_input_reads = field("reads_used_for_alignment"),
                    postfilter_reads = NA_real_, postfilter_Gb = NA_real_,
                    mean_read_length = NA_real_, miRNA_reads = NA_real_)
    j <- intersect(ids, rownames(z$lengths))
    if (length(j)) {
      a <- z$lengths[j, , drop = FALSE]
      n <- rowSums(a)
      bases <- as.numeric(a %*% z$sizes)
      i <- match(j, ids)
      m$postfilter_reads[i] <- n
      m$postfilter_Gb[i] <- bases / 1e9
      m$mean_read_length[i] <- ifelse(n > 0, bases/n, NA_real_)
      lengths[[batch]] <- data.frame(sample_id = rep(j, each = ncol(a)), batch = batch,
        length = rep(z$sizes, times = nrow(a)), count = as.vector(t(a)),
        pct = as.vector(t(100 * sweep(a, 1L, ifelse(n > 0, n, NA_real_), "/"))))
    }
    j <- intersect(ids, colnames(z$bio))
    if (length(j)) {
      a <- z$bio[, j, drop = FALSE]
      # No miRNA row in an available sample means zero. No profile means NA.
      m$miRNA_reads[match(j, ids)] <- colSums(a[rownames(a) == "miRNA", , drop = FALSE])
      bio[[batch]] <- data.frame(sample_id = rep(j, each = nrow(a)), batch = batch,
                                 biotype = rep(rownames(a), times = ncol(a)), count = as.vector(a))
    }
    m$mapping_pct <- exrna_percent(m$mapped_reads, m$alignment_input_reads)
    m$rRNA_pct <- exrna_percent(field("rRNA"), m$postfilter_reads)
    m$UniVec_pct <- exrna_percent(field("UniVec_contaminants"), m$postfilter_reads)
    m$miRNA_reads_M <- m$miRNA_reads / 1e6
    if (any(m$postfilter_reads > m$input_reads + 1 |
            m$alignment_input_reads > m$postfilter_reads + 1 |
            m$mapped_reads > m$alignment_input_reads + 1, na.rm = TRUE))
      stop("Inconsistent read totals in ", batch)
    metrics[[batch]] <- m
  }
  if (!length(metrics) || !length(bio) || !length(lengths)) stop("No usable batch data.")
  bind <- function(x) {
    out <- do.call(rbind, unname(rev(x)))
    rownames(out) <- NULL
    out
  }
  m <- bind(metrics)
  list(metrics = m[order(m$sample_id), , drop = FALSE], bio = bind(bio),
       lengths = bind(lengths), missing_processed = remaining)
}
