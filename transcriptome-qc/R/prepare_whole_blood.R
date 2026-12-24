# Start from the supplied gene-by-sample matrices. Column names must be
# sample IDs. The two matrices can have different genes and sample sets.
wb_check_ids <- function(ids) {
  if (!is.character(ids) || !length(ids) || anyNA(ids) ||
      any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("Expected unique, non-empty character sample IDs.")
}

wb_detected_genes <- function(count) {
  wb_check_ids(colnames(count))
  if (!nrow(count)) stop("Empty count matrix.")
  n <- vapply(seq_len(ncol(count)), function(i) {
    v <- count[, i, drop = TRUE]
    if (!is.numeric(v) || any(!is.finite(v)) || any(v < 0 | v != floor(v)))
      stop("Counts must be finite non-negative integers.")
    sum(v >= 3)
  }, integer(1))
  data.frame(sampleID = colnames(count), detected_genes = n)
}

wb_provider <- function(path, ids) {
  wb_check_ids(ids)
  # Original workbook labels, including the spelling of the total reads field.
  fields <- c(yield_Gb = "yield（Gb）", total_reads_M = "tatol reads（M）",
              Q30_pct = "Q30 (%)", GC_pct = "GC (%)", mapping_pct = "Mapping_Ratio (%)")
  if (grepl("\\.tsv$", path, ignore.case = TRUE)) {
    tab <- read.delim(path, check.names = FALSE, colClasses = "character", quote = "")
    fields <- setNames(names(fields), names(fields))
    batch <- "library_construction"
  } else {
    tab <- as.data.frame(readxl::read_excel(path, sheet = 1, col_types = "text",
                                           .name_repair = "minimal"))
    batch <- "Batch of library construction"
  }
  names(tab) <- trimws(names(tab))
  if (anyDuplicated(names(tab)) || !all(c("sampleID", fields, batch) %in% names(tab)))
    stop("Check the first worksheet and its column names.")
  key <- trimws(tab$sampleID)
  wb_check_ids(key)
  i <- match(ids, key)
  out <- data.frame(sampleID = ids)
  for (field in names(fields)) {
    x <- suppressWarnings(as.numeric(gsub("[,％%]", "", tab[[fields[[field]]]][i])))
    x[!is.finite(x) | x < 0 | (endsWith(field, "_pct") & x > 100)] <- NA_real_
    out[[field]] <- x
  }
  labels <- trimws(tab[[batch]][i])
  labels[is.na(labels) | !nzchar(labels)] <- "Missing"
  list(metrics = out, library_construction = setNames(labels, ids), matched = !is.na(i))
}

wb_pca <- function(log2fpkm, ids) {
  wb_check_ids(ids)
  wb_check_ids(colnames(log2fpkm))
  if (!all(ids %in% colnames(log2fpkm)) || length(ids) < 3L || nrow(log2fpkm) < 2L)
    stop("PCA requires all selected samples and at least three samples and two genes.")
  # The delivered values have already been log-transformed.
  x <- as.matrix(log2fpkm[, ids, drop = FALSE])
  storage.mode(x) <- "double"
  if (any(!is.finite(x))) stop("Non-finite expression value.")
  total <- sum(apply(x, 1L, stats::var))
  if (!is.finite(total) || total <= 0) stop("No expression variance.")
  p <- stats::prcomp(t(x), center = TRUE, scale. = FALSE, rank. = 2L)
  list(scores = data.frame(sampleID = ids, p$x[, 1:2], row.names = NULL),
       percent = 100 * p$sdev[1:2]^2 / total)
}
