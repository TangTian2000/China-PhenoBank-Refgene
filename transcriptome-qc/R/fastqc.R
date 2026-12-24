# Only read the QC summary. No FASTQ sequences are required.
fastqc_table <- function(lines, module) {
  start <- which(startsWith(lines, paste0(">>", module, "\t")))
  if (length(start) != 1L) stop("Missing or repeated FastQC module: ", module)
  end <- which(seq_along(lines) > start & lines == ">>END_MODULE")[1]
  if (is.na(end) || end <= start + 2L) stop("Incomplete FastQC module.")
  rows <- lines[(start + 1L):(end - 1L)]
  rows[1] <- sub("^#", "", rows[1])
  read.delim(text = paste(rows, collapse = "\n"), check.names = FALSE,
             colClasses = "character", comment.char = "", quote = "")
}

fastqc_read <- function(file, ids, plasma, pattern) {
  if (grepl("\\.zip$", file, ignore.case = TRUE)) {
    members <- unzip(file, list = TRUE)$Name
    member <- grep("(^|/)fastqc_data\\.txt$", members, value = TRUE)
    if (length(member) != 1L) stop("Expected one fastqc_data.txt in each ZIP.")
    con <- unz(file, member, open = "rb")
    on.exit(close(con))
    lines <- readLines(con, warn = FALSE)
  } else lines <- readLines(file, warn = FALSE)
  basic <- fastqc_table(lines, "Basic Statistics")
  field <- function(key) basic[[2]][match(key, basic[[1]])]
  filename <- field("Filename")
  if (is.na(filename)) stop("Missing filename.")
  tokens <- function(x) unique(regmatches(x, gregexpr(pattern, x, perl = TRUE))[[1]])
  id <- tokens(filename)
  if (plasma) {
    folder_id <- tokens(file)
    if (!length(id)) id <- folder_id
    if (length(folder_id) && !identical(id, folder_id)) stop("Conflicting sample IDs.")
    if (grepl("LHR|clipped|trimmed|filtered|noRibo|noUniVec", filename, ignore.case = TRUE))
      return(NULL)
  }
  if (length(id) != 1L || !id %in% ids) return(NULL)
  mate <- function(x) {
    v <- c("R1", "R2")[vapply(1:2, function(k) {
      grepl(paste0("(^|[/_.-])R", k, "([/_.-]|$)|(^|[/_.-])", k,
                   "\\.(fastq|fq)(\\.gz)?$"), x, ignore.case = TRUE)
    }, logical(1))]
    if (length(v) > 1L) return("conflict")
    if (length(v)) v else "unknown"
  }
  end <- mate(filename)
  if (plasma && end == "unknown") end <- mate(file)
  if (plasma && (end != "R1" || mate(file) == "R2")) return(NULL)
  if (!end %in% c("R1","R2")) stop("Cannot identify read direction.")
  n <- as.numeric(field("Total Sequences"))
  if (!is.finite(n) || n <= 0) stop("Invalid total reads.")
  payload <- list(n = n)
  if (!plasma) {
    gc <- as.numeric(field("%GC"))
    len <- fastqc_table(lines, "Sequence Length Distribution")
    freq <- as.numeric(len[[2]])
    if (!is.finite(gc) || gc < 0 || gc > 100 || any(!is.finite(freq) | freq < 0) ||
        abs(sum(freq) - n) > max(1, n * 1e-6)) stop("Invalid GC or length distribution.")
    payload$gc <- gc
    payload$lengths <- len
  }
  q <- fastqc_table(lines, "Per base sequence quality")
  if (!all(c("Base","Mean") %in% names(q))) stop("Missing quality columns.")
  low <- as.integer(sub("-.*", "", q$Base))
  high <- as.integer(sub(".*-", "", q$Base))
  score <- as.numeric(q$Mean)
  if (anyNA(c(low,high)) || any(low < 1 | high < low) ||
      any(tail(low,-1) <= head(high,-1)) || any(!is.finite(score)))
    stop("Invalid quality bins.")
  # Use the midpoint of the visible portion of each original bin.
  if (plasma) high <- pmin(high, 30L)
  keep <- low <= high
  if (!any(keep)) stop("No quality bins in the displayed window.")
  payload$quality <- data.frame(sampleID = id, read_end = end,
       position = (low[keep]+high[keep])/2, mean_quality = score[keep])
  version <- if (grepl("^R[0-9]+-", filename, ignore.case = TRUE))
    as.numeric(sub("^R([0-9]+)-.*", "\\1", filename, ignore.case = TRUE)) else -1
  list(id = id, mate = end, version = version, filename = filename, payload = payload,
       zip = grepl("\\.zip$", file, ignore.case = TRUE), mtime = as.numeric(file.mtime(file)))
}

read_fastqc <- function(folder, ids, plasma = FALSE,
                        pattern = "[0-9]{8}V[0-9]{3}|SYN[0-9]{4}") {
  files <- sort(list.files(folder, pattern = "(_fastqc\\.zip|fastqc_data\\.txt)$",
                           full.names = TRUE, recursive = TRUE, ignore.case = TRUE))
  if (!length(files)) stop("No FastQC reports found.")
  reports <- lapply(files, function(f) tryCatch(fastqc_read(f,ids,plasma,pattern),
                                               error = function(e) e))
  invalid <- vapply(reports, inherits, logical(1), "error")
  if (any(invalid)) {
    warning(sum(invalid), " invalid reports. First error: ",
            conditionMessage(reports[[which(invalid)[1]]]))
  }
  valid <- reports[!invalid & !vapply(reports, is.null, logical(1))]
  if (!length(valid)) stop("No eligible FastQC reports.")
  key <- vapply(valid, function(a) paste(a$id, a$mate, sep = "|"), character(1))
  choose <- function(x) {
    if (plasma) {
      versions <- vapply(x, function(a) a$version, numeric(1))
      x <- x[versions == max(versions)]
      if (length(unique(vapply(x, function(a) a$filename, character(1)))) > 1L) return(NULL)
      i <- order(-as.integer(vapply(x, function(a) a$zip, logical(1))),
                 -vapply(x, function(a) a$mtime, numeric(1)))[1]
      return(x[[i]])
    }
    same <- vapply(x, function(a) identical(a$filename,x[[1]]$filename) &&
                   identical(a$payload,x[[1]]$payload), logical(1))
    if (all(same)) x[[1]] else NULL
  }
  picked <- lapply(split(valid,key), choose)
  ambiguous <- vapply(picked,is.null,logical(1))
  if (any(ambiguous)) warning(sum(ambiguous), " ambiguous report groups excluded.")
  picked <- picked[!ambiguous]
  ends <- if (plasma) "R1" else c("R1","R2")
  complete <- ids[vapply(ids,function(id) all(paste(id,ends,sep="|") %in% names(picked)),logical(1))]
  if (!length(complete)) stop("No complete sample reports.")
  picks <- picked[as.vector(outer(ends,complete,function(end,id) paste(id,end,sep="|")))]
  quality <- do.call(rbind, unname(lapply(picks,function(r) r$payload$quality)))
  list(ids = complete, quality = quality, reads = setNames(vapply(picks,
    function(r) r$payload$n,numeric(1)), names(picks)),
    counts = c(files=length(files), invalid=sum(invalid), ambiguous=sum(ambiguous),
               selected_samples=length(complete)))
}
