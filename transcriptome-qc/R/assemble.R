age_labels <- c("<30", "30-39", "40-49", "50-59", "60-69", "70+")

assemble_five <- function(input) {
  eligible <- input$whole_blood
  wb_check_ids(eligible)
  reports <- read_fastqc(input$wb_fastqc, eligible, pattern = input$id_pattern)
  det <- wb_detected_genes(readRDS(input$count))
  expr <- readRDS(input$expression)
  ids <- Reduce(intersect, list(eligible, reports$ids, det$sampleID, colnames(expr)))
  message("Figure 5: ", length(ids), " complete samples from ", length(eligible), " eligible.")
  det <- det[match(ids,det$sampleID),]
  quality <- reports$quality[reports$quality$sampleID %in% ids,]
  groups <- split(quality, interaction(quality$read_end, quality$position, drop=TRUE))
  qs <- do.call(rbind, lapply(groups, function(z) data.frame(
    read_end = z$read_end[1], position = z$position[1], n_samples = nrow(z),
    median = median(z$mean_quality), lower = unname(quantile(z$mean_quality,.25)),
    upper = unname(quantile(z$mean_quality,.75)))))
  qs <- qs[order(qs$read_end, qs$position),]
  provider <- wb_provider(input$provider, ids)
  if (!all(provider$matched)) warning("Some samples lack provider QC data.")
  fit <- wb_pca(expr, ids)
  meta <- unique(input$metadata[,c("sampleID","sex","age")])
  wb_check_ids(meta$sampleID)
  meta <- meta[match(ids,meta$sampleID),]
  sex <- tolower(trimws(meta$sex))
  age <- as.numeric(meta$age)
  age[!is.finite(age) | age < 0] <- NA_real_
  age_group <- as.character(cut(age,c(-Inf,30,40,50,60,70,Inf),age_labels,right=FALSE))
  age_group[is.na(age_group)] <- "Missing"
  scores <- fit$scores
  scores$sex <- ifelse(sex %in% c("female","f"),"Female",
                       ifelse(sex %in% c("male","m"),"Male","Missing"))
  scores$age_group <- factor(age_group, levels=c(age_labels,"Missing"))
  scores$library_construction <- unname(provider$library_construction[ids])
  list(qc=provider$metrics, quality=quality, q_summary=qs, det=det,
       pca_scores=scores, pca_percent=fit$percent, audit=reports$counts)
}

assemble_six <- function(input) {
  processed <- prepare_exrna(input$excerp, input$plasma, input$batches)
  raw <- read_fastqc(input$ex_fastqc, input$plasma, plasma=TRUE, pattern=input$id_pattern)
  q <- raw$quality
  q$sample_id <- q$sampleID
  m <- processed$metrics
  reads <- raw$reads[paste(m$sample_id,"R1",sep="|")]
  both <- is.finite(reads) & is.finite(m$input_reads)
  message("Figure 6: ", length(raw$ids), " raw R1 samples and ", nrow(m), " processed.")
  list(metrics=m, lengths=processed$lengths, bio=processed$bio, quality_plot=q,
       audit=c(raw$counts, processed=nrow(m), overlap=sum(both),
               different_read_totals=sum(both & reads != m$input_reads)))
}
