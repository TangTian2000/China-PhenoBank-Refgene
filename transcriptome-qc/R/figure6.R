# Figure 6. R1 quality and processed metrics retain independent sample sets.
figure6 <- function(data, FIG_DIR, panels = FALSE) {
  metrics <- data$metrics
  bio <- data$bio
  lengths <- data$lengths
  quality_plot <- data$quality_plot
  quality_plot_ids <- unique(quality_plot$sample_id)
  TOP_BIOTYPES <- 7L
  QUALITY_MAX_BP <- 30L
  EXRNA_COLOURS <- c("#4A79B7", "#9CC0E2", "#4DADC0", "#D4A738")
  dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)
  write_tsv <- function(x,name) write_summary(x,file.path(FIG_DIR,name))
  QC_WIDTH_MM <- 210
  QC_HEIGHT_MM <- NA_real_
  QC_ROW_HEIGHTS_MM <- NULL
  QC_MARGIN_MM <- 3
  QC_CELL_WIDTH_MM <- (QC_WIDTH_MM - 2 * QC_MARGIN_MM) / 3
  QC_CELL_HEIGHT_MM <- NA_real_
  QC_FONT <- "Arial"
  QC_PNG_DPI <- 300L
  qc_theme <- function() {
    theme_classic(base_size = 10, base_family = QC_FONT) +
      theme(aspect.ratio = NULL, text = element_text(family = QC_FONT, size = 10),
        plot.title = element_text(size = 12, face = "bold", lineheight = 1.05,
                                  margin = margin(b = 2.8, unit = "mm")),
        plot.title.position = "plot",
        plot.tag = element_text(size = 12, face = "bold"),
        plot.subtitle = element_blank(), plot.caption = element_blank(),
        axis.title = element_text(size = 12, face = "plain"),
        axis.text = element_text(size = 12, colour = "grey20"),
        axis.line = element_line(linewidth = .35),
        axis.ticks = element_line(linewidth = .35),
        strip.text = element_text(size = 10, face = "plain"),
        strip.background = element_blank(),
        legend.title = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = 10),
        legend.key.height = grid::unit(3.5, "mm"),
        legend.key.width = grid::unit(3.5, "mm"),
        legend.spacing.x = grid::unit(1, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(1, "mm"),
        panel.spacing = grid::unit(2, "mm"),
        plot.margin = margin(0, 3, 1, 1, unit = "mm"))
  }

  QC_GAP_X_MM <- 4
  QC_GAP_Y_MM <- 3
  QC_TITLE_AREA_MM <- 7
  QC_INNER_WIDTH_MM <- QC_WIDTH_MM - 2 * QC_MARGIN_MM
  QC_PANEL_HEIGHT_MM <- 53

  row1_width <- QC_INNER_WIDTH_MM - QC_GAP_X_MM
  row2_width <- QC_INNER_WIDTH_MM - QC_GAP_X_MM
  row3_width <- QC_INNER_WIDTH_MM - QC_GAP_X_MM
  QC_PANEL_WIDTHS_MM <- c(A=row1_width/2, B=row1_width/2,
    C=2*row2_width/3, D=row2_width/3,
    E=row3_width/3, F=2*row3_width/3)
  QC_PANEL_X_MM <- c(A=0, B=unname(QC_PANEL_WIDTHS_MM['A'])+QC_GAP_X_MM,
    C=0, D=unname(QC_PANEL_WIDTHS_MM['C'])+QC_GAP_X_MM,
    E=0, F=unname(QC_PANEL_WIDTHS_MM['E'])+QC_GAP_X_MM)
  QC_PANEL_ROWS <- c(A=1L, B=1L, C=2L, D=2L, E=3L, F=3L)
  qc_format_panel <- function(p, tag) {

    p + labs(tag = NULL, title = paste0(tolower(tag), "  ", p$labels$title))
  }
  qc_borders_mm <- function(g) {
    k <- grepl("^panel", g$layout$name)
    if (!any(k)) stop("No panel found.")
    l <- min(g$layout$l[k]); r <- max(g$layout$r[k])
    t <- min(g$layout$t[k]); b <- max(g$layout$b[k])
    su <- function(x, idx) if (length(idx)) sum(x[idx]) else grid::unit(0, "mm")
    c(left = grid::convertWidth(su(g$widths, seq_len(l-1L)), "mm", TRUE),
      right = grid::convertWidth(su(g$widths, if (r < length(g$widths))
        seq.int(r+1L, length(g$widths)) else integer()), "mm", TRUE),
      top = grid::convertHeight(su(g$heights, seq_len(t-1L)), "mm", TRUE),
      bottom = grid::convertHeight(su(g$heights, if (b < length(g$heights))
        seq.int(b+1L, length(g$heights)) else integer()), "mm", TRUE))
  }
  qc_pad_grob <- function(g, target) {
    z <- qc_borders_mm(g)
    if (any(target + 1e-6 < z)) stop("Invalid alignment margins.")
    g$widths[1] <- g$widths[1] + grid::unit(target['left']-z['left'], "mm")
    j <- length(g$widths)
    g$widths[j] <- g$widths[j] + grid::unit(target['right']-z['right'], "mm")
    g$heights[1] <- g$heights[1] + grid::unit(target['top']-z['top'], "mm")
    j <- length(g$heights)
    g$heights[j] <- g$heights[j] + grid::unit(target['bottom']-z['bottom'], "mm")
    g$respect <- FALSE
    g
  }
  qc_draw_at <- function(g, x, top, width, height) {
    grid::pushViewport(grid::viewport(x=grid::unit(x, "mm"),
      y=grid::unit(1, "npc")-grid::unit(top, "mm"),
      width=grid::unit(width, "mm"), height=grid::unit(height, "mm"),
      just=c("left", "top")))
    grid::grid.draw(g)
    grid::popViewport()
  }
  qc_measure_layout <- function(build) {
    tmp <- tempfile(fileext = ".pdf")
    grDevices::cairo_pdf(tmp, width = QC_WIDTH_MM / 25.4, height = 12,
                        family = QC_FONT, bg = "white")
    on.exit({grDevices::dev.off(); unlink(tmp)}, add = TRUE)
    build()
  }

  exrna_theme <- qc_theme
  exrna_number <- function(x) format(x, trim = TRUE, scientific = FALSE, big.mark = ",")
  exrna_distribution <- function(d, tag, title, ylabel, colours) {
    d <- d[is.finite(d$value), , drop = FALSE]
    ggplot(d, aes(group, value, fill = group, colour = group)) +
      geom_violin(trim = TRUE, width = 0.75, alpha = 0.30, linewidth = 0.35) +
      geom_point(position = position_jitter(width = 0.10, height = 0, seed = 20261102),
        alpha = 0.30, size = 0.65) +
      geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", colour = "grey25", linewidth = 0.35) +
      scale_fill_manual(values = colours) + scale_colour_manual(values = colours) +
      labs(tag = tag, title = title, x = NULL, y = ylabel) +
      exrna_theme() + theme(legend.position = "none")
  }
  exrna_curve_summary <- function(d) {
    d <- d[is.finite(d$position) & is.finite(d$value), , drop = FALSE]
    if (!nrow(d)) return(data.frame(position = numeric(), median = numeric(), q25 = numeric(), q75 = numeric()))
    out <- do.call(rbind, lapply(split(d$value, d$position), function(v) {
      data.frame(median = median(v), q25 = unname(quantile(v, .25)), q75 = unname(quantile(v, .75)))
    }))
    out$position <- as.numeric(rownames(out))
    out[order(out$position), c("position", "median", "q25", "q75")]
  }
  exrna_curve <- function(d, tag, title, xlabel, ylabel, colour) {
    d <- d[is.finite(d$position) & is.finite(d$value), , drop = FALSE]
    centre <- exrna_curve_summary(d)
    ggplot() +
      geom_line(data = d, aes(position, value, group = id), colour = colour, alpha = 0.12, linewidth = 0.25) +
      geom_ribbon(data = centre, aes(position, ymin = q25, ymax = q75), fill = colour, alpha = 0.3) +
      geom_line(data = centre, aes(position, median), colour = colour, linewidth = 0.7) +
      labs(tag = tag, title = title, x = xlabel, y = ylabel) + exrna_theme()
  }

  stage_data <- rbind(
    data.frame(id = metrics$sample_id, group = "Raw", value = metrics$input_reads / 1e6),
    data.frame(id = metrics$sample_id, group = "Post-filter", value = metrics$postfilter_reads / 1e6))
  stage_data$group <- factor(stage_data$group, levels = c("Raw", "Post-filter"))
  pA <- exrna_distribution(stage_data, "A", "Read yield", "Reads (million)",
    colours = c(Raw = EXRNA_COLOURS[1], "Post-filter" = EXRNA_COLOURS[2]))
  pB <- exrna_curve(data.frame(id = quality_plot$sample_id,
    position = quality_plot$position, value = quality_plot$mean_quality), "B",
    "Raw R1 quality", "Position in read (bp)",
    "Mean Phred score", EXRNA_COLOURS[3]) +
    geom_hline(yintercept = 30, linetype = 2, colour = "grey50", linewidth = 0.35) +
    scale_x_continuous(limits = c(1, QUALITY_MAX_BP), breaks = unique(c(1, round(QUALITY_MAX_BP / 2), QUALITY_MAX_BP))) +
    scale_y_continuous(limits = c(0, 40), breaks = seq(0, 40, 10))
  length_dat <- lengths[is.finite(lengths$pct) & is.finite(lengths$length), , drop = FALSE]

  length_dat$has_reads <- length_dat$pct > 0
  if ("count" %in% names(length_dat)) {
    count_known <- is.finite(length_dat$count)
    length_dat$has_reads[count_known] <- length_dat$count[count_known] > 0
  }
  length_position_audit <- do.call(rbind, lapply(split(length_dat, length_dat$length), function(d) {
    count_ok <- if ("count" %in% names(d)) is.finite(d$count) else rep(FALSE, nrow(d))
    data.frame(length_nt=d$length[1], n_samples_with_record=length(unique(d$sample_id)),
      n_samples_positive=length(unique(d$sample_id[d$has_reads])),
      n_count_available=sum(count_ok),
      total_count_known=if (any(count_ok)) sum(d$count[count_ok]) else NA_real_,
      max_pct=max(d$pct), median_pct=median(d$pct))
  }))
  if (is.null(length_position_audit) || !any(length_dat$has_reads))
    stop("No positive read length counts.")
  length_position_audit <- length_position_audit[order(length_position_audit$length_nt), ]
  first_length_with_reads <- min(length_dat$length[length_dat$has_reads])
  if (first_length_with_reads >= 100)
    stop("No positive lengths below 100 nt.")
  length_position_audit$draw_in_C <- length_position_audit$length_nt >= first_length_with_reads &
    length_position_audit$length_nt <= 100
  length_plot_full <- data.frame(id=length_dat$sample_id,
    position=length_dat$length, value=length_dat$pct)
  write_tsv(exrna_curve_summary(length_plot_full), 'read_length_unified_median_IQR.tsv')
  length_plot <- length_plot_full[length_plot_full$position >= first_length_with_reads, , drop=FALSE]
  pC <- exrna_curve(length_plot, "C", "Read length",
    "Read length (nt)", "Reads within sample (%)", EXRNA_COLOURS[3]) +
    scale_x_continuous(breaks=seq(0, 100, 20), expand=expansion(mult=.03)) +
    scale_y_continuous(expand=expansion(mult=.05)) +
    coord_cartesian(xlim=c(first_length_with_reads, 100))

  mapping_dat <- metrics[is.finite(metrics$mapping_pct), c("sample_id", "mapping_pct"), drop = FALSE]
  mapping_dat <- mapping_dat[order(mapping_dat$mapping_pct, mapping_dat$sample_id), , drop = FALSE]
  mapping_dat$rank <- seq_len(nrow(mapping_dat))
  pD <- exrna_distribution(data.frame(id = mapping_dat$sample_id, group = "All samples",
    value = mapping_dat$mapping_pct), "D", "Mapping rate", "Mapped / alignment\ninput reads (%)",
    colours = c("All samples" = EXRNA_COLOURS[1])) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(x = "Samples") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  miRNA_yield <- metrics[is.finite(metrics$miRNA_reads_M),
    c("sample_id", "batch", "miRNA_reads", "miRNA_reads_M"), drop = FALSE]
  pE <- exrna_distribution(data.frame(id = miRNA_yield$sample_id, group = "All samples",
    value = miRNA_yield$miRNA_reads_M), "E", "miRNA yield", "miRNA reads (million)",
    colours = c("All samples" = EXRNA_COLOURS[1])) + expand_limits(y = 0) +
    labs(x = "Samples") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  # Calculate both denominators. Only the classified composition is stacked.
  if (is.null(bio) || !nrow(bio)) stop("No biotype counts.")
  bio$mapped_reads <- metrics$mapped_reads[match(bio$sample_id, metrics$sample_id)]
  bio$RPM <- exrna_percent(bio$count, bio$mapped_reads) * 1e4
  bio$percent_of_mapped <- bio$RPM / 1e4

  bio_for_summary <- bio[is.finite(bio$mapped_reads) & bio$mapped_reads > 0 &
    !is.na(bio$biotype) & nzchar(bio$biotype), , drop = FALSE]
  bio <- bio[is.finite(bio$RPM), ]
  if (!nrow(bio)) stop("No positive genome-mapped read totals.")
  biotype_ids <- unique(bio$sample_id)
  summary_types <- sort(unique(bio_for_summary$biotype))
  biotype_values <- lapply(summary_types, function(type) {
    values <- setNames(rep(0, length(biotype_ids)), biotype_ids)
    rows <- bio_for_summary[bio_for_summary$biotype == type &
      bio_for_summary$sample_id %in% biotype_ids, , drop = FALSE]
    by_sample <- split(rows$percent_of_mapped, rows$sample_id)
    for (id in names(by_sample)) {
      v <- by_sample[[id]]
      values[id] <- if (all(is.finite(v))) sum(v) else NA_real_
    }
    values
  })
  names(biotype_values) <- summary_types
  biotype_summary <- do.call(rbind, lapply(summary_types, function(type) {
    v <- biotype_values[[type]]; good <- v[is.finite(v)]
    q <- if (length(good)) unname(quantile(good, c(.25, .5, .75))) else rep(NA_real_, 3)
    data.frame(biotype = type, unit = "percent_of_genome_mapped_reads",
      n_total = length(v), n = length(good), n_missing = sum(!is.finite(v)),
      Q1 = q[1], median = q[2], Q3 = q[3], stringsAsFactors = FALSE)
  }))
  write_tsv(biotype_summary, "percent_genome_mapped.tsv")

  composition_check <- do.call(rbind, lapply(split(bio_for_summary,
    bio_for_summary$sample_id), function(d) {
      ok <- all(is.finite(d$count) & d$count >= 0)
      total <- if (ok) sum(d$count) else NA_real_
      data.frame(sample_id=d$sample_id[1], classified_count=total,
        composition_valid=ok && is.finite(total) && total > 0)
    }))
  valid_composition_ids <- composition_check$sample_id[composition_check$composition_valid]
  if (any(!composition_check$composition_valid))
    warning("Excluded invalid biotype totals.")
  bio <- bio[bio$sample_id %in% valid_composition_ids, , drop=FALSE]
  if (!nrow(bio)) stop("No valid biotype totals.")
  biotype_ids <- unique(bio$sample_id)
  classified_totals <- tapply(bio$count, bio$sample_id, sum)
  bio$classified_count <- unname(classified_totals[bio$sample_id])
  bio$percent_of_assigned <- 100 * bio$count / bio$classified_count
  composition_summary <- do.call(rbind, lapply(sort(unique(bio$biotype)), function(type) {
    v <- setNames(rep(0, length(biotype_ids)), biotype_ids)
    d <- bio[bio$biotype == type, , drop=FALSE]
    z <- tapply(d$percent_of_assigned, d$sample_id, sum)
    v[names(z)] <- z
    q <- unname(quantile(v, c(.25, .5, .75)))
    data.frame(biotype=type, unit="percent_of_classified_biotype_counts",
      n=length(v), Q1=q[1], median=q[2], Q3=q[3])
  }))
  write_tsv(composition_summary, "percent_classified.tsv")

  abundance <- sort(tapply(bio$count, bio$biotype, sum), decreasing = TRUE)
  major <- head(names(abundance)[names(abundance) != "other" & abundance > 0], TOP_BIOTYPES)
  if ("miRNA" %in% names(abundance)) major <- unique(c("miRNA", major))[seq_len(min(TOP_BIOTYPES, length(unique(c("miRNA", major)))))]
  bio$display_type <- ifelse(bio$biotype %in% major, bio$biotype, "other")
  grouped <- aggregate(cbind(count, RPM) ~ sample_id + batch + display_type, data = bio, FUN = sum)
  sort_value <- setNames(rep(0, length(biotype_ids)), biotype_ids)
  mir_rows <- bio[bio$biotype == "miRNA", ]
  if (nrow(mir_rows)) {
    mv <- tapply(mir_rows$percent_of_assigned, mir_rows$sample_id, sum)
    sort_value[names(mv)] <- mv
  } else {
    warning("No miRNA counts. Sorting by the largest class.")
    vv <- bio[bio$biotype == major[1], ]
    mv <- tapply(vv$percent_of_assigned, vv$sample_id, sum); sort_value[names(mv)] <- mv
  }
  sample_order <- names(sort_value)[order(-sort_value, names(sort_value))]
  grouped$rank <- match(grouped$sample_id, sample_order)
  type_levels <- c(major, if ("other" %in% grouped$display_type) "other")
  grouped$display_type <- factor(grouped$display_type, levels = type_levels)

  biotype_colours <- c(miRNA = "#9691B3", misc_RNA = "#D4A738",
    tRNA = "#4A79B7", protein_coding = "#52A88C",
    retained_intron = "#B6DA90", snRNA = "#5C4394", snoRNA = "#BE514B",
    piRNA = "#C3877B", rRNA = "#628874", mRNA = "#52A88C",
    lncRNA = "#9B997D", other = "#D5D7D9")
  unknown <- setdiff(type_levels, names(biotype_colours))
  type_palette <- c(biotype_colours, if (length(unknown))
    setNames(grDevices::hcl.colors(length(unknown), "Dark 3"), sort(unknown)))
  xmax <- if (length(sample_order) %in% 950:1000) 1000 else length(sample_order) + .5
  xt <- if (xmax == 1000) seq(0,1000,200) else pretty(c(0,length(sample_order)),5)
  grouped$percent_of_mapped <- grouped$RPM / 1e4
  grouped$classified_count <- unname(classified_totals[grouped$sample_id])
  grouped$percent_of_assigned <- 100 * grouped$count / grouped$classified_count
  composition_sums <- tapply(grouped$percent_of_assigned, grouped$sample_id, sum)
  if (any(abs(composition_sums - 100) > 1e-7)) stop("Composition does not sum to 100%.")
  pF <- ggplot(grouped, aes(rank, percent_of_assigned, fill = display_type)) +
    geom_col(width = 1, color = NA, position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = type_palette, breaks = type_levels,
                      labels = ifelse(type_levels == "other", "Other", type_levels), drop = FALSE) +
    scale_x_continuous(breaks = xt, expand = expansion(mult = c(.015, .025))) +
    scale_y_continuous(breaks = seq(0, 100, 25), labels = exrna_number,
      expand = expansion(mult = c(0, 0))) +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 100)) +
    labs(tag = "F", title = "RNA biotype composition by read counts",
      x = "Samples", y = "Reads (%)") +
    exrna_theme() +
    theme(legend.position = "bottom", legend.direction = "horizontal",
      legend.text = element_text(size=8), legend.key.height = grid::unit(2, "mm"),
      legend.key.width = grid::unit(2, "mm"), legend.spacing.x = grid::unit(0, "mm")) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE))
  panel_n <- data.frame(panel = c("A_Raw", "A_Postfilter", "B_Raw_R1_quality", "C_Length",
    "D_Mapping", "E_miRNA_reads", "F_Biotype"),
    n = c(sum(is.finite(metrics$input_reads)), sum(is.finite(metrics$postfilter_reads)), length(quality_plot_ids),
      length(unique(length_dat$sample_id)), nrow(mapping_dat), nrow(miRNA_yield), length(sample_order)))
  write_tsv(panel_n, "panel_counts.tsv")
  summary_fields <- intersect(c("input_reads", "postfilter_reads", "postfilter_Gb", "mapped_reads",
    "mean_read_length", "mapping_pct", "miRNA_reads", "miRNA_reads_M", "rRNA_pct", "UniVec_pct"), names(metrics))
  summary_table <- do.call(rbind, lapply(summary_fields, function(k) {
    v <- metrics[[k]]; v <- v[is.finite(v)]
    data.frame(metric = k, n = length(v), min = if (length(v)) min(v) else NA_real_,
      q25 = if (length(v)) unname(quantile(v, .25)) else NA_real_,
      median = if (length(v)) median(v) else NA_real_,
      q75 = if (length(v)) unname(quantile(v, .75)) else NA_real_, max = if (length(v)) max(v) else NA_real_)
  }))
  write_tsv(summary_table, "summary.tsv")

  plots <- list(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF)
  for (key in names(plots)) plots[[key]] <- qc_format_panel(plots[[key]], key)

  exrna_layout <- qc_measure_layout(function() {
    axis_size <- 12
    candidates <- lapply(plots, function(p) p + theme(
      aspect.ratio=NULL, legend.position="none"))
    gs <- lapply(candidates, ggplotGrob)
    borders <- do.call(rbind, lapply(gs, qc_borders_mm))
    target <- apply(borders, 2, max)

    if (target['top'] > QC_TITLE_AREA_MM + 1e-6)
      stop("Font exceeds the allocated heading height.")
    target['top'] <- QC_TITLE_AREA_MM

    panel_borders <- borders
    panel_borders[, 'top'] <- target['top']
    panel_borders[, 'bottom'] <- target['bottom']
    panel_borders[, 'right'] <- pmax(panel_borders[, 'right'], 3)

    first_column <- c('A', 'C', 'E')
    panel_borders[first_column, 'left'] <- max(panel_borders[first_column, 'left'])
    gs <- setNames(lapply(names(gs), function(key)
      qc_pad_grob(gs[[key]], panel_borders[key, ])), names(gs))
    panel_width <- QC_PANEL_WIDTHS_MM - rowSums(panel_borders[, c('left','right'), drop=FALSE])
    if (any(panel_width <= 10))
      stop("Insufficient panel width.")

    for (legend_size in c(8, 7.5, 7, 6.5, 6)) {
      lp <- plots$F + theme(legend.text=element_text(size=legend_size))
      lg <- ggplotGrob(lp)
      idx <- which(grepl('^guide-box', lg$layout$name) &
        vapply(lg$grobs, function(g) !inherits(g, 'zeroGrob'), logical(1)))
      if (length(idx) != 1L) stop("Expected one composition legend.")
      legend <- lg$grobs[[idx]]
      legend_width <- grid::convertWidth(sum(legend$widths), 'mm', TRUE)
      if (legend_width <= QC_PANEL_WIDTHS_MM['F']) break
    }
    if (legend_width > QC_PANEL_WIDTHS_MM['F']) stop("Composition legend exceeds the panel width.")
    legend_height <- grid::convertHeight(sum(legend$heights), 'mm', TRUE)

    candidates$F <- candidates$F + theme(legend.position='bottom',
      legend.direction='horizontal', legend.text=element_text(size=legend_size))
    list(grobs=gs, plots=candidates, legend=legend, legend_width=legend_width,
      legend_height=legend_height, axis_size=axis_size, borders=target,
      panel_borders=panel_borders, panel_width=panel_width)
  })
  plots <- exrna_layout$plots
  QC_MAIN_HEIGHT_MM <- QC_PANEL_HEIGHT_MM + sum(exrna_layout$borders[c('top','bottom')])
  QC_ROW_HEIGHTS_MM <- c(QC_MAIN_HEIGHT_MM, QC_MAIN_HEIGHT_MM,
                         QC_MAIN_HEIGHT_MM + 2 + exrna_layout$legend_height)
  QC_ROW_TOP_MM <- c(0, QC_ROW_HEIGHTS_MM[1]+QC_GAP_Y_MM,
    sum(QC_ROW_HEIGHTS_MM[1:2])+2*QC_GAP_Y_MM)
  QC_HEIGHT_MM <- sum(QC_ROW_HEIGHTS_MM) + 2*QC_GAP_Y_MM + 2*QC_MARGIN_MM
  QC_CELL_HEIGHT_MM <- QC_MAIN_HEIGHT_MM
  write_tsv(exrna_curve_summary(data.frame(position=quality_plot$position,
                       value=quality_plot$mean_quality)), "base_quality.tsv")
  qc_render <- make_renderer(QC_WIDTH_MM, QC_HEIGHT_MM, QC_FONT, QC_PNG_DPI)
  qc_draw_f_legend <- function(x, top) {
    qc_draw_at(exrna_layout$legend,
      x+(QC_PANEL_WIDTHS_MM['F']-exrna_layout$legend_width)/2,
      top+QC_MAIN_HEIGHT_MM+2, exrna_layout$legend_width, exrna_layout$legend_height)
  }
  draw_exrna_combined <- function() {
    grid::grid.newpage()
    for (key in names(plots)) {
      x <- QC_MARGIN_MM + QC_PANEL_X_MM[key]
      top <- QC_MARGIN_MM + QC_ROW_TOP_MM[QC_PANEL_ROWS[key]]
      qc_draw_at(exrna_layout$grobs[[key]], x, top,
                 QC_PANEL_WIDTHS_MM[key], QC_MAIN_HEIGHT_MM)
      if (key == 'F') qc_draw_f_legend(x, top)
    }
  }
  dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
  qc_render(file.path(FIG_DIR, "Figure6.pdf"), "pdf", draw_exrna_combined)
  qc_render(file.path(FIG_DIR, "Figure6.png"), "png", draw_exrna_combined)
  if (panels) {
  FIG_DIR <- file.path(FIG_DIR,"panels")
  for (tag in names(plots)) local({
    key <- tag
    width_mm <- QC_PANEL_WIDTHS_MM[key]
    height_mm <- if (key == 'F') QC_ROW_HEIGHTS_MM[3] else QC_MAIN_HEIGHT_MM
    draw_panel <- function() {
      grid::grid.newpage()
      qc_draw_at(exrna_layout$grobs[[key]], 0, 0, width_mm, QC_MAIN_HEIGHT_MM)
      if (key == 'F') qc_draw_f_legend(0, 0)
    }
    qc_render(file.path(FIG_DIR, paste0('Figure6_', key, '.pdf')), 'pdf', draw_panel,
              width=width_mm, height=height_mm)
    qc_render(file.path(FIG_DIR, paste0('Figure6_', key, '.png')), 'png', draw_panel,
              width=width_mm, height=height_mm)
  })
  }
  invisible(panel_n)
}
