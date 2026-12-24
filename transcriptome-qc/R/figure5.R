# Figure 5. The same intersection is used for all panels.
figure5 <- function(data, FIG_DIR, panels = FALSE) {
  qc <- data$qc
  quality <- data$quality
  q_summary <- data$q_summary
  det <- data$det
  pca_scores <- data$pca_scores
  pca_percent <- data$pca_percent
  AGE_LABELS <- age_labels
  SAVE_INDIVIDUAL_PANELS <- panels
  WB_COL <- c("#52A88C", "#4DADC0", "#D4A738", "#B19EC7")

  QC_WIDTH_MM <- 210
  QC_HEIGHT_MM <- NA_real_
  QC_ROW_HEIGHTS_MM <- NULL
  QC_MARGIN_MM <- 3
  QC_GAP_X_MM <- 4
  QC_GAP_Y_MM <- 2
  QC_HEADER_MM <- 5
  QC_CELL_WIDTH_MM <- (QC_WIDTH_MM - 2 * QC_MARGIN_MM) / 3
  QC_CELL_HEIGHT_MM <- NA_real_
  QC_FONT <- "Arial"
  QC_PNG_DPI <- 300L
  qc_theme <- function() {
    theme_classic(base_size = 10, base_family = QC_FONT) +
      theme(aspect.ratio = 1, text = element_text(family = QC_FONT, size = 10),
        plot.title = element_text(size = 12, face = "bold", lineheight = 1.05,
                                  margin = margin(b = 4)),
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
        plot.margin = margin(1, 2, 1, 2))
  }
  qc_title <- function(x, width = 22L) paste(strwrap(x, width = width), collapse = "\n")
  qc_format_panel <- function(p, tag = NULL, wrap_title = TRUE) {
    if (!is.null(tag)) p <- p + labs(tag = tolower(tag))
    if (wrap_title && !is.null(p$labels$title)) p <- p + labs(title = qc_title(p$labels$title))
    p
  }

  qc_align_grobs <- function(gs, fixed_margins = TRUE, align_vertical = TRUE) {
    borders <- lapply(gs, function(g) {
      k <- grepl("^panel", g$layout$name)
      if (!any(k)) stop("No panel found.")
      l <- min(g$layout$l[k]); r <- max(g$layout$r[k])
      t <- min(g$layout$t[k]); b <- max(g$layout$b[k])
      sum_units <- function(x, idx) if (length(idx)) sum(x[idx]) else grid::unit(0, "mm")
      list(left = sum_units(g$widths, seq_len(l - 1L)),
           right = sum_units(g$widths, if (r < length(g$widths)) seq.int(r + 1L, length(g$widths)) else integer()),
           top = sum_units(g$heights, seq_len(t - 1L)),
           bottom = sum_units(g$heights, if (b < length(g$heights)) seq.int(b + 1L, length(g$heights)) else integer()))
    })
    minimum <- if (fixed_margins) c(left = 0, right = 1.5, top = 0, bottom = 0) else
      c(left = 0, right = 0, top = 0, bottom = 0)
    target <- lapply(names(minimum), function(side) do.call(grid::unit.pmax,
      c(list(grid::unit(minimum[[side]], "mm")), lapply(borders, `[[`, side))))
    names(target) <- names(minimum)
    for (i in seq_along(gs)) {
      g <- gs[[i]]; z <- borders[[i]]
      g$widths[1] <- g$widths[1] + target$left - z$left
      j <- length(g$widths); g$widths[j] <- g$widths[j] + target$right - z$right
      if (align_vertical) {
        g$heights[1] <- g$heights[1] + target$top - z$top
        j <- length(g$heights); g$heights[j] <- g$heights[j] + target$bottom - z$bottom
      }
      gs[[i]] <- g
    }
    gs
  }
  qc_draw_cell <- function(g, row, col) {
    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = col))
    grid::grid.draw(g)
    grid::popViewport()
  }
  qc_page_viewport <- function() {
    grid::viewport(width = grid::unit(QC_WIDTH_MM - 2 * QC_MARGIN_MM, "mm"),
      height = grid::unit(QC_HEIGHT_MM - 2 * QC_MARGIN_MM, "mm"),
      layout = grid::grid.layout(5, 1, heights = grid::unit(c(
        QC_ROW_HEIGHTS_MM[1], QC_GAP_Y_MM, QC_ROW_HEIGHTS_MM[2], QC_GAP_Y_MM,
        QC_ROW_HEIGHTS_MM[3]), "mm")))
  }

  qc_square_height <- function(g, width = QC_CELL_WIDTH_MM) {
    k <- grepl("^panel", g$layout$name)
    if (!any(k)) stop("No panel found.")
    pc <- seq.int(min(g$layout$l[k]), max(g$layout$r[k]))
    pr <- seq.int(min(g$layout$t[k]), max(g$layout$b[k]))
    side <- grid::convertWidth(sum(g$widths[-pc]), "mm", valueOnly = TRUE)
    extra <- grid::convertHeight(sum(g$heights[-pr]), "mm", valueOnly = TRUE)
    panel_width <- width - side
    if (!is.finite(panel_width) || panel_width <= 0) stop("Insufficient width for a square panel.")
    panel_width + extra
  }
  qc_measure_layout <- function(build) {
    tmp <- tempfile(fileext = ".pdf")
    grDevices::cairo_pdf(tmp, width = QC_WIDTH_MM / 25.4, height = 12,
                        family = QC_FONT, bg = "white")
    on.exit({grDevices::dev.off(); unlink(tmp)}, add = TRUE)
    build()
  }

  # Rank samples independently for panels c and e.
  wb_theme <- qc_theme
  wb_rank <- function(values, tag, title, y, y_min = 0, point_size = .75) {
    d <- data.frame(value = sort(values[is.finite(values)]))
    d$rank <- seq_len(nrow(d))
    ggplot(d, aes(rank, value)) + geom_point(colour = WB_COL[1], size = point_size, alpha = .7) +
      labs(tag = tag, title = title, x = "Sample rank", y = y) +
      scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 4), expand = expansion(mult = c(0, .04))) +
      coord_cartesian(ylim = c(y_min, NA)) + wb_theme()
  }
  wb_dist <- function(values, tag, title, y) {
    d <- data.frame(group = "All samples", value = values[is.finite(values)])
    ggplot(d, aes(group, value)) +
      geom_violin(fill = "#4A79B7", colour = "#4A79B7", alpha = .3, trim = TRUE, width = .90, linewidth = .35) +
      geom_point(position = position_jitter(width = .10, height = 0, seed = 20261102),
                 colour = "#4A79B7", size = .65, alpha = .3) +
      geom_boxplot(width = .14, outlier.shape = NA, fill = "white", colour = "grey25", linewidth = .35) +
      labs(tag = tag, title = title, x = NULL, y = y) + wb_theme()
  }

  a_values <- qc$yield_Gb[is.finite(qc$yield_Gb)]
  if (!length(a_values)) stop("No usable yield values.")
  a_range <- c(floor(min(a_values)), ceiling(max(a_values)))
  if (diff(a_range) <= 0) a_range <- a_range + c(-.5, .5)
  # Use fewer bins for a small example. Keep the study's 35 bins at cohort scale.
  bins <- if (length(a_values) < 100L) ceiling(sqrt(length(a_values))) else 35L
  a_breaks <- seq(a_range[1], a_range[2], length.out = bins + 1L)
  pA <- ggplot(qc, aes(yield_Gb)) + geom_histogram(breaks = a_breaks, fill = "#9691B3", colour = "white") +
    scale_x_continuous(expand = expansion(mult = 0)) +
    coord_cartesian(xlim = c(min(a_range[1], 49), 50), expand = FALSE) +
    labs(tag = "A", title = "Sequencing yield", x = "Bases (Gb)", y = "Number of samples") + wb_theme()
  pB <- ggplot() +
    geom_ribbon(data = q_summary, aes(position, ymin = lower, ymax = upper, fill = read_end), alpha = .25) +
    geom_line(data = quality, aes(position, mean_quality, group = interaction(sampleID, read_end), colour = read_end),
              linewidth = .15, alpha = .06) +
    geom_line(data = q_summary, aes(position, median, colour = read_end), linewidth = .6) +
    geom_hline(yintercept = 30, linetype = "dashed", colour = "grey50") +
    facet_wrap(~read_end, nrow = 1) +
    scale_x_continuous(breaks = c(0, 75, 150)) +
    scale_y_continuous(breaks = seq(20, 100, 5), expand = expansion(mult = c(0, .02))) +
    coord_cartesian(ylim = c(20, max(40, ceiling(max(quality$mean_quality, na.rm = TRUE)/10)*10))) +
    scale_colour_manual(values = setNames(WB_COL[2:3], c("R1", "R2")), guide = "none") +
    scale_fill_manual(values = setNames(WB_COL[2:3], c("R1", "R2")), guide = "none") +
    labs(tag = "B", title = "Base quality", x = "Position in read (bp)", y = "Mean Phred score") + wb_theme() +
    theme(aspect.ratio = 2)

  pC <- wb_rank(qc$Q30_pct, "C", "Q30 bases", "Q30 bases (%)", y_min = 75, point_size = .4)
  pD <- wb_dist(qc$mapping_pct, "D", "Mapping ratio", "Mapping ratio (%)")
  pE <- wb_rank(det$detected_genes, "E", "Detected genes", "Detected genes", y_min = min(8000, floor(min(det$detected_genes)*0.9)), point_size = .4)

  # All three views share the same principal components.
  wb_palette <- function(levels) {
    base <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
              "#332288", "#882255", "#44AA99", "#AA4499", "#999933", "#661100")
    known <- setdiff(levels, "Missing")
    n <- length(known)
    cols <- if (n <= length(base)) base[seq_len(n)] else grDevices::hcl.colors(n, "Dynamic")
    c(setNames(cols, known), Missing = "#909090")[levels]
  }

  wb_library_palette <- function(levels) {
    known <- setdiff(levels, "Missing")
    n <- length(known)
    if (!n) return(c(Missing = "#808080")[levels])
    candidate <- expand.grid(h = seq(0, 358, 2), c = c(45, 65, 85), l = c(35, 48, 61, 74))
    hex <- unique(with(candidate, grDevices::hcl(h, c, l)))
    lab <- grDevices::convertColor(t(grDevices::col2rgb(hex)) / 255, from = "sRGB", to = "Lab")
    keep <- lab[, 1] >= 30 & lab[, 1] <= 78
    hex <- hex[keep]; lab <- lab[keep, , drop = FALSE]
    if (n > length(hex)) stop("Too many library batches for this palette.")
    seed <- grDevices::convertColor(t(grDevices::col2rgb("#0072B2")) / 255,
                                   from = "sRGB", to = "Lab")
    selected <- which.min(rowSums(sweep(lab, 2, as.numeric(seed), "-")^2))
    min_dist <- rep(Inf, nrow(lab))
    while (length(selected) < n) {
      dist <- rowSums(sweep(lab, 2, lab[tail(selected, 1), ], "-")^2)
      min_dist <- pmin(min_dist, dist)
      min_dist[selected] <- -Inf
      selected <- c(selected, which.max(min_dist))
    }
    c(setNames(hex[selected], known), Missing = "#808080")[levels]
  }
  pca_plot <- function(group, title, ordered_levels = NULL, palette_values = NULL) {
    d <- pca_scores
    lev <- if (is.null(ordered_levels)) sort(unique(as.character(d[[group]]))) else
      ordered_levels[ordered_levels %in% as.character(d[[group]])]
    d[[group]] <- factor(d[[group]], levels = lev)
    ggplot(d, aes(PC1, PC2, colour = .data[[group]])) +
      geom_point(size = 1, alpha = .85) +
      scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) + scale_colour_manual(values = if (is.null(palette_values)) wb_palette(lev) else palette_values, drop = FALSE) +
      labs(title = title, x = sprintf("PC1 (%.1f%%)", pca_percent[1]),
           y = sprintf("PC2 (%.1f%%)", pca_percent[2])) +
      guides(colour = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(alpha = 1, size = 2))) +
      wb_theme() + theme(aspect.ratio = 1, legend.margin = margin(0,0,0,0),
                         legend.box.spacing = grid::unit(1, "mm"))
  }
  pSex <- pca_plot("sex", "Colored by sex")
  pAge <- pca_plot("age_group", "Colored by age", c(AGE_LABELS, "Missing"))
  library_levels <- sort(unique(pca_scores$library_construction))
  library_colours <- wb_library_palette(library_levels)
  pLibrary_base <- pca_plot("library_construction", "Colored by library batch",
                           palette_values = library_colours)

  wb_pca_legend <- function(p, ncol) {
    p <- p + theme(
      legend.position = "bottom", legend.direction = "horizontal",
      legend.text = element_text(size = 7, margin = margin(t = .2, r = 1.5, b = .2, l = .8)),
      legend.key.height = grid::unit(3.1, "mm"),
      legend.key.width = grid::unit(2.5, "mm"),
      legend.spacing.x = grid::unit(1, "mm"),
      legend.spacing.y = grid::unit(.4, "mm"),
      legend.margin = margin(1, 1, 1, 1)) +
      guides(colour = guide_legend(ncol = ncol, byrow = TRUE,
        keyheight = grid::unit(3.1, "mm"), keywidth = grid::unit(2.5, "mm"),
        override.aes = list(alpha = 1, size = 1.6)))
    if ("legend.key.spacing.y" %in% names(theme_get()))
      p <- p + theme(legend.key.spacing.y = grid::unit(.4, "mm"),
                     legend.key.spacing.x = grid::unit(1, "mm"))
    p
  }
  wb_library_plot <- function(ncol = 5L) wb_pca_legend(pLibrary_base, ncol)
  pLibrary <- wb_library_plot(5L)
  plots <- list(A = pA, B = pB, C = pC, D = pD, E = pE,
                PCA_sex = pSex, PCA_age = pAge, PCA_library_construction = pLibrary)
  dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

  for (i in 1:5) plots[[i]] <- qc_format_panel(plots[[i]], letters[i])
  for (key in c("C", "D", "E")) plots[[key]] <- plots[[key]] + labs(x = "Samples")

  plots$D <- plots$D +
    scale_x_discrete(labels = NULL, breaks = NULL, expand = expansion(add = 0)) +
    coord_cartesian(xlim = c(.47, 1.53))
  plots$B <- plots$B + theme(strip.text = element_text(size = 10,
    margin = margin(t = .4, b = .4, unit = "mm")))
  for (key in LETTERS[1:5]) plots[[key]]$theme$aspect.ratio <- NULL
  plots$PCA_sex <- wb_pca_legend(pSex, 2L)
  plots$PCA_age <- wb_pca_legend(pAge, 2L)
  plots$PCA_library_construction <- wb_library_plot(5L)
  wb_y_title_left_mm <- function(body) {

    label_idx <- which(body$layout$name == "ylab-l")
    if (length(label_idx) != 1L) stop("Cannot locate the vertical axis title.")
    left <- body$layout$l[label_idx]
    label_left <- if (left > 1L)
      grid::convertWidth(sum(body$widths[seq_len(left - 1L)]), "mm", valueOnly = TRUE) else 0
    ylabel <- body$grobs[[label_idx]]

    if (inherits(ylabel, "titleGrob") && length(ylabel$widths) >= 3L)
      label_left <- label_left + grid::convertWidth(ylabel$widths[1], "mm", valueOnly = TRUE)
    label_left
  }

  wb_heading <- function(title, tag = NULL, body = NULL, width_mm = NULL) {
    prefix <- if (is.null(tag)) "" else paste0(tolower(tag), "   ")
    gp <- grid::gpar(fontfamily = QC_FONT, fontface = "bold", fontsize = 12)
    heading <- grid::textGrob(paste0(prefix, title),
      x = grid::unit(1, "mm"),
      y = grid::unit(1, "npc") - grid::unit(2.5, "mm"),
      just = c("left", "centre"), gp = gp)
    if (!is.null(body) && !is.null(width_mm)) {
      label_left <- wb_y_title_left_mm(body)
      heading_width <- grid::convertWidth(grid::grobWidth(heading), "mm", valueOnly = TRUE)
      if (label_left + heading_width > width_mm)
        stop("Panel heading exceeds the available width.")
      heading$x <- grid::unit(label_left, "mm")
    }
    heading
  }
  wb_frame <- function(body, heading, body_height, extra_gap = 0) {
    g <- gtable::gtable(widths = grid::unit(1, "null"),
      heights = grid::unit(c(QC_HEADER_MM + extra_gap, body_height), "mm"))
    g <- gtable::gtable_add_grob(g, heading, t = 1, l = 1, clip = "off")
    gtable::gtable_add_grob(g, body, t = 2, l = 1, clip = "off")
  }
  wb_layout <- qc_measure_layout(function() {
    inner <- QC_WIDTH_MM - 2 * QC_MARGIN_MM
    row1w <- (inner - QC_GAP_X_MM) * c(1/3, 2/3)
    row2_available <- inner - 2 * QC_GAP_X_MM
    row2w <- row2_available * c(71, 54, 71) / 196
    pw <- row2_available / 3
    widths <- setNames(c(row1w, row2w), LETTERS[1:5])
    stopifnot(isTRUE(all.equal(unname(widths["C"]), unname(widths["E"]))))

    bodies <- qc_align_grobs(lapply(plots[1:5], function(p) {
      g <- ggplotGrob(p + labs(title = NULL, tag = NULL))
      g$respect <- FALSE
      g
    }), align_vertical = FALSE)

    bodies[c("A", "B")] <- qc_align_grobs(bodies[c("A", "B")])
    bodies[c("C", "D", "E")] <- qc_align_grobs(bodies[c("C", "D", "E")])
    body_height <- max(vapply(bodies, qc_square_height, numeric(1), width = row1w[1]))

    d_left_adjustment <- wb_y_title_left_mm(bodies[["E"]]) - wb_y_title_left_mm(bodies[["D"]])
    bodies[["D"]]$widths[1] <- bodies[["D"]]$widths[1] + grid::unit(d_left_adjustment, "mm")
    metric_height <- QC_HEADER_MM + body_height
    title_extra <- setNames(c(0, 0, 1, 1, 1), LETTERS[1:5])
    gs <- lapply(LETTERS[1:5], function(key)
      wb_frame(bodies[[key]], wb_heading(gsub("\n", " ", plots[[key]]$labels$title), key,
                                        bodies[[key]], widths[[key]]), body_height, extra_gap = title_extra[[key]]))
    names(gs) <- LETTERS[1:5]
    keys <- c("PCA_sex", "PCA_age", "PCA_library_construction")
    legends <- lapply(plots[keys], function(p) {
      g <- ggplotGrob(p)
      idx <- which(grepl("^guide-box", g$layout$name) &
        vapply(g$grobs, function(x) !inherits(x, "zeroGrob"), logical(1)))
      if (length(idx) != 1L) stop("Cannot extract the PCA legend.")
      g$grobs[[idx]]
    })
    pca_bodies <- qc_align_grobs(lapply(plots[keys], function(p)
      ggplotGrob(p + labs(title = NULL, tag = NULL) + theme(legend.position = "none"))), fixed_margins = FALSE)
    pca_body_height <- max(vapply(pca_bodies, qc_square_height, numeric(1), width = pw))
    lh <- max(vapply(legends, function(g) grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE), numeric(1)))
    lw <- vapply(legends, function(g) grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE), numeric(1))
    if (any(lw > pw)) stop("Library legend exceeds the column width.")
    group_height <- QC_HEADER_MM + pca_body_height + 1.5 + lh
    groups <- lapply(keys, function(key) {
      lg <- legends[[key]]
      lg <- grid::grobTree(lg, vp = grid::viewport(x = .5, y = 1,
        just = c("centre", "top"), width = sum(lg$widths), height = sum(lg$heights)))
      g <- gtable::gtable(widths = grid::unit(1, "null"),
        heights = grid::unit(c(QC_HEADER_MM, pca_body_height, 1.5, lh), "mm"))
      g <- gtable::gtable_add_grob(g, wb_heading(plots[[key]]$labels$title, body = pca_bodies[[key]], width_mm = pw), t = 1, l = 1, clip = "off")
      g <- gtable::gtable_add_grob(g, pca_bodies[[key]], t = 2, l = 1, clip = "off")
      gtable::gtable_add_grob(g, lg, t = 4, l = 1, clip = "off")
    })
    names(groups) <- keys
    list(gs = gs, ps = groups,
         f_heading = wb_heading("Expression PCA", "f", pca_bodies[[1]], inner), row1w = row1w, row2w = row2w, pw = pw,
         panel_heights = c(setNames(rep(metric_height, 5), LETTERS[1:5]) + title_extra, setNames(rep(group_height, 3), keys)),
         panel_widths = c(widths, setNames(rep(pw, 3), keys)),
         row_heights = c(metric_height, metric_height + title_extra[["C"]], QC_HEADER_MM + group_height))
  })
  QC_ROW_HEIGHTS_MM <- wb_layout$row_heights
  QC_HEIGHT_MM <- sum(QC_ROW_HEIGHTS_MM) + 2 * QC_GAP_Y_MM + 2 * QC_MARGIN_MM
  QC_CELL_HEIGHT_MM <- QC_ROW_HEIGHTS_MM[1]
  wb_draw_row <- function(items, widths, row) {
    n <- length(items)
    allw <- rep(QC_GAP_X_MM, 2 * n - 1)
    allw[seq(1, 2 * n - 1, by = 2)] <- widths
    grid::pushViewport(grid::viewport(layout.pos.row = row,
      layout = grid::grid.layout(1, length(allw), widths = grid::unit(allw, "mm"))))
    for (i in seq_len(n)) qc_draw_cell(items[[i]], 1, 2 * i - 1)
    grid::popViewport()
  }
  wb_draw <- function() {
    grid::grid.newpage()
    grid::pushViewport(qc_page_viewport())
    wb_draw_row(wb_layout$gs[c("A", "B")], wb_layout$row1w, 1)
    wb_draw_row(wb_layout$gs[c("C", "D", "E")], wb_layout$row2w, 3)
    grid::pushViewport(grid::viewport(layout.pos.row = 5,
      layout = grid::grid.layout(2, 1, heights = grid::unit.c(grid::unit(QC_HEADER_MM, "mm"), grid::unit(1, "null")))))
    qc_draw_cell(wb_layout$f_heading, 1, 1)
    wb_draw_row(wb_layout$ps, rep(wb_layout$pw, 3), 2)
    grid::popViewport(2)
  }
  qc_render <- make_renderer(QC_WIDTH_MM, QC_HEIGHT_MM, QC_FONT, QC_PNG_DPI)
  wb_render <- qc_render
  stem <- file.path(FIG_DIR, "Figure5")
  wb_render(paste0(stem, ".pdf"), "pdf", wb_draw)
  wb_render(paste0(stem, ".png"), "png", wb_draw)
  if (SAVE_INDIVIDUAL_PANELS) {
    panel_dir <- file.path(FIG_DIR, "panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
    for (key in names(plots)) local({
      k <- key
      wb_render(file.path(panel_dir, paste0(k, ".pdf")), "pdf", function() {
        grid::grid.newpage()
        grid::grid.draw(if (k %in% names(wb_layout$ps)) wb_layout$ps[[k]] else wb_layout$gs[[k]])
      }, wb_layout$panel_widths[[k]], wb_layout$panel_heights[[k]])
    })
  }
  write_summary(q_summary, file.path(FIG_DIR,"base_quality.tsv"))
  vals <- list(yield_Gb=qc$yield_Gb, Q30_pct=qc$Q30_pct, mapping_pct=qc$mapping_pct,
               detected_genes=det$detected_genes)
  summary <- data.frame(metric=names(vals), n=vapply(vals,function(x) sum(is.finite(x)),integer(1)),
                        median=vapply(vals,median,numeric(1),na.rm=TRUE))
  write_summary(summary,file.path(FIG_DIR,"summary.tsv"))
  write_summary(data.frame(component=c("PC1","PC2"),percent=pca_percent),file.path(FIG_DIR,"variance.tsv"))
  invisible(summary)
}
