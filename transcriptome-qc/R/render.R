# Use the original figure geometry, measured on the PDF device.
make_renderer <- function(width_mm, height_mm, font, dpi = 300L) {
  force(width_mm)
  force(height_mm)
  function(path, type, draw, width = width_mm, height = height_mm) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    if (type == "pdf") {
      grDevices::cairo_pdf(path, width=width/25.4, height=height/25.4, family=font, bg="white")
    } else if (requireNamespace("ragg", quietly=TRUE)) {
      ragg::agg_png(path, width=width, height=height, units="mm", res=dpi, background="white")
    } else {
      grDevices::png(path, width=width, height=height, units="mm", res=dpi, type="cairo", bg="white")
    }
    on.exit(grDevices::dev.off())
    draw()
    invisible(path)
  }
}

write_summary <- function(x, path) {
  write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}
