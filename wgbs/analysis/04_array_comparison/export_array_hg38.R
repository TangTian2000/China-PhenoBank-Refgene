#!/usr/bin/env Rscript

# Required Bioconductor packages
# minfi, GenomicRanges, rtracklayer
# 450K and EPIC v2 annotation packages

suppressPackageStartupMessages({
    library(minfi)
    library(GenomicRanges)
    library(rtracklayer)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
    stop(
        "Usage: Rscript export_array_hg38.R ",
        "OUTPUT_DIR hg19ToHg38.over.chain"
    )
}

outdir <- args[1]
chain_file <- args[2]

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(chain_file))

# ============================================================
# Check the liftOver chain
# ============================================================

if (!file.exists(chain_file)) {
    stop("Chain file does not exist: ", chain_file)
}

if (grepl("\\.gz$", chain_file, ignore.case = TRUE)) {
    stop(
        "Please decompress the chain file first: ",
        chain_file
    )
}

header <- readLines(
    chain_file,
    n = 10,
    warn = FALSE
)

if (!any(grepl("^chain[[:space:]]", header))) {
    stop("Invalid chain file header: ", chain_file)
}

# Import the uncompressed chain file.
chain <- rtracklayer::import.chain(chain_file)

cat("LiftOver chain successfully loaded.\n")
cat("Number of chain blocks:", length(chain), "\n")

autosomes <- paste0("chr", 1:22)

packages <- c(
    "IlluminaHumanMethylation450kanno.ilmn12.hg19",
    "IlluminaHumanMethylationEPICv2anno.20a1.hg38"
)

names(packages) <- c("450K", "EPICv2")

for (platform in names(packages)) {

    pkg <- packages[[platform]]

    if (!requireNamespace(pkg, quietly = TRUE)) {
        stop("Package not installed: ", pkg)
    }

    suppressPackageStartupMessages(
        library(pkg, character.only = TRUE)
    )

    anno_object <- get(
        pkg,
        envir = as.environment(paste0("package:", pkg))
    )

    ann <- minfi::getAnnotation(anno_object)

    # Retain CpG probes with valid autosomal coordinates.
    probe_ids <- rownames(ann)

    keep <- grepl("^cg[0-9]+", probe_ids) &
        !is.na(ann$chr) &
        !is.na(ann$pos) &
        as.character(ann$chr) %in% autosomes &
        ann$pos > 0

    chr <- as.character(ann$chr[keep])
    pos <- as.integer(ann$pos[keep])

    # Represent each CpG as a two-base interval on the reference strand.
    gr <- GRanges(
        seqnames = chr,
        ranges = IRanges(start = pos, width = 2L)
    )

    if (platform != "EPICv2") {

        lifted <- rtracklayer::liftOver(gr, chain)

        # Retain unique mappings.
        unique_hit <- which(
            S4Vectors::elementNROWS(lifted) == 1L
        )

        gr <- unlist(
            lifted[unique_hit],
            use.names = FALSE
        )

        # Require an intact two-base interval.
        gr <- gr[width(gr) == 2L]
    }

    x <- data.frame(
        chr = as.character(seqnames(gr)),
        pos = start(gr),
        stringsAsFactors = FALSE
    )

    x <- x[
        x$chr %in% autosomes &
        !is.na(x$pos) &
        x$pos > 0,
        ,
        drop = FALSE
    ]

    # Collapse probes that target the same coordinate.
    x <- unique(x)

    x$chr <- factor(x$chr, levels = autosomes)

    x <- x[order(x$chr, x$pos), ]

    x$chr <- as.character(x$chr)

    outfile <- file.path(
        outdir,
        paste0(platform, ".hg38.tsv")
    )

    write.table(
        x,
        outfile,
        sep = "\t",
        row.names = FALSE,
        quote = FALSE
    )

    cat(
        platform, ": ",
        format(nrow(x), big.mark = ","),
        " unique autosomal CpG coordinates\n",
        sep = ""
    )

    cat("Output:", outfile, "\n")
}
