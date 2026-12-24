#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the analysis output directory")
base_dir <- normalizePath(args[1], mustWork = TRUE)
inputs <- Sys.getenv("WGBS_INPUT", unset = base_dir)
suppressPackageStartupMessages(library(GenomicRanges))
raw_dir <- file.path(
    inputs, "raw_data"
)

ann_dir <- file.path(
    base_dir, "annotations"
)

out_dir <- file.path(
    base_dir, "QC_results", "site_statistics"
)

site_dir <- file.path(
    out_dir, "site_stats"
)

expected_final <- 15502416L
expected_reference <- 27852739L

# Reference CpG annotation block size
annotation_block_size <- 100000L
out_dir <- file.path(base_dir, "tables", "03_annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_tsv <- function(dat, filename) {

    write.table(
        dat,
        file = file.path(out_dir, filename),
        sep = "\t",
        row.names = FALSE,
        quote = FALSE,
        na = "NA"
    )
}

bed_files <- c(
    genes = "genes.hg38.bed",
    promoters = "promoters.hg38.bed",
    enhancers = "enhancers.hg38.bed",
    islands = "cpg_islands.hg38.bed"
)

# --------------------------------------------------------
# Read BED3 annotations
# --------------------------------------------------------

read_bed3 <- function(filename) {

    f <- file.path(
        ann_dir, filename
    )

    if (!file.exists(f)) {
        stop("Missing annotation: ", f)
    }

    x <- read.table(
        f,
        sep = "\t",
        header = FALSE,
        col.names = c(
            "chr", "start0", "end0"
        ),
        colClasses = c(
            "character",
            "integer",
            "integer"
        ),
        quote = "",
        comment.char = "",
        stringsAsFactors = FALSE
    )

    if (anyNA(x$start0) ||
        anyNA(x$end0) ||
        any(x$start0 < 0) ||
        any(x$end0 <= x$start0)) {

        stop(
            "Invalid BED coordinates: ",
            f
        )
    }

    x
}

beds <- lapply(
    bed_files,
    read_bed3
)

# --------------------------------------------------------
# Extract chromosome-specific genomic intervals
# --------------------------------------------------------

get_intervals <- function(bed, chr) {

    keep <- bed$chr == chr

    if (!any(keep)) {
        return(IRanges())
    }

    reduce(
        IRanges(
            start = bed$start0[keep] + 1L,
            end = bed$end0[keep]
        )
    )
}

# --------------------------------------------------------
# Build flanking regions of CpG islands
#
# inner=0, outer=2000: Shore
# inner=2000, outer=4000: Shelf
# --------------------------------------------------------

make_flanks <- function(ranges, inner, outer) {

    if (length(ranges) == 0L) {
        return(IRanges())
    }

    # Left flank
    left_start <- pmax(
        1L,
        start(ranges) - outer
    )

    left_end <- (
        start(ranges) - inner - 1L
    )

    left_keep <- (
        left_end >= left_start
    )

    left <- IRanges(
        start = left_start[left_keep],
        end = left_end[left_keep]
    )

    # Right flank
    right_start <- (
        end(ranges) + inner + 1L
    )

    right_end <- (
        end(ranges) + outer
    )

    right_keep <- (
        right_end >= right_start
    )

    right <- IRanges(
        start = right_start[right_keep],
        end = right_end[right_keep]
    )

    reduce(
        c(left, right)
    )
}

# --------------------------------------------------------
# Read reference CpG coordinates from original GRanges
# --------------------------------------------------------

raw_files <- list.files(
    raw_dir,
    pattern = "\\.(rdata|rda)$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
)

if (length(raw_files) == 0L) {
    stop("No raw GRanges files found")
}

raw_files <- sort(raw_files)

env <- new.env(parent = baseenv())

obj_names <- load(
    raw_files[1],
    envir = env
)

if (!"mgr" %in% obj_names) {
    stop("Original RData does not contain mgr")
}

ref <- get(
    "mgr",
    envir = env
)

if (!methods::is(ref, "GRanges")) {
    stop("mgr is not GRanges")
}

if (length(ref) != expected_reference) {
    stop("Reference CpG count mismatch")
}

ref_chr <- as.character(
    seqnames(ref)
)

ref_pos <- start(ref)

rm(ref, env)

invisible(gc())

# --------------------------------------------------------
# Initialize region summary
# --------------------------------------------------------

regions <- c(
    "Promoter",
    "Gene body",
    "Intergenic",
    "Enhancer",
    "CpG island",
    "Shore",
    "Shelf",
    "Open sea"
)

count_cols <- c(
    "Reference_CpGs",
    "Final_CpGs"
)

counts <- matrix(
    0,
    nrow = length(regions),
    ncol = length(count_cols),
    dimnames = list(
        regions,
        count_cols
    )
)

# --------------------------------------------------------
# Process chromosomes
# --------------------------------------------------------

for (chr in 1:22) {

    chrom <- paste0("chr", chr)

    cat(
        "Annotating ", chrom,
        "\n",
        sep = ""
    )

    site <- readRDS(
        file.path(
            site_dir,
            sprintf(
                "chr%02d_sites.rds",
                chr
            )
        )
    )

    reference_positions <- ref_pos[
        ref_chr == chrom
    ]

    if (anyDuplicated(reference_positions)) {
        stop("Duplicate reference CpGs: ", chrom)
    }

    idx <- match(
        site$pos,
        reference_positions
    )

    if (anyNA(idx)) {

        stop(
            "Post-QC coordinates not found ",
            "in reference: ", chrom
        )
    }

    nref <- length(
        reference_positions
    )

    is_final <- rep(
        FALSE, nref
    )

    final_idx <- idx[
        site$is_final
    ]

    is_final[final_idx] <- TRUE

    # ----------------------------------------------------
    # Build annotation intervals
    # ----------------------------------------------------

    gene <- get_intervals(
        beds$genes, chrom
    )

    promoter <- get_intervals(
        beds$promoters, chrom
    )

    enhancer <- get_intervals(
        beds$enhancers, chrom
    )

    island <- get_intervals(
        beds$islands, chrom
    )

    shore <- make_flanks(
        island,
        inner = 0L,
        outer = 2000L
    )

    shelf <- make_flanks(
        island,
        inner = 2000L,
        outer = 4000L
    )

    # ----------------------------------------------------
    # Process reference positions in blocks
    # ----------------------------------------------------

    for (s in seq.int(
        1L,
        nref,
        by = annotation_block_size
    )) {

        e <- min(
            s + annotation_block_size - 1L,
            nref
        )

        ix <- s:e

        # CpG cytosine start coordinate
        query <- IRanges(
            start = reference_positions[ix],
            width = 1L
        )

        in_promoter <- overlapsAny(
            query, promoter
        )

        in_gene <- overlapsAny(
            query, gene
        )

        in_enhancer <- overlapsAny(
            query, enhancer
        )

        in_island <- overlapsAny(
            query, island
        )

        in_shore <- overlapsAny(
            query, shore
        )

        in_shelf <- overlapsAny(
            query, shelf
        )

        # Gene classification is exclusive.
        # Enhancer is independent.
        # CpG context is exclusive.

        masks <- list(
            "Promoter" =
                in_promoter,

            "Gene body" =
                !in_promoter & in_gene,

            "Intergenic" =
                !in_promoter & !in_gene,

            "Enhancer" =
                in_enhancer,

            "CpG island" =
                in_island,

            "Shore" =
                !in_island & in_shore,

            "Shelf" =
                !in_island &
                !in_shore & in_shelf,

            "Open sea" =
                !in_island &
                !in_shore & !in_shelf
        )

        final_flag <- is_final[ix]

        for (nm in names(masks)) {

            mask <- masks[[nm]]

            counts[nm, "Reference_CpGs"] <-
                counts[nm, "Reference_CpGs"] +
                sum(mask)

            counts[nm, "Final_CpGs"] <-
                counts[nm, "Final_CpGs"] +
                sum(mask & final_flag)

        }
    }

    rm(
        site, reference_positions,
        is_final,
        idx, final_idx,
        gene, promoter, enhancer,
        island, shore, shelf
    )

    invisible(gc())
}

# --------------------------------------------------------
# Generate final region summary
# --------------------------------------------------------

regions_summary <- data.frame(
    Region = rownames(counts),
    counts,
    row.names = NULL,
    check.names = FALSE
)

regions_summary$Annotation <- c(
    rep("Gene annotation", 3),
    "Regulatory element",
    rep("CpG context", 4)
)

regions_summary$Reference_Coverage_Pct <-
    100 * regions_summary$Final_CpGs /
    regions_summary$Reference_CpGs

stopifnot(all(is.finite(regions_summary$Reference_Coverage_Pct)),
          sum(regions_summary$Final_CpGs[regions_summary$Annotation == "CpG context"]) == expected_final,
          sum(regions_summary$Final_CpGs[regions_summary$Annotation == "Gene annotation"]) == expected_final)
save_tsv(regions_summary, "functional_coverage.tsv")
