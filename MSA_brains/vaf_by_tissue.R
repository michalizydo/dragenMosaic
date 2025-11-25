#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(vcfR)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(tools)   # for file_path_sans_ext
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript vaf_by_tissue.R input.vcf[.gz] output_base.png [box|violin]")
}

vcf_file   <- args[1]
output_png <- args[2]
plot_type  <- if (length(args) >= 3) args[3] else "violin"
plot_type  <- match.arg(plot_type, c("box", "violin"))

# -------- CONFIG --------
max_af    <- 0.15   # ignore AF values above this
snvs_only <- FALSE   # set FALSE if you want to keep indels

# FONT SETTINGS
TITLE_FONT      <- 12
AXIS_TITLE_FONT <- 11
TICK_FONT       <- 9

# Titles for the two charts
title_brain1 <- "MSA2 mosaic variants AF distribution"
title_brain2 <- "MSA1 mosaic variants AF distribution"

# X-axis labels
xlab_brain1 <- "Number of brain regions with variant"
xlab_brain2 <- "Number of brain regions with variant"

# Derive base name and dir so we can add suffixes
out_dir  <- dirname(output_png)
out_base <- file_path_sans_ext(basename(output_png))

out_brain1 <- file.path(out_dir, paste0(out_base, "_brain1_1to4.png"))
out_brain2 <- file.path(out_dir, paste0(out_base, "_brain2_1to2.png"))

message("Reading VCF with vcfR: ", vcf_file)
vcf <- read.vcfR(vcf_file, verbose = FALSE)

# ----------------------------
# (Optional) restrict to SNVs only
# ----------------------------
fix <- vcfR::getFIX(vcf)   # CHROM, POS, ID, REF, ALT, QUAL, FILTER
if (snvs_only) {
  is_snv <- nchar(fix[, "REF"]) == 1 &
            nchar(fix[, "ALT"]) == 1 &
            !grepl(",", fix[, "ALT"], fixed = TRUE)
  vcf <- vcf[is_snv, ]
  fix <- fix[is_snv, , drop = FALSE]
  message("Keeping ", nrow(vcf), " SNV variants after SNV-only filter.")
}

# ----------------------------
# Extract FORMAT/AF as numeric matrix
# ----------------------------
af_mat <- vcfR::extract.gt(vcf, element = "AF", as.numeric = TRUE)
if (is.null(af_mat)) {
  stop("No FORMAT/AF field found in the VCF (extract.gt returned NULL).")
}

sample_names <- colnames(af_mat)
if (is.null(sample_names)) {
  sample_names <- paste0("sample_", seq_len(ncol(af_mat)))
  colnames(af_mat) <- sample_names
  sample_names <- colnames(af_mat)
}

if (length(sample_names) < 6) {
  stop("Script expects at least 6 samples: 1–4 = brain 1, 5–6 = brain 2.")
}

samples_brain1 <- sample_names[1:4]
samples_brain2 <- sample_names[5:6]

# ----------------------------
# Helper: build long DF for a given sample subset
# ----------------------------
build_long_df <- function(af_sub, sample_subset, max_af) {
  presence  <- af_sub > 0 & !is.na(af_sub)
  n_tissues <- rowSums(presence)  # count within this subset only

  af_df <- as.data.frame(af_sub)
  af_df$variant_id <- seq_len(nrow(af_sub))

  variant_counts <- data.frame(
    variant_id = seq_len(nrow(af_sub)),
    n_tissues  = n_tissues
  )

  af_long <- af_df %>%
    pivot_longer(
      cols      = all_of(sample_subset),
      names_to  = "sample",
      values_to = "AF"
    ) %>%
    left_join(variant_counts, by = "variant_id") %>%
    filter(!is.na(AF),
           AF > 0,
           AF <= max_af,
           n_tissues > 0)

  af_long
}

# ----------------------------
# Build data for brain 1 (samples 1–4)
# ----------------------------
af_brain1 <- af_mat[, samples_brain1, drop = FALSE]
af_long_brain1 <- build_long_df(af_brain1, samples_brain1, max_af)

af_long_brain1 <- af_long_brain1 %>%
  filter(n_tissues >= 1, n_tissues <= length(samples_brain1))

# ----------------------------
# Build data for brain 2 (samples 5–6)
# ----------------------------
af_brain2 <- af_mat[, samples_brain2, drop = FALSE]
af_long_brain2 <- build_long_df(af_brain2, samples_brain2, max_af)

af_long_brain2 <- af_long_brain2 %>%
  filter(n_tissues >= 1, n_tissues <= length(samples_brain2))

# ----------------------------
# Plot helper
# ----------------------------
make_plot <- function(df, plot_title, xlab_text, plot_type) {
  if (nrow(df) == 0) return(NULL)

  p <- ggplot(df, aes(x = factor(n_tissues),
                      y = AF,
                      fill = factor(n_tissues)))

  if (plot_type == "violin") {
    p <- p + geom_violin(trim = FALSE, alpha = 0.8)
  } else {
    p <- p + geom_boxplot(alpha = 0.9, outlier.size = 0.4)
  }

  p +
    scale_fill_brewer(palette = "Pastel1") +
    xlab(xlab_text) +
    ylab("Allele fraction (AF)") +
    ggtitle(plot_title) +
    theme_bw(base_size = TICK_FONT) +
    theme(
      legend.position = "none",
      plot.title   = element_text(hjust = 0.5, face = "bold", size = TITLE_FONT),
      axis.title.x = element_text(face = "bold", size = AXIS_TITLE_FONT),
      axis.title.y = element_text(face = "bold", size = AXIS_TITLE_FONT),
      axis.text.x  = element_text(size = TICK_FONT),
      axis.text.y  = element_text(size = TICK_FONT)
    )
}

# ----------------------------
# Brain 1 plot (1–4 on x-axis)
# ----------------------------
if (nrow(af_long_brain1) > 0) {
  p1 <- make_plot(af_long_brain1, title_brain1, xlab_brain1, plot_type)
  ggsave(out_brain1, p1, width = 6, height = 4, dpi = 300)
  message("Saved: ", out_brain1)
} else {
  message("No variants with AF in brain 1 after filtering; not saving ", out_brain1)
}

# ----------------------------
# Brain 2 plot (1–2 on x-axis)
# ----------------------------
if (nrow(af_long_brain2) > 0) {
  p2 <- make_plot(af_long_brain2, title_brain2, xlab_brain2, plot_type)
  ggsave(out_brain2, p2, width = 6, height = 4, dpi = 300)
  message("Saved: ", out_brain2)
} else {
  message("No variants with AF in brain 2 after filtering; not saving ", out_brain2)
}
