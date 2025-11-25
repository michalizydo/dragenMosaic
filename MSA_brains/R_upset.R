#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(VariantAnnotation)
  library(ComplexUpset)
  library(ggplot2)
  library(patchwork)
})

# ----------------- FONT SETTINGS -----------------
TITLE_FONT <- 16  # axis titles
TICK_FONT  <- 16  # axis tick labels
SAMPLE_FONT <- 16 
LABEL_FONT <- 5   # labels above bars (intersection counts)
# -------------------------------------------------

# counts above bars
ggplot2::update_geom_defaults("text", list(size = LABEL_FONT, vjust = -0.7))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript R_upset.R input.vcf.gz output.png")
}

vcf_file   <- args[1]
output_png <- args[2]

# --------------------------------------------------
# Read VCF & first 4 samples
# --------------------------------------------------
vcf <- readVcf(vcf_file)
all_samples <- samples(header(vcf))

if (length(all_samples) < 4) {
  stop("VCF has fewer than 4 samples")
}

samples4 <- all_samples[1:4]
cat("Using VCF samples (original):\n")
print(samples4)

# ---- YOUR DISPLAY NAMES ----
sample_labels <- c(
  "Cerebellar gray matter",
  "Cerebellar white matter",
  "Cingulate cortex",
  "Cingulate white matter"
)
# -----------------------------

if (length(sample_labels) != length(samples4)) {
  stop("sample_labels must have length 4")
}
cat("Using display labels:\n")
print(sample_labels)

gt <- geno(vcf)$GT[, samples4, drop = FALSE]
gt_chr <- as.matrix(gt)

# --------------------------------------------------
# Presence = GT not in {0/0, 0|0, ./., .|., .}
# --------------------------------------------------
present_mat <- !(is.na(gt_chr) |
                 gt_chr %in% c("0/0", "0|0", "./.", ".|.", "."))

# keep only variants present in at least one of the 4 samples
keep <- rowSums(present_mat) > 0
present_mat <- present_mat[keep, , drop = FALSE]

cat("Variants included after filtering:", nrow(present_mat), "\n")

presence_df <- as.data.frame(present_mat)
colnames(presence_df) <- sample_labels
presence_df[] <- lapply(presence_df, as.logical)

# --------------------------------------------------
# Top intersection bars (black, labels above)
# --------------------------------------------------
intersection_panel <- (
  intersection_size(
    counts               = TRUE,
    bar_number_threshold = 1e9,   # all labels above bars
    fill                 = "black",
    colour               = "black",
    width                = 0.4,
    text                 = list(vjust = -0.7, size = LABEL_FONT)
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.20)),
    name   = "Intersection size"
  ) +
  theme(
    axis.text.x  = element_blank(),
    axis.title.x = element_blank(),

    axis.text.y  = element_text(size = TICK_FONT),
    axis.title.y = element_text(size = 20),

    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.3),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.line.y        = element_line(color = "grey50"),
    axis.ticks.y       = element_line(color = "grey50")
  )
)

# --------------------------------------------------
# RIGHT: UpSet without set-size panel
# --------------------------------------------------
up_right <- ComplexUpset::upset(
  presence_df,
  intersect = sample_labels,
  name      = "",
  base_annotations = list(
    "Intersection size" = intersection_panel
  ),
  set_sizes    = FALSE,  # <--- no built-in left panel
  height_ratio = 0.4
)
up_right <- up_right + theme(
  axis.text.y = element_text(
    size   = SAMPLE_FONT,
    colour = "black"
  )
)

# --------------------------------------------------
# LEFT: custom set-size panel with 0 and 15k labels
# --------------------------------------------------
set_counts <- colSums(presence_df)
max_set    <- max(set_counts)

set_df <- data.frame(
  sample = factor(sample_labels, levels = rev(sample_labels)),
  count  = as.numeric(set_counts[match(sample_labels, names(set_counts))])
)

set_left <- ggplot(set_df, aes(x = count, y = sample)) +
  geom_col(width = 0.6, fill = "black") +
  scale_x_reverse(
    limits = c(max_set * 1.05, 0),
    breaks = c(0, 15000),
    labels = c("0", "15k")
  ) +
  xlab("Set size") +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey80", linewidth = 0.3),
    panel.grid.minor.x = element_blank(),

    axis.text.x  = element_text(size = TICK_FONT - 2),
    axis.title.x = element_text(size = TITLE_FONT, margin = margin(t = 0)),

    axis.text.y  = element_blank(),
    axis.title.y = element_blank(),

    axis.line.x  = element_line(color = "grey50"),
    axis.ticks.x = element_line(color = "grey50"),

    plot.margin  = margin(5, 0, 5, 5)
  )

# --------------------------------------------------
# COMBINE: left spacer+set_size aligned with intersection+matrix
# --------------------------------------------------

# left column: empty top (same relative height as intersection),
#              set-size bars bottom (same height as matrix)
left_col <- plot_spacer() / set_left +
  plot_layout(heights = c(0.9, 0.35))   # 0.4 matches height_ratio we used for UpSet

# full figure: left column | right UpSet
final_plot <- (left_col | up_right) +
  plot_layout(widths = c(0.6, 4.4))

ggsave(output_png, final_plot, width = 12, height = 5, dpi = 300)
cat("Saved ComplexUpset PNG to:", output_png, "\n")


