#!/usr/bin/env Rscript
## SBS96 cosine similarity between multiple VCFs in one directory
## Each VCF = one sample; compares all against all.

suppressPackageStartupMessages({
  library(VariantAnnotation)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Biostrings)
  library(dplyr)
  library(reshape2)
  library(ggplot2)
})

## -------- CONFIG --------
vcf_dir <- "input_allmosaic"   # your single folder with multiple VCFs
out_dir <- "cosmic_per_sample_similarity_allmosaic"
dir.create(out_dir, showWarnings = FALSE)

cols <- c("C>A","C>G","C>T","T>A","T>C","T>G")
comp <- c(A="T", C="G", G="C", T="A")
genome <- BSgenome.Hsapiens.UCSC.hg38
refseqs <- seqnames(genome)

## -------- HELPERS --------
cosine_similarity <- function(a,b) sum(a*b)/(sqrt(sum(a^2))*sqrt(sum(b^2)))

make_full_sbs96_df <- function(df_counts) {
  sub_order <- c("C>A","C>G","C>T","T>A","T>C","T>G")
  contexts  <- expand.grid(base1=c("A","C","G","T"), base3=c("A","C","G","T"))
  all_ctx   <- apply(contexts, 1, paste0, collapse="")
  grid <- expand.grid(SubType=sub_order, Context=all_ctx)
  out  <- merge(grid, df_counts, by=c("SubType","Context"), all.x=TRUE, sort=FALSE)
  out$Count[is.na(out$Count)] <- 0
  out
}

## -------- PER-VCF SPECTRA --------
vcf_files <- list.files(vcf_dir, pattern="\\.vcf(\\.gz)?$", full.names=TRUE)
message("🧠 Found ", length(vcf_files), " VCFs in ", vcf_dir)

sample_spectra <- list()

for (vf in vcf_files) {
  sample_name <- sub("\\.vcf(\\.gz)?$", "", basename(vf))
  message("🔬 Processing ", sample_name)

  vcf <- tryCatch(readVcf(vf, genome="hg38"), error=function(e) NULL)
  if (is.null(vcf) || nrow(vcf)==0) {
    message("  ⚠️ Empty or unreadable: ", vf)
    next
  }

  ref <- as.character(ref(vcf))
  alt_first <- vapply(alt(vcf), function(x) if (length(x)>=1) as.character(x[1]) else NA_character_, character(1))
  chr <- as.character(seqnames(rowRanges(vcf)))
  pos <- start(rowRanges(vcf))
  keep <- !is.na(ref) & !is.na(alt_first) &
          nchar(ref)==1 & nchar(alt_first)==1 &
          ref %in% c("A","C","G","T") & alt_first %in% c("A","C","G","T")
  if (!any(keep)) next
  ref <- ref[keep]; alt <- alt_first[keep]; chr <- chr[keep]; pos <- pos[keep]
  idx <- ref %in% c("A","G"); ref[idx] <- comp[ref[idx]]; alt[idx] <- comp[alt[idx]]

  if (all(grepl("^chr", refseqs)) && !all(grepl("^chr", chr))) chr <- paste0("chr", chr)
  else if (!all(grepl("^chr", refseqs))) chr <- sub("^chr", "", chr)

  ctx <- tryCatch(as.character(getSeq(genome, names=chr, start=pos-1, end=pos+1)),
                  error=function(e) rep(NA_character_, length(pos)))
  bad <- is.na(ctx) | grepl("N", ctx)
  if (any(bad)) { ctx <- ctx[!bad]; ref <- ref[!bad]; alt <- alt[!bad] }
  if (length(ctx)==0) next
  rc_mask <- which(idx & !is.na(ctx))
  if (length(rc_mask)>0) ctx[rc_mask] <- as.character(reverseComplement(DNAStringSet(ctx[rc_mask])))

  sub <- paste0(ref,">",alt)
  df_counts <- data.frame(SubType=sub,
                          Context=paste0(substr(ctx,1,1), substr(ctx,3,3)),
                          Count=1L) |>
    group_by(SubType, Context) |>
    summarise(Count=sum(Count), .groups="drop")

  df_full <- make_full_sbs96_df(df_counts)
  vec <- df_full$Count / sum(df_full$Count)
  names(vec) <- paste0(df_full$Context, "[", df_full$SubType, "]")
  sample_spectra[[sample_name]] <- vec
}

if (length(sample_spectra) < 2) stop("Need at least 2 VCFs for comparison.")

## -------- SAMPLE SIMILARITY MATRIX --------
sample_names <- names(sample_spectra)
sim_matrix <- matrix(NA, nrow=length(sample_names), ncol=length(sample_names),
                     dimnames=list(sample_names, sample_names))

for (i in seq_along(sample_names)) {
  for (j in seq_along(sample_names)) {
    sim_matrix[i,j] <- cosine_similarity(sample_spectra[[i]], sample_spectra[[j]])
  }
}

message("✅ Sample-level cosine similarity matrix:")
print(round(sim_matrix, 4))

write.csv(sim_matrix, file.path(out_dir, "sample_cosine_similarity_matrix.csv"), row.names=TRUE)

## -------- HEATMAP (clean labels + smaller fonts) --------
simplify_name <- function(x) {
  # Drop full path
  base <- basename(x)
  # Remove file extension
  base <- sub("\\.vcf(\\.gz)?$", "", base)
  # Keep sample core + trailing tag (like AF0filter if present)
  # Extract first chunk before "_" and last chunk after last "."
  prefix <- sub("_.*$", "", base)
  suffix <- sub(".*\\.", "", base)
  if (suffix != prefix) paste0(prefix, ".", suffix) else prefix
}

simple_names <- sapply(sample_names, simplify_name)
rownames(sim_matrix) <- colnames(sim_matrix) <- simple_names

melted <- reshape2::melt(sim_matrix)
p <- ggplot(melted, aes(x=Var1, y=Var2, fill=value)) +
  geom_tile(color="white") +
  scale_fill_gradient(low="white", high="#3DB7E9", name="Cosine\nSimilarity") +
  geom_text(aes(label=round(value, 3)), size=1) +   # smaller font
  theme_minimal(base_size=8) +                        # smaller global font
  labs(title="Pairwise SBS96 Cosine Similarity (per VCF sample)", x="", y="") +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, size=7),
    axis.text.y = element_text(size=7),
    plot.title = element_text(size=10, face="bold")
  )

ggsave(file.path(out_dir, "sample_similarity_heatmap.pdf"), p, width=5, height=4)
message("📄 Output saved to: ", out_dir)

