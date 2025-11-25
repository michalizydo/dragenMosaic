#!/usr/bin/env Rscript
## COSMIC-style SBS96 spectra — streaming & robust (final clean version)
## - Streams bgzipped VCFs chromosome by chromosome
## - Skips malformed contigs / NA contexts safely
## - Outputs: TSV (cosine similarities) + PDF plots

suppressPackageStartupMessages({
  library(VariantAnnotation)
  library(Rsamtools)
  library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Biostrings)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(sigminer)
  library(reshape2)
})

## -------------------- Paths --------------------
vcf_dir <- "input"
out_dir <- "cosmic_figures"
dir.create(out_dir, showWarnings = FALSE)

## -------------------- Constants --------------------
cols <- c("C>A"="#3DB7E9","C>G"="black","C>T"="#E75B6B",
          "T>A"="gray70","T>C"="#A0CF63","T>G"="#EEC900")
comp <- c(A="T", C="G", G="C", T="A")

genome  <- BSgenome.Hsapiens.UCSC.hg38
refseqs <- seqnames(genome)
std_chrs <- intersect(refseqs, paste0("chr", c(1:22, "X", "Y")))

## -------------------- Helpers --------------------
message_ok <- function(...) message(paste0(...), appendLF = TRUE)

make_full_sbs96_df <- function(df_counts) {
  sub_order <- c("C>A","C>G","C>T","T>A","T>C","T>G")
  contexts  <- expand.grid(base1=c("A","C","G","T"), base3=c("A","C","G","T"))
  all_ctx   <- apply(contexts, 1, paste0, collapse="")
  grid <- expand.grid(SubType=sub_order, Context=all_ctx, KEEP.OUT.ATTRS = FALSE)
  out  <- merge(grid, df_counts, by=c("SubType","Context"), all.x=TRUE, sort=FALSE)
  out$Count[is.na(out$Count)] <- 0L
  out$SubType <- factor(out$SubType, levels=sub_order)
  out$Context <- factor(out$Context, levels=all_ctx)
  out
}

## -------------------- Safe context extractor --------------------
extract_sbs_contexts <- function(vcf_obj, chr_name = NULL) {
  if (is.null(vcf_obj) || nrow(vcf_obj) == 0) return(NULL)

  ref <- as.character(ref(vcf_obj))
  alt_first <- vapply(alt(vcf_obj),
                      function(x) if (length(x) >= 1) as.character(x[1]) else NA_character_,
                      character(1))
  chr <- if (is.null(chr_name)) as.character(seqnames(rowRanges(vcf_obj))) else rep(chr_name, nrow(vcf_obj))
  pos <- start(rowRanges(vcf_obj))

  ## keep only canonical bases
  keep <- !is.na(ref) & !is.na(alt_first) &
          nchar(ref) == 1 & nchar(alt_first) == 1 &
          ref %in% c("A","C","G","T") & alt_first %in% c("A","C","G","T")
  if (!any(keep)) return(NULL)
  ref <- ref[keep]; alt <- alt_first[keep]; chr <- chr[keep]; pos <- pos[keep]

  ## standardize chromosome naming
  if (all(grepl("^chr", refseqs)) && !all(grepl("^chr", chr))) chr <- paste0("chr", chr)
  if (!all(grepl("^chr", refseqs))) chr <- sub("^chr", "", chr)

  idx_pur <- ref %in% c("A","G")
  if (any(idx_pur)) {
    ref[idx_pur] <- comp[ref[idx_pur]]
    alt[idx_pur] <- comp[alt[idx_pur]]
  }

  ## keep only coordinates with valid seqlengths
  valid_chrs <- chr %in% names(seqlengths(genome))
  chr <- chr[valid_chrs]; pos <- pos[valid_chrs]
  ref <- ref[valid_chrs]; alt <- alt[valid_chrs]
  idx_pur <- idx_pur[keep][valid_chrs]
  if (!length(chr)) return(NULL)

  ## clip to valid range
  starts <- pmax(pos - 1, 1)
  ends <- pmin(pos + 1, seqlengths(genome)[chr])

  ## safely get context
  ctx <- tryCatch({
    as.character(getSeq(genome, names=chr, start=starts, end=ends))
  }, error=function(e) rep(NA_character_, length(chr)))

  bad <- is.na(ctx) | grepl("N", ctx)
  if (any(bad)) {
    ref <- ref[!bad]; alt <- alt[!bad]; chr <- chr[!bad]; pos <- pos[!bad]
    idx_pur <- idx_pur[!bad]; ctx <- ctx[!bad]
  }
  if (!length(ctx)) return(NULL)

  ## reverse complement for purine refs
  if (any(idx_pur)) {
    rc_idx <- which(idx_pur & !is.na(ctx))
    ctx[rc_idx] <- as.character(reverseComplement(DNAStringSet(ctx[rc_idx])))
  }

  df <- data.frame(SubType=paste0(ref, ">", alt),
                   Context=paste0(substr(ctx, 1, 1), substr(ctx, 3, 3)),
                   Count=1L)
  df <- df[!is.na(df$Context), ]
  if (!nrow(df)) return(NULL)

  as_tibble(df) |>
    group_by(SubType, Context) |>
    summarise(Count = sum(Count), .groups = "drop")
}

## -------------------- Plot function --------------------
plot_sbs96 <- function(df_full, title_txt) {
  df_full$Label <- paste0(substr(df_full$Context,1,1), df_full$SubType, substr(df_full$Context,2,2))
  ggplot(df_full, aes(x=Label, y=Count, fill=SubType)) +
    geom_bar(stat="identity", width=0.9) +
    scale_fill_manual(values=cols, drop=FALSE) +
    facet_grid(. ~ SubType, scales="free_x", space="free_x") +
    theme_bw(base_size=8) +
    theme(panel.grid=element_blank(),
          axis.text.x=element_text(angle=90, vjust=0.5, hjust=1, size=5),
          axis.ticks.x=element_line(linewidth=0.2),
          strip.text=element_text(size=7, face="bold"),
          plot.title=element_text(size=10, face="bold", hjust=0.5),
          legend.position="none") +
    ylab("Count") + xlab("") + ggtitle(title_txt)
}

counts_to_cosmic_vector <- function(df_full) {
  left  <- substr(as.character(df_full$Context),1,1)
  right <- substr(as.character(df_full$Context),2,2)
  lbl <- paste0(left,"[",as.character(df_full$SubType),"]",right)
  v <- df_full$Count; names(v) <- lbl; v/sum(v)
}

## -------------------- Discover VCFs --------------------
vcf_files <- list.files(vcf_dir, pattern="\\.vcf\\.gz$", full.names=TRUE)
if (!length(vcf_files)) stop("❌ No VCFs found in: ", vcf_dir)
message_ok("🧠 Found ", length(vcf_files), " VCFs")

plots <- list(); sample_counts <- list()

## -------------------- Main loop --------------------
for (vf in vcf_files) {
  sample <- basename(vf)
  message_ok("🔬 Processing ", sample)
  use_tabix <- grepl("\\.vcf\\.gz$", vf) && file.exists(paste0(vf, ".tbi"))
  src <- if (use_tabix) TabixFile(vf) else vf

  vcf_header <- tryCatch(scanVcfHeader(src), error=function(e) NULL)
  if (is.null(vcf_header)) { message_ok("  ⚠️ unreadable header, skipping"); next }

  seqs <- intersect(seqlevels(vcf_header), std_chrs)
  if (!length(seqs)) seqs <- std_chrs

  all_chr_counts <- list()

  for (chr_i in seqs) {
    seqlen <- seqlengths(genome)[chr_i]
    if (is.na(seqlen)) next

    param_chr <- ScanVcfParam(fixed=c("REF","ALT"), info=NA, geno=NA,
                              which=GRanges(chr_i, IRanges(1, seqlen)))
    vcf_chr <- tryCatch(readVcf(src, genome="hg38", param=param_chr),
                        error=function(e) { message_ok("  ⚠️ readVcf() failed on ", chr_i, ": ", conditionMessage(e)); NULL })
    if (is.null(vcf_chr) || nrow(vcf_chr)==0) next

    if (!all(c("REF","ALT") %in% colnames(fixed(vcf_chr)))) {
      message_ok("  ⚠️ missing REF/ALT on ", chr_i, ", skipping")
      next
    }

    ref_vals <- as.character(ref(vcf_chr))
    if (anyNA(ref_vals)) {
      vcf_chr <- vcf_chr[!is.na(ref_vals)]
      message_ok("  ⚠️ removed NA REF rows on ", chr_i)
    }
    if (nrow(vcf_chr)==0) next

    df_chr <- tryCatch(extract_sbs_contexts(vcf_chr, chr_i),
                       error=function(e){ message_ok("  ⚠️ extract_sbs_contexts failed on ", chr_i, ": ", conditionMessage(e)); NULL })
    if (!is.null(df_chr) && nrow(df_chr)) all_chr_counts[[chr_i]] <- df_chr
    rm(vcf_chr); gc(FALSE)
  }

  if (!length(all_chr_counts)) { message_ok("  ⚠️ no SNVs/contexts, skipping"); next }

  df_counts <- bind_rows(all_chr_counts) |>
    group_by(SubType, Context) |>
    summarise(Count=sum(Count), .groups="drop")

  df_full <- make_full_sbs96_df(df_counts)
  plots[[sample]] <- plot_sbs96(df_full, sample)
  sample_counts[[sample]] <- df_full
}

if (!length(plots)) stop("❌ No spectra produced!")

## -------------------- COSMIC comparison --------------------
message_ok("🧩 Calculating cosine similarities between brain spectra and COSMIC signatures …")

cosine_similarity <- function(a,b){d<-sqrt(sum(a^2))*sqrt(sum(b^2));if(d==0) return(NA_real_);sum(a*b)/d}

cosmic_db <- sigminer::get_sig_db("SBS")
mat_cosmic <- as.matrix(cosmic_db$db)
colnames(mat_cosmic) <- paste0("SBS", seq_len(ncol(mat_cosmic)))
mat_cosmic <- sweep(mat_cosmic,2,colSums(mat_cosmic),"/")

corr_results <- lapply(names(sample_counts), function(nm){
  message_ok("🔗 Matching ", nm, " to COSMIC …")
  df_full <- sample_counts[[nm]]
  vec <- counts_to_cosmic_vector(df_full)
  common_labels <- intersect(rownames(mat_cosmic), names(vec))
  if (!length(common_labels)) return(NULL)
  vec_aligned <- vec[common_labels]
  mat_aligned <- mat_cosmic[common_labels,,drop=FALSE]
  sims <- apply(mat_aligned,2,function(x) cosine_similarity(vec_aligned,x))
  sims_sorted <- sort(sims,decreasing=TRUE)
  data.frame(Sample=nm,Signature=names(sims_sorted),
             CosineSimilarity=round(as.numeric(sims_sorted),4),
             Rank=seq_along(sims_sorted),stringsAsFactors=FALSE)
})
corr_results <- bind_rows(Filter(NROW, corr_results))

## -------------------- Output --------------------
if (nrow(corr_results)>0){
  write.table(corr_results,file.path(out_dir,"cosmic_similarity_ranking.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  message_ok("✅ Full COSMIC similarity ranking saved to TSV.")

  pdf(file.path(out_dir,"per_brain_plus_COSMIC_SBS96_FINAL.pdf"),
      width=8.5,height=11,onefile=TRUE)

  message_ok("🧠 Plotting all brain spectra …")
  n_per_page<-5; all_samples<-names(plots)
  for(i in seq(1,length(all_samples),by=n_per_page)){
    subplots<-plots[all_samples[i:min(i+n_per_page-1,length(all_samples))]]
    combined<-wrap_plots(subplots,ncol=1)+
      plot_annotation(title="Brain SBS96 Spectra",
                      theme=theme(plot.title=element_text(size=12,face="bold")))
    print(combined)
  }

  message_ok("🎨 Plotting COSMIC reference signatures (5 per page, aligned to brain label order) …")
  sbs_names <- colnames(mat_cosmic)
  sub_order <- c("C>A","C>G","C>T","T>A","T>C","T>G")
  contexts  <- expand.grid(base1=c("A","C","G","T"), base3=c("A","C","G","T"))
  context_order <- apply(contexts, 1, paste0, collapse = "")
  all_labels <- as.vector(sapply(sub_order, function(st){
    paste0(rep(c("A","C","G","T"), each=4), st, rep(c("A","C","G","T"), times=4))
  }))

  cosmic_plots <- list()

  ## ---- build ONE plot per COSMIC signature (exact same label order as brain) ----
  for (sig in sbs_names) {
    sig_long <- data.frame(
      Label_raw = rownames(mat_cosmic),
      Value     = mat_cosmic[, sig],
      Signature = sig,
      stringsAsFactors = FALSE
    )

    sig_long$Left    <- sub("^(.)\\[.*$", "\\1", sig_long$Label_raw)
    sig_long$Right   <- sub("^.*\\](.)$", "\\1", sig_long$Label_raw)
    sig_long$SubType <- sub("^.*\\[([ACGT]>[ACGT])\\].*$", "\\1", sig_long$Label_raw)
    sig_long$Context <- paste0(sig_long$Left, sig_long$Right)
    sig_long$Label   <- paste0(sig_long$Left, sig_long$SubType, sig_long$Right)

    sig_long$SubType <- factor(sig_long$SubType, levels = sub_order)
    sig_long$Context <- factor(sig_long$Context, levels = context_order)
    sig_long$Label   <- factor(sig_long$Label, levels = all_labels)

    ## identical to brain spectra layout
    p <- ggplot(sig_long, aes(x = Label, y = Value, fill = SubType)) +
      geom_col(width = 0.95, position = "identity") +
      facet_grid(. ~ SubType, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = cols, drop = FALSE) +
      theme_bw(base_size = 8) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5),
        axis.ticks.x = element_line(linewidth = 0.2),
        strip.text.x = element_text(size = 7, face = "bold"),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5)
      ) +
      ylab("Relative frequency") + xlab("") +
      ggtitle(sig)

    cosmic_plots[[sig]] <- p
  }

  ## ---- paginate like brain spectra (5 per page) ----
  n_per_page <- 5
  all_cosmic <- names(cosmic_plots)
  for (i in seq(1, length(all_cosmic), by = n_per_page)) {
    subplots <- cosmic_plots[all_cosmic[i:min(i + n_per_page - 1, length(all_cosmic))]]
    combined <- wrap_plots(subplots, ncol = 1) +
      plot_annotation(
        title = "COSMIC SBS Signatures (x-axis order identical to brain spectra)",
        theme = theme(plot.title = element_text(size = 12, face = "bold"))
      )
    print(combined)
  }


  dev.off()
  message_ok("📄 PDF generated: brains (5/page) + COSMIC signatures (5/page).")
} else {
  message_ok("⚠️ No similarity results generated (possibly no valid VCFs matched).")
}
