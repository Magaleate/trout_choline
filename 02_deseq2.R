# Differential expression: offspring of Low choline mothers vs Medium (control).
#
# Needs samples.csv (made by hand) in this folder, one line per sample:
#   Run,diet
#   SRR26059130,Low
#   SRR26059131,Medium
#   ...
#
# Writes to results/:
#   gene_counts.csv           gene x sample count matrix (txi$counts) that DESeq2 tests
#   PCA_diet.pdf              PCA of all samples, colored by diet
#   DE_Low_vs_Medium.csv      every gene: fold change (raw + shrunk), p-value, padj (the main result)
#   MA_Low_vs_Medium.pdf      quick MA plot (03_plot_DE.R makes labeled MA + volcano plots)
#   dds.rds                   saved DESeq2 object (pca_explore.R)
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ashr)        # for lfcShrink(type = "ashr")
  library(ggplot2)
})


dir.create("results", showWarnings = FALSE)

# ---- sample table (hand-made) ----
samples <- read.csv("samples.csv", strip.white = TRUE)
samples$diet <- sub(" Choline", "", samples$diet)     # "Low Choline" -> "Low" if typed that way

# optional family info (samples_extra.csv with columns Run,family)
if (file.exists("samples_extra.csv")) {
  extra <- read.csv("samples_extra.csv")
  samples <- merge(samples, extra, by = "Run")
  samples$family <- factor(samples$family)
}

samples$diet <- relevel(factor(samples$diet), ref = "Medium")
rownames(samples) <- samples$Run

#---- find the kallisto output for each sample ----
# run_sratools.slurm ran kallisto quant on each sample and wrote quant/<SRR>/abundance.tsv.
# For every transcript, abundance.tsv has est_counts (estimated number of reads) and tpm.
# keep only samples kallisto finished
files <- file.path("quant", samples$Run, "abundance.tsv")
names(files) <- samples$Run
done <- file.exists(files)
if (any(!done)) message("Missing quant for: ", paste(samples$Run[!done], collapse = ", "))
samples <- samples[done, ]
files   <- files[done]
samples$diet <- droplevels(samples$diet)
print(table(samples$diet))

# ---- import and collapse transcripts -> genes ----
# tximport reads every abundance.tsv and adds transcripts up into genes (tx2gene.tsv).
# txi is the gene x sample matrix that DESeq2 uses to find the DE genes:
#   txi$counts     estimated read counts per gene   <- what DESeq2 tests
#   txi$abundance  TPM per gene (already normalized; for looking only, not used by DESeq2)
#   txi$length     average transcript length per gene (DESeq2 uses it to correct counts)
tx2gene <- read.delim("ref/tx2gene.tsv", header = FALSE,
                      col.names = c("tx", "gene", "symbol"))
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene[, 1:2])
message("txi$counts: ", nrow(txi$counts), " genes x ", ncol(txi$counts), " samples")
write.csv(txi$counts, "results/gene_counts.csv")        # the matrix DESeq2 starts from

# ---- design ----
design <- if ("family" %in% names(samples)) ~ family + diet else ~ diet
message("Design: ", deparse(design))

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = design)   # txi -> DESeq2
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]          # drop very low-count genes
dds <- DESeq(dds)

# ---- PCA (look at this before trusting any DE result) ----
vsd <- vst(dds, blind = TRUE)
pc  <- plotPCA(vsd, intgroup = "diet", returnData = TRUE)
pv  <- round(100 * attr(pc, "percentVar"))
p <- ggplot(pc, aes(PC1, PC2, color = diet, label = name)) +
  geom_point(size = 3) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
  theme_bw()
ggsave("results/PCA_diet.pdf", p, width = 6, height = 5)

# ---- contrasts vs Medium ----
symbols <- unique(tx2gene[, c("gene", "symbol")])
lfc_cut <- 1          # DEG = padj < 0.05 AND |shrunk log2 fold change| >= 1 (2-fold)

save_res <- function(level) {
  res <- results(dds, contrast = c("diet", level, "Medium"), alpha = 0.05)

  # LFC shrinkage: pulls noisy fold changes (mostly low-count genes) toward 0.
  # Does not remove genes and does not change pvalue / padj; used for plots and ranking.
  shr <- lfcShrink(dds, contrast = c("diet", level, "Medium"), res = res,
                   type = "ashr", quiet = TRUE)

  df  <- as.data.frame(res)
  df$log2FoldChange_shrunk <- shr$log2FoldChange
  df$gene <- rownames(df)
  df <- merge(df, symbols, by = "gene", all.x = TRUE)
  df <- df[order(df$padj), ]
  out <- paste0("results/DE_", level, "_vs_Medium.csv")
  write.csv(df, out, row.names = FALSE)
  pdf(paste0("results/MA_", level, "_vs_Medium.pdf")); plotMA(res, ylim = c(-4, 4)); dev.off()
  cat(level, "vs Medium:", sum(df$padj < 0.05, na.rm = TRUE), "genes with padj < 0.05;",
      sum(df$padj < 0.05 & abs(df$log2FoldChange_shrunk) >= lfc_cut, na.rm = TRUE),
      "also with |shrunk log2FC| >=", lfc_cut, "->", out, "\n")
}
for (lvl in setdiff(levels(samples$diet), "Medium")) save_res(lvl)

saveRDS(dds, "results/dds.rds")     # reload later with readRDS() to explore
