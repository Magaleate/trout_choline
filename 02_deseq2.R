# Differential expression: offspring of Low choline mothers vs Medium (control).
#
# Needs samples.csv (made by hand) in this folder, one line per sample:
#   Run,diet
#   SRR26059130,Low
#   SRR26059131,Medium
#   ...
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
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
tx2gene <- read.delim("ref/tx2gene.tsv", header = FALSE,
                      col.names = c("tx", "gene", "symbol"))
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene[, 1:2])

# ---- design ----
design <- if ("family" %in% names(samples)) ~ family + diet else ~ diet
message("Design: ", deparse(design))

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = design)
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

save_res <- function(level) {
  res <- results(dds, contrast = c("diet", level, "Medium"), alpha = 0.05)
  df  <- as.data.frame(res)
  df$gene <- rownames(df)
  df <- merge(df, symbols, by = "gene", all.x = TRUE)
  df <- df[order(df$padj), ]
  out <- paste0("results/DE_", level, "_vs_Medium.csv")
  write.csv(df, out, row.names = FALSE)
  pdf(paste0("results/MA_", level, "_vs_Medium.pdf")); plotMA(res, ylim = c(-4, 4)); dev.off()
  cat(level, "vs Medium:", sum(df$padj < 0.05, na.rm = TRUE), "genes with padj < 0.05 ->", out, "\n")
}
for (lvl in setdiff(levels(samples$diet), "Medium")) save_res(lvl)

saveRDS(dds, "results/dds.rds")     # reload later with readRDS() to explore
