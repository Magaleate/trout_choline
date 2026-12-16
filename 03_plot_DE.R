# Volcano and MA plots for every DE table made by 02_deseq2.R.
#
# Needs results/DE_<level>_vs_Medium.csv (made by 02_deseq2.R) in this folder.
# Uses the shrunk log2 fold change (log2FoldChange_shrunk, from lfcShrink type = "ashr").
# Writes to results/, for each table:
#   Volcano_<level>_vs_Medium.pdf      shrunk fold change (x) vs significance (y)
#   MA_labeled_<level>_vs_Medium.pdf   expression level (x) vs shrunk fold change (y)
# A gene is Up / Down only if padj < padj_cut AND |shrunk log2FC| >= lfc_cut.
# Top Up / Down genes are labeled with their name (or Ensembl ID if unnamed).
suppressPackageStartupMessages({
  library(ggplot2)
})

# ---- settings (change these if you want) ----
padj_cut <- 0.05    # significance cutoff (same as 02_deseq2.R)
lfc_cut  <- 1       # fold change cutoff: 1 = at least doubled / halved
n_label  <- 10      # how many of the top genes to label

tables <- list.files("results", pattern = "^DE_.*_vs_Medium\\.csv$", full.names = TRUE)
if (length(tables) == 0) stop("No results/DE_*_vs_Medium.csv found. Run 02_deseq2.R first.")

plot_de <- function(file) {
  level <- sub("^DE_(.*)_vs_Medium\\.csv$", "\\1", basename(file))
  df <- read.csv(file)
  if (!"log2FoldChange_shrunk" %in% names(df))
    stop(file, " has no log2FoldChange_shrunk column. Rerun 02_deseq2.R.")
  df$lfc <- df$log2FoldChange_shrunk
  df <- df[!is.na(df$lfc), ]

  # ---- call each gene Up, Down or NS ----
  df$status <- "NS"
  df$status[!is.na(df$padj) & df$padj < padj_cut & df$lfc >=  lfc_cut] <- "Up"
  df$status[!is.na(df$padj) & df$padj < padj_cut & df$lfc <= -lfc_cut] <- "Down"
  df$status <- factor(df$status, levels = c("Down", "NS", "Up"))
  cols <- c("Down" = "#1f77b4", "NS" = "grey70", "Up" = "#d62728")
  status_lab <- paste0("DEG status\n(Up = higher in ", level, ")")

  # gene label: name if it has one, otherwise Ensembl ID
  df$label <- ifelse(is.na(df$symbol) | df$symbol == "", df$gene, df$symbol)
  deg <- df[df$status != "NS", ]
  top <- head(deg[order(deg$padj), ], n_label)

  # ---- volcano plot ----
  vdf <- df[!is.na(df$padj), ]                  # DESeq2 sets padj = NA for filtered genes
  vdf$neg_log10_padj <- -log10(pmax(vdf$padj, 1e-300))
  top$neg_log10_padj <- -log10(pmax(top$padj, 1e-300))
  v <- ggplot(vdf, aes(lfc, neg_log10_padj, color = status)) +
    geom_point(alpha = 0.65, size = 1.5) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", color = "grey40") +
    geom_text(data = top, aes(label = label), color = "black", size = 2.5,
              vjust = -0.7, check_overlap = TRUE) +
    scale_color_manual(values = cols, drop = FALSE) +
    labs(title = paste("Volcano plot:", level, "vs Medium"),
         x = expression(log[2]~"fold change (shrunk)"),
         y = expression(-log[10]~"adjusted p-value"),
         color = status_lab) +
    theme_bw()
  out_v <- paste0("results/Volcano_", level, "_vs_Medium.pdf")
  ggsave(out_v, v, width = 7, height = 5)

  # ---- MA plot ----
  m <- ggplot(df, aes(baseMean, lfc, color = status)) +
    geom_point(alpha = 0.65, size = 1.5) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    geom_text(data = top, aes(label = label), color = "black", size = 2.5,
              vjust = -0.7, check_overlap = TRUE) +
    scale_x_log10() +
    scale_color_manual(values = cols, drop = FALSE) +
    labs(title = paste("MA plot:", level, "vs Medium"),
         x = "mean expression (baseMean, log scale)",
         y = expression(log[2]~"fold change (shrunk)"),
         color = status_lab) +
    theme_bw()
  out_m <- paste0("results/MA_labeled_", level, "_vs_Medium.pdf")
  ggsave(out_m, m, width = 7, height = 5)

  cat(level, "vs Medium:", sum(df$status == "Up"), "Up,", sum(df$status == "Down"),
      "Down -> ", out_v, "and", out_m, "\n")
}
for (f in tables) plot_de(f)
