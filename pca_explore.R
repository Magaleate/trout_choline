# Explore the PCA interactively.
# Run this a few lines at a time (Jupyter R notebook, RStudio, or `R` in the terminal),
# change things, rerun. Nothing here changes your results files.

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})
setwd("~/trout_choline")

# ---- 1. load the saved DESeq2 object and transform counts ----
dds <- readRDS("results/dds.rds")
vsd <- vst(dds, blind = TRUE)          # variance-stabilized counts, good for PCA
mat <- assay(vsd)                       # genes x samples


# ---- 2. sample info table (add anything you want to color by here) ----
info <- as.data.frame(colData(dds))
info$Run <- rownames(info)

# mapping rate from kallisto, to see if quality drives PC1
info$map_rate <- sapply(info$Run, function(r) {
  l <- grep("p_pseudoaligned", readLines(file.path("quant", r, "run_info.json")), value = TRUE)
  as.numeric(gsub("[^0-9.]", "", l))
})
print(info[, c("Run", "diet", "map_rate")])


# ---- 3. run the PCA yourself (so you can see any PC, not just 1 and 2) ----
ntop <- 500                             # try 500, 1000, 5000, or nrow(mat) for all genes
vars <- apply(mat, 1, var)
top  <- order(vars, decreasing = TRUE)[1:ntop]
pca  <- prcomp(t(mat[top, ]))

pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
df  <- cbind(info, as.data.frame(pca$x))

# scree plot: how much variation each PC explains
barplot(pct[1:8], names.arg = paste0("PC", 1:8), ylab = "% variance")


# ---- 4. plot: change x, y, and color to explore ----
x_pc <- "PC1"; y_pc <- "PC2"            # try "PC2","PC3" or "PC1","PC3"
color_by <- "diet"                      # try "map_rate"

ggplot(df, aes(.data[[x_pc]], .data[[y_pc]], color = .data[[color_by]], label = Run)) +
  geom_point(size = 3) +
  geom_text(size = 2.5, vjust = -1, show.legend = FALSE) +
  labs(x = paste0(x_pc, " (", pct[as.numeric(sub("PC", "", x_pc))], "%)"),
       y = paste0(y_pc, " (", pct[as.numeric(sub("PC", "", y_pc))], "%)")) +
  theme_bw()

# save the current plot if you like it:
# ggsave("results/PCA_custom.pdf", width = 6, height = 5)


# ---- 5. which samples sit where on PC1 ----
print(df[order(df$PC1), c("Run", "diet", "map_rate", "PC1", "PC2", "PC3")])


# ---- 6. which genes drive PC1 (the 3-vs-7 split) ----
tx2gene <- read.delim("ref/tx2gene.tsv", header = FALSE,
                      col.names = c("tx", "gene", "symbol"))
symbols <- unique(tx2gene[, c("gene", "symbol")])

load1 <- pca$rotation[, "PC1"]
drivers <- data.frame(gene = names(load1), loading = load1)
drivers <- merge(drivers, symbols, by = "gene", all.x = TRUE)
drivers <- drivers[order(-abs(drivers$loading)), ]
head(drivers, 20)
# positive loading = higher in samples on the right of PC1, negative = higher on the left


# ---- 7. how similar is each sample to every other one ----
d <- as.matrix(dist(t(mat[top, ])))
heatmap(d, symm = TRUE, margins = c(8, 8))
# samples that cluster together in the tree are most alike
