library(ggplot2)
library(ggrepel)
library(limma)
library(patchwork)

# 1. Read expression data and define sample groups
file_path <- "~/GSE307956_core_table_gene.txt.gz"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) file_path <- args[1]

samples <- c("N1", "N2", "N3", "M1", "M2", "M3", "H1", "H2", "H3")
group <- factor(rep(c("Normal", "Middle", "High"), each = 3),
                levels = c("Normal", "Middle", "High"))
colors <- c(Normal = "#6BA8D7", Middle = "#F8D98B", High = "#E47469")

df <- read.delim(file_path, check.names = FALSE, quote = "", comment.char = "",
                 na.strings = c("", "NA", "-", "NO_INFO"))
tpm <- as.matrix(df[, paste0("tpm_", samples)])
stopifnot(is.numeric(tpm), all(tpm >= 0, na.rm = TRUE))
colnames(tpm) <- samples
keep <- complete.cases(tpm) & !is.na(df$gene_id)
expr <- log2(tpm[keep, , drop = FALSE] + 1)
rownames(expr) <- df$gene_id[keep]
stopifnot(!anyDuplicated(rownames(expr)), all(is.finite(expr)))
fbn1 <- which(df$gene_symbol[keep] == "FBN1")
stopifnot(length(fbn1) == 1)

# 2. PCA of the 500 most variable genes
gene_var <- apply(expr, 1, var)
variable <- which(gene_var > 0)
top500 <- head(variable[order(gene_var[variable], decreasing = TRUE)], 500)
pc <- prcomp(t(expr[top500, ]), center = TRUE, scale. = FALSE)
percent_var <- 100 * pc$sdev^2 / sum(pc$sdev^2)

pca_data <- data.frame(sample = samples, group = group, pc$x[, 1:2])
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = group, label = sample)) +
  geom_point(size = 3.5) +
  geom_text_repel(seed = 42, size = 3, show.legend = FALSE) +
  scale_color_manual(values = colors) +
  labs(x = sprintf("PC1 (%.1f%% variance)", percent_var[1]),
       y = sprintf("PC2 (%.1f%% variance)", percent_var[2])) +
  theme_classic(base_size = 12) +
  theme(legend.title = element_blank(), legend.position = "bottom")
p_pca
# ============================================================
# 3. Differential expression analysis
# ============================================================
design <- model.matrix(~ group)
fit <- lmFit(expr, design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
res_middle <- topTable(fit,coef = "groupMiddle",number = Inf,adjust.method = "BH",sort.by = "P")
res_high <- topTable(fit,coef = "groupHigh",number = Inf,adjust.method = "BH",sort.by = "P")

# Extract FBN1
fbn1_id <- rownames(expr)[fbn1]
stopifnot(fbn1_id %in% rownames(res_middle),fbn1_id %in% rownames(res_high))
stat_df <- data.frame(
  group = c("Middle", "High"),
  difference = c(res_middle[fbn1_id, "logFC"],res_high[fbn1_id, "logFC"]),
  P = c(res_middle[fbn1_id, "P.Value"],res_high[fbn1_id, "P.Value"]),
  padj = c(res_middle[fbn1_id, "adj.P.Val"],res_high[fbn1_id, "adj.P.Val"]))

# 4. FBN1 expression and limma-derived adjusted P values
plot_df <- data.frame(sample = samples, group = group, expression = as.numeric(expr[fbn1, ]))
stat_df$x_end <- c(2, 3)
stat_df$y <- max(plot_df$expression) + c(0.30, 0.75)
stat_df$label <- sprintf("adjusted P = %.3g", stat_df$padj)

p_fbn1 <- ggplot(plot_df, aes(group, expression, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.5) +
  geom_point(position = position_jitter(width = 0.07, height = 0, seed = 42), size = 2.5) +
  geom_segment(data = stat_df, aes(x = 1, xend = x_end, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = stat_df, aes(x = (1 + x_end) / 2, y = y + 0.10, label = label),
            inherit.aes = FALSE, size = 3.2) +
  scale_fill_manual(values = colors) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.15))) +
  labs(x = NULL, y = "FBN1 expression [log2(TPM + 1)]") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
p_pca+p_fbn1
