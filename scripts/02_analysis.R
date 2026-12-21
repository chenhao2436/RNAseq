library(DESeq2)
library(pheatmap)
folder <- match.arg(commandArgs(TRUE)[1], c("demo", "work"))
out <- file.path("results", folder)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_tab <- function(file) read.delim(file.path(folder, file), check.names=FALSE,
                                     comment.char="#", stringsAsFactors=FALSE)
save_tab <- function(x, file) write.table(x, file.path(out, file), sep="\t",
                                        row.names=FALSE, quote=FALSE)
meta <- read_tab("samples.tsv")
family <- read_tab("family.tsv")
fc <- read_tab("counts.txt")
rownames(meta) <- meta$sample
counts_raw <- as.matrix(fc[, -(1:6)])
rownames(counts_raw) <- fc$Geneid
colnames(counts_raw) <- sub("[.]bam$", "", basename(colnames(counts_raw)))
stopifnot(!anyDuplicated(colnames(counts_raw)), setequal(colnames(counts_raw), meta$sample),
          all(family$gene %in% fc$Geneid), !anyDuplicated(family$gene),
          !anyDuplicated(family$name), all(fc$Length > 0),
          setequal(meta$parent, c("P1","P2")), all(table(meta$stage, meta$parent) >= 2))
counts_raw <- counts_raw[, meta$sample]
stopifnot(all(colSums(counts_raw) > 0))

# 1. 每个文库单独计算 TPM，再取各组均值。
meta$group <- factor(paste(meta$parent, meta$stage, sep="_"))
rpk <- counts_raw / (fc$Length / 1000)
tpm <- sweep(rpk, 2, colSums(rpk), "/") * 1e6
stopifnot(all(abs(colSums(tpm) - 1e6) < 0.01))
stages <- unique(meta$stage)
groups <- unique(as.character(meta$group))
means <- sapply(groups, function(g) rowMeans(tpm[, meta$group == g, drop=FALSE]))
id <- family$gene
summary_table <- cbind(family, tpm[id, , drop=FALSE], means[id, , drop=FALSE])

# 2. 模型使用全基因原始计数。VST 仅用于样本检查。
dds <- DESeqDataSetFromMatrix(counts_raw, meta, design=~group)
dds <- DESeq(dds)
saveRDS(dds, file.path(out, "dds.rds"))
v <- varianceStabilizingTransformation(dds, blind=FALSE)
pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
pheatmap(cor(assay(v)), color=pal, filename=file.path(out,"correlation.pdf"))
pdf(file.path(out, "PCA.pdf"))
print(plotPCA(v, intgroup="group", ntop=min(500, nrow(v))))
dev.off()

# 3. 各时期单独提取 P2 / P1，保留全基因校正后的结果。
for (s in stages) {
    contrast <- c("group", paste0("P2_",s), paste0("P1_",s))
    res <- as.data.frame(results(dds, contrast=contrast, alpha=0.05))
    res$call <- with(res, ifelse(is.na(padj), "NA",
                       ifelse(padj < 0.05 & abs(log2FoldChange) >= 1,
                              ifelse(log2FoldChange > 0, "up", "down"), "NS")))
    save_tab(data.frame(gene=rownames(res), res), paste0(s, "_all.tsv"))
    part <- res[id, c("log2FoldChange", "pvalue", "padj", "call")]
    names(part) <- paste(s, names(part), sep="_")
    summary_table <- cbind(summary_table, part)
}
save_tab(summary_table, "family.tsv")

# 4. 保留家族名单顺序。左图数字显示均值，右图显示模型效应。
mat <- means[id, , drop=FALSE]
rownames(mat) <- family$name
pheatmap(log2(mat+1), display_numbers=round(mat,2), color=pal,
         cluster_rows=FALSE, cluster_cols=FALSE, filename=file.path(out,"TPM.pdf"))
effect <- as.matrix(summary_table[, paste0(stages,"_log2FoldChange"), drop=FALSE])
calls <- as.matrix(summary_table[, paste0(stages,"_call"), drop=FALSE])
dimnames(effect) <- list(family$name, stages)
marks <- ifelse(calls=="NA", "?", ifelse(calls=="NS", "", "*"))
limit <- max(1, abs(effect), na.rm=TRUE)
pheatmap(effect, color=pal, breaks=seq(-limit,limit,length.out=102),
         display_numbers=marks, cluster_rows=FALSE, cluster_cols=FALSE,
         filename=file.path(out,"log2FC.pdf"))
capture.output(sessionInfo(), file=file.path(out, "sessionInfo.txt"))
