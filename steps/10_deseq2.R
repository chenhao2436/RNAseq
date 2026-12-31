library(DESeq2)
source("steps/common.R")
x <- readRDS("work/expression.rds")
meta <- x$meta
# 显式给定对照亲本，避免按字母顺序颠倒方向。
control <- commandArgs(TRUE)
stopifnot(length(control) == 1, control %in% meta$parent)
test <- setdiff(unique(meta$parent), control)
dds <- DESeq(DESeqDataSetFromMatrix(x$counts, meta, design=~group))
saveRDS(dds, file.path(out, "dds.rds"))
for (s in unique(meta$stage)) {
    contrast <- c("group", paste(test,s,sep="_"), paste(control,s,sep="_"))
    res <- as.data.frame(results(dds, contrast=contrast, alpha=0.05))
    res$call <- with(res, ifelse(is.na(padj), "NA",
                         ifelse(padj < 0.05 & abs(log2FoldChange) >= 1,
                                ifelse(log2FoldChange > 0, "up", "down"), "NS")))
    prefix <- paste(s, test, "vs", control, sep="_")
    print(prefix)
    print(table(res$call))
    res <- data.frame(gene=rownames(res), res)
    save_tab(res, paste0(prefix, "_all.tsv"))
    save_tab(res[res$call %in% c("up","down"), ], paste0(prefix, "_DEG.tsv"))
}
saveRDS(control, "work/control.rds")
capture.output(sessionInfo(), file=file.path(out, "sessionInfo.txt"))
