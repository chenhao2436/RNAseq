library(pheatmap)
source("steps/common.R")
x <- readRDS("work/expression.rds")
meta <- x$meta
control <- readRDS("work/control.rds")
test <- setdiff(unique(meta$parent), control)
family <- read_tab("work/family.tsv")
id <- family$gene
stopifnot(all(c("gene","name") %in% names(family)), length(id)>0,
          !anyDuplicated(id), !anyDuplicated(family$name))
missing <- setdiff(id, rownames(x$tpm))
if (length(missing)) stop("未匹配的基因 ID ", paste(missing,collapse=", "))
tpm <- x$tpm[id, , drop=FALSE]
groups <- unique(as.character(meta$group))
means <- do.call(cbind, lapply(groups, function(g) rowMeans(tpm[, meta$group==g, drop=FALSE])))
colnames(means) <- groups
tab <- cbind(family, tpm, means)
stages <- unique(meta$stage)
for (s in stages) {
    prefix <- paste(s, test, "vs", control, sep="_")
    res <- read_tab(file.path(out, paste0(prefix,"_all.tsv")))
    pos <- match(id, res$gene)
    stopifnot(!anyNA(pos))
    part <- res[pos, c("log2FoldChange","pvalue","padj","call")]
    names(part) <- paste(s, names(part), sep="_")
    tab <- cbind(tab, part)
}
save_tab(tab, "family.tsv")

# 丰度和差异分别绘图。问号表示校正后 P 值缺失。
rownames(means) <- family$name
pheatmap(log2(means+1), display_numbers=round(means,2), color=pal,
         cluster_rows=FALSE, cluster_cols=FALSE, filename=file.path(out,"TPM.pdf"))
effect <- as.matrix(tab[, paste0(stages,"_log2FoldChange"), drop=FALSE])
calls <- as.matrix(tab[, paste0(stages,"_call"), drop=FALSE])
dimnames(effect) <- list(family$name, stages)
marks <- ifelse(is.na(calls), "?", ifelse(calls=="NS", "", "*"))
limit <- max(1, abs(effect), na.rm=TRUE)
pheatmap(effect, color=pal, breaks=seq(-limit,limit,length.out=102),
         display_numbers=marks, cluster_rows=FALSE, cluster_cols=FALSE,
         filename=file.path(out,"log2FC.pdf"))
