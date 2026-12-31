source("steps/common.R")
meta <- read_tab("work/samples.tsv")
fc <- read_tab("work/counts.txt")
rownames(meta) <- meta$sample
counts <- as.matrix(fc[, -(1:6)])
rownames(counts) <- fc$Geneid
colnames(counts) <- sub("[.]bam$", "", basename(colnames(counts)))
stopifnot(!anyDuplicated(colnames(counts)), setequal(colnames(counts), meta$sample),
          all(fc$Length > 0), all(counts >= 0), all(counts == round(counts)),
          all(colSums(counts) > 0), length(unique(meta$parent)) == 2,
          all(table(meta$stage, meta$parent) >= 2))
counts <- counts[, meta$sample, drop=FALSE]
meta$group <- factor(paste(meta$parent, meta$stage, sep="_"))

# 先校正外显子长度，再按文库归一化，必须使用全基因计数。
rpk <- counts / (fc$Length / 1000)
tpm <- sweep(rpk, 2, colSums(rpk), "/") * 1e6
stopifnot(all(abs(colSums(tpm) - 1e6) < 0.01))
save_tab(data.frame(gene=fc$Geneid, counts, check.names=FALSE), "raw_counts.tsv")
save_tab(data.frame(gene=fc$Geneid, tpm, check.names=FALSE), "TPM.tsv")
saveRDS(list(meta=meta, counts=counts, tpm=tpm), "work/expression.rds")
print(table(meta$parent, meta$stage))
