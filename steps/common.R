out <- "results/work"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_tab <- function(path) read.delim(path, check.names=FALSE, stringsAsFactors=FALSE,
                                      comment.char="#", quote="")
save_tab <- function(x, name) write.table(x, file.path(out, name), sep="\t",
                                         row.names=FALSE, quote=FALSE)
pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
