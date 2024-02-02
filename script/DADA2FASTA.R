log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")

if(!require(dada2)) {
  BiocManager::install("GenomeInfoDbData", update = FALSE, ask = FALSE)
  require(dada2)
}
if (!require(readr)) {
  install.packages("readr")
  require(readr)
}
if (!require(tibble)) {
  install.packages("tibble")
  require(tibble)
}

seq_tab <- readRDS(snakemake@input[[1]])

sequences <- colnames(seq_tab)
seq_names <- paste0("ASV", 1:length(colnames(seq_tab)))
seq_names_write <- paste0("> ", seq_names)

X <- data.frame(seq_names_write, sequences)
D <- do.call(rbind, lapply(seq(nrow(X)), function(i) t(X[i, ])))
colnames(seq_tab) <- seq_names

write_tsv(as.data.frame(seq_tab) |> rownames_to_column(var = "#"),
          snakemake@output[[1]])
write.table(D,
            row.names = FALSE,
            col.names = FALSE,
            quote = FALSE,
            file = snakemake@output[[2]])