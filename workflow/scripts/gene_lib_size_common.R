## Gene-library-size helpers for repeat DE analyses

## Fit edgeR on a repeat count matrix using library-size and norm factors
run_gene_lib_repeat_de <- function(repeat_counts, gene_counts, design, test) {
  stopifnot(qr(design)$rank == ncol(design),
            identical(colnames(repeat_counts), colnames(gene_counts)))
  gene_dge <- edgeR::DGEList(counts = gene_counts)
  gene_dge <- edgeR::calcNormFactors(gene_dge, method = "TMM")
  dge <- edgeR::DGEList(counts = repeat_counts,
                        lib.size = gene_dge$samples$lib.size,
                        norm.factors = gene_dge$samples$norm.factors)
  dge <- edgeR::estimateDisp(dge, design)
  fit <- edgeR::glmQLFit(dge, design)
  qlf <- do.call(edgeR::glmQLFTest, c(list(fit), test))
  tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  tt$feature_id <- rownames(tt)
  tt[order(tt$PValue), c("feature_id","logFC","logCPM","F","PValue","FDR")]
}
