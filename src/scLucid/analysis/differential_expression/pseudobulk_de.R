# Numeric genes x specimens and specimens x coefficients, aligned by the caller.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L, args[2L] %in% c("BH", "bonferroni"))
method <- args[1L]
adjustment <- args[2L]
suppressPackageStartupMessages(library(edgeR))

read_numeric <- function(path) {
  as.matrix(read.table(path, sep="\t", header=FALSE, colClasses="numeric"))
}
counts <- read_numeric("counts.tsv")
design <- read_numeric("design.tsv")
stopifnot(ncol(counts) == nrow(design), all(is.finite(design)),
          all(colSums(counts) > 0), all(rowSums(counts) > 0))
if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) {
  stop("Rank deficient pseudobulk design or no residual degrees of freedom")
}
rownames(counts) <- as.character(seq_len(nrow(counts)))
coef <- ncol(design)  # final column is the indicator for condition2
y <- suppressMessages(edgeR::calcNormFactors(edgeR::DGEList(counts=counts)))
if (method == "edger_qlf") {
  y <- edgeR::estimateDisp(y, design=design)
  fit <- edgeR::glmQLFit(y, design=design)
  tab <- edgeR::glmQLFTest(fit, coef=coef)$table
  statistic <- tab$F
  p <- tab$PValue
  q <- p.adjust(p, method=adjustment)
} else if (method == "limma_voom") {
  v <- limma::voom(y, design=design, plot=FALSE)
  fit <- limma::eBayes(limma::lmFit(v, design=design))
  tab <- limma::topTable(fit, coef=coef, number=Inf, sort.by="none", adjust.method=adjustment)
  statistic <- tab$t
  p <- tab$P.Value
  q <- tab$adj.P.Val
} else {
  stop("Unknown pseudobulk method")
}
stopifnot(identical(rownames(tab), rownames(counts)))
result <- data.frame(row_id=rownames(tab), logfoldchanges=tab$logFC, scores=statistic,
                     pvals=p, pvals_adj=q)
write.table(result, "results.tsv", sep="\t", quote=FALSE, row.names=FALSE, na="NA")
