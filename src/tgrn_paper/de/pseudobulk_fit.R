# One limma-voom fit over a pseudobulk matrix, then one contrast for each cell identity.
#
# Vendored from tgrn_de.pseudobulk_fit (see src/tgrn_paper/NOTICE). That fitter is the fitter of
# sclab.tools.differential_expression.pseudobulk_limma (sclab 0.4.2) with eBayes called only once,
# after contrasts.fit. The data now comes from files and not through rpy2.
#
# Usage: Rscript pseudobulk_fit.R <dir>
#
# <dir> contains:
#   genes.txt     one gene ID on each line
#   obs.tsv       one row for each pseudo-replicate: sample, group, identity, replica
#   counts.bin    the counts, genes x samples, column-major, little-endian float64
#   spec.tsv      key, value: identity ("None" or the key), condition, reference, group_levels
#   cids.txt      the cell identities, one on each line (one empty line for "None")
# The script writes into <dir>:
#   diag.tsv      key, value
#   tt_<i>.genes  the genes of contrast i in topTable order
#   tt_<i>.bin    the columns TT_COLUMNS of contrast i, column-major, little-endian float64

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
path <- function(name) file.path(dir, name)

genes <- readLines(path("genes.txt"))
obs <- read.delim(path("obs.tsv"), colClasses = "character", na.strings = character(0))
spec <- read.delim(path("spec.tsv"), colClasses = "character", header = FALSE, na.strings = character(0))
spec <- setNames(spec[[2]], spec[[1]])
cids <- readLines(path("cids.txt"))
con <- file(path("counts.bin"), "rb")
x <- readBin(con, "double", n = length(genes) * nrow(obs), size = 8, endian = "little")
close(con)
counts <- matrix(x, nrow = length(genes), dimnames = list(genes, obs$sample))

# The group factor. Without an identity key, the levels keep the order of the pandas categories,
# as the anndata2ri conversion of the original gave. With an identity key, factor() sorts them.
if (spec[["identity"]] == "None") {
    group <- factor(obs$group, levels = strsplit(spec[["group_levels"]], ",", fixed = TRUE)[[1]])
} else {
    group <- paste0(obs$group, "_", obs$identity)
}
group <- factor(group)
replica <- factor(obs$replica)
stopifnot(nlevels(replica) > 1)

design <- model.matrix(~ 0 + group + replica)
colnames(design) <- make.names(colnames(design))

y <- DGEList(counts, group = group)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

v <- voom(y, design = design)
fit <- lmFit(v, design)

ne <- limma::nonEstimable(design)
if (!is.null(ne)) stop("design has non-estimable coefficients: ", paste(ne, collapse = ","))

diag <- c(
    n_obs = nrow(design),
    design_rank = qr(design)$rank,
    genes_kept = nrow(y),
    df_residual = paste(sprintf("%.17g", unique(fit$df.residual)), collapse = ",")
)
write.table(data.frame(names(diag), unname(diag)), path("diag.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

TT_COLUMNS <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B",
                "df_residual_fit", "df_prior_fit", "df_total_fit")
cnd <- spec[["condition"]]
ref <- spec[["reference"]]
for (i in seq_along(cids)) {
    cid <- cids[[i]]
    a <- sub("_$", "", paste0("group", cnd, "_", cid))
    b <- sub("_$", "", paste0("group", ref, "_", cid))
    myContrast <- limma::makeContrasts(contrasts = paste0(a, "-", b), levels = v$design)
    fit2 <- limma::contrasts.fit(fit, myContrast)
    fit2 <- limma::eBayes(fit2)
    tt <- limma::topTable(fit2, n = Inf)
    ebdf <- data.frame(
        df_residual_fit = rep_len(as.numeric(fit2$df.residual), nrow(fit2)),
        df_prior_fit = rep_len(as.numeric(fit2$df.prior), nrow(fit2)),
        df_total_fit = rep_len(as.numeric(fit2$df.total), nrow(fit2)),
        row.names = rownames(fit2)
    )
    out <- cbind(tt, ebdf[rownames(tt), ])
    stopifnot(identical(colnames(out), TT_COLUMNS))
    writeLines(rownames(tt), path(sprintf("tt_%d.genes", i - 1)))
    con <- file(path(sprintf("tt_%d.bin", i - 1)), "wb")
    writeBin(as.numeric(as.matrix(out)), con, size = 8, endian = "little")
    close(con)
}
