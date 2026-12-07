# edgeR 4.6.1 donor pseudobulk, using the ordinary analysis' filter, TMM,
# robust dispersion and robust quasi-likelihood settings on 96 input genes.
draft_edger_call <- function(input) {
    counts <- input$count
    id <- input$id
    z <- input$z
    genes <- rownames(counts)
    stopifnot(is.matrix(counts), nrow(counts) == 96L,
              length(genes) == nrow(counts), !anyDuplicated(genes),
              is.character(id), is.numeric(z), length(id) == ncol(counts),
              length(z) == length(id), !anyNA(id), all(is.finite(z)))

    donors <- unique(id)
    group <- factor(id, levels = donors)
    pb <- t(rowsum(t(counts), group, reorder = FALSE))
    dimnames(pb) <- list(genes, donors)
    donor_z <- unname(z[match(donors, id)])
    stopifnot(all(z == donor_z[as.integer(group)]))
    design <- cbind("(Intercept)" = 1, z = donor_z)
    rownames(design) <- donors
    stopifnot(qr(design)$rank == ncol(design))

    y <- edgeR::DGEList(counts = pb, group = rep("all", length(donors)),
                        samples = data.frame(donor_id = donors, row.names = donors),
                        genes = data.frame(gene_id = genes), remove.zeros = FALSE)
    keep <- edgeR::filterByExpr(y, design = design, min.count = 10,
                                min.total.count = 15, large.n = 10, min.prop = 0.7)
    stopifnot(is.logical(keep), length(keep) == nrow(pb), !anyNA(keep))
    result <- list(genes = genes, retained = genes[keep], n_retained = sum(keep),
                   test = NULL)
    if (!any(keep)) return(result)

    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- edgeR::calcNormFactors(y, method = "TMM", logratioTrim = 0.3,
                                sumTrim = 0.05, doWeighting = TRUE,
                                Acutoff = -1e10, p = 0.75)
    y <- edgeR::estimateDisp(y, design = design, prior.df = NULL,
                             trend.method = "locfit", tagwise = TRUE,
                             min.row.sum = 5, grid.length = 21, grid.range = c(-10, 10),
                             robust = TRUE, winsor.tail.p = c(0.05, 0.1), tol = 1e-6)
    fit <- edgeR::glmQLFit(y, design = design, abundance.trend = TRUE,
                           robust = TRUE, winsor.tail.p = c(0.05, 0.1),
                           legacy = FALSE, keep.unit.mat = FALSE, prior.count = 0.125)
    result$test <- edgeR::glmQLFTest(fit, coef = match("z", colnames(design)),
                                     poisson.bound = TRUE)
    result
}

# The caller can request the full 96-gene result or a particular workload's
# target genes after the clock stops. Filtered genes retain missing p-values.
draft_edger_results <- function(fit, genes = fit$genes) {
    stopifnot(is.character(genes), all(genes %in% fit$genes), !anyDuplicated(genes))
    p <- rep(NA_real_, length(genes))
    if (!is.null(fit$test)) {
        tab <- fit$test$table
        stopifnot("PValue" %in% names(tab), setequal(rownames(tab), fit$retained))
        p <- tab$PValue[match(genes, rownames(tab))]
    }
    data.frame(gene = genes, coefficient = "z", p_value = p,
               available = is.finite(p) & p >= 0 & p <= 1)
}
