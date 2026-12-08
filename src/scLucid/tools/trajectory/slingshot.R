# Invoked only by the explicit Python bridge. Inputs use neutral identifiers.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
parameters_path <- normalizePath(args[1], mustWork = TRUE)
run_dir <- dirname(parameters_path)
suppressPackageStartupMessages(library(slingshot))
suppressPackageStartupMessages(library(jsonlite))
parameters <- read_json(parameters_path, simplifyVector = TRUE)
embedding <- read.csv(file.path(run_dir, "inputs", "embedding.csv"), check.names = FALSE, stringsAsFactors = FALSE)
metadata <- read.csv(file.path(run_dir, "inputs", "metadata.csv"), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(embedding$cell_id, metadata$cell_id), !anyDuplicated(embedding$cell_id))
coordinates <- as.matrix(embedding[, -1, drop = FALSE])
rownames(coordinates) <- embedding$cell_id
labels <- metadata$cluster
names(labels) <- metadata$cell_id
ends <- unlist(parameters$native_end_clusters, use.names = FALSE)
stopifnot(parameters$native_start_cluster %in% labels, all(ends %in% labels))
set.seed(parameters$random_state)
fit <- do.call(slingshot::slingshot, c(list(data = coordinates, clusterLabels = labels,
    start.clus = parameters$native_start_cluster, end.clus = ends, reducedDim = NULL,
    times = NULL), parameters$config))
native <- file.path(run_dir, "native")
saveRDS(fit, file.path(native, "slingshot_fit.rds"))
pseudotime <- slingPseudotime(fit, na = TRUE)
unmasked <- slingPseudotime(fit, na = FALSE)
weights <- slingCurveWeights(fit, as.probs = FALSE)
paths <- slingLineages(fit)
curves <- slingCurves(fit)
stopifnot(identical(rownames(pseudotime), embedding$cell_id),
    identical(dimnames(pseudotime), dimnames(weights)))
long <- do.call(rbind, lapply(seq_len(ncol(pseudotime)), function(j) data.frame(
    cell_id = embedding$cell_id, lineage = colnames(pseudotime)[j],
    pseudotime = pseudotime[, j], curve_weight = weights[, j],
    native_membership = weights[, j] > 0, pseudotime_defined = is.finite(pseudotime[, j]),
    cluster_path_membership = labels %in% paths[[j]],
    raw_projection_pseudotime = unmasked[, j], projection_distance = curves[[j]]$dist_ind,
    row.names = NULL)))
path_table <- do.call(rbind, lapply(seq_along(paths), function(j) data.frame(
    lineage = names(paths)[j], position = seq_along(paths[[j]]), cluster = paths[[j]])))
geometry <- do.call(rbind, lapply(seq_along(curves), function(j) data.frame(
    lineage = names(curves)[j], curve_order = seq_along(curves[[j]]$ord),
    stored_point_index = curves[[j]]$ord, curves[[j]]$s[curves[[j]]$ord, , drop = FALSE],
    row.names = NULL)))
mst <- igraph::as_data_frame(slingMST(fit), what = "edges")
edges <- data.frame(source_cluster = mst$from, target_cluster = mst$to, distance = mst$weight)
for (name in c("cell_lineage", "lineage_paths", "curve_geometry", "mst_edges")) {
    object <- switch(name, cell_lineage = long, lineage_paths = path_table,
        curve_geometry = geometry, mst_edges = edges)
    write.csv(object, file.path(native, paste0(name, ".csv")), row.names = FALSE, na = "NA")
}
native_params <- slingParams(fit)
write_json(list(actual_start_clusters = I(unname(unique(vapply(paths, function(x) x[1], "")))),
    actual_end_clusters = I(unname(unique(vapply(paths, function(x) tail(x, 1), "")))),
    all_starts_explicit = all(native_params$start.given), native_parameters = native_params,
    convergence_status = "not_exposed_by_backend"), file.path(native, "audit.json"),
    auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = 16)
