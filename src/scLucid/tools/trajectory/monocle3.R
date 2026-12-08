#!/usr/bin/env Rscript
# Actual R Monocle3; receives only a JSON parameter-file path from the runtime.
suppressPackageStartupMessages({
  library(monocle3)
  library(Matrix)
  library(SingleCellExperiment)
  library(igraph)
})
argv <- commandArgs(trailingOnly=TRUE)
stopifnot(length(argv) == 1L)
parameter_path <- normalizePath(argv[[1]], mustWork=TRUE)
run_dir <- dirname(parameter_path)
native <- file.path(run_dir,'native')
p <- jsonlite::fromJSON(parameter_path, simplifyVector=TRUE)
cfg <- p$config
stopifnot('seed' %in% names(formals(uwot::umap)))
detected_internal_seed <- function(name) {
  source <- paste(deparse(getFromNamespace(name,'monocle3')),collapse='\n')
  if (grepl('set.seed(2016)',source,fixed=TRUE)) 2016L else NULL
}
write_csv <- function(value,name) write.csv(value,file.path(native,name),row.names=FALSE,na='NA')
write_json <- function(value,name) jsonlite::write_json(value,file.path(native,name),auto_unbox=TRUE,pretty=TRUE,digits=17,null='null',na='null')
read_map <- function(name) read.delim(file.path(run_dir,'inputs',name),stringsAsFactors=FALSE,
  check.names=FALSE,na.strings=character(),row.names=NULL,quote='"',comment.char='')
cells <- read_map('cells.tsv')
genes <- read_map('genes.tsv')
cell_ids <- cells$backend_cell_id
gene_ids <- genes$backend_gene_id
stopifnot(length(cell_ids)>2L,length(gene_ids)>2L,!anyNA(cell_ids),!anyNA(gene_ids),
  !anyDuplicated(cell_ids),!anyDuplicated(gene_ids),all(grepl('^c[0-9]+$',cell_ids)),
  all(grepl('^g[0-9]+$',gene_ids)),all(p$backend_root_cells %in% cell_ids))
expression <- as(Matrix::readMM(file.path(run_dir,'inputs/matrix.mtx')),'CsparseMatrix')
stopifnot(identical(dim(expression),c(length(gene_ids),length(cell_ids))),
  all(is.finite(expression@x)),all(expression@x>=0),all(colSums(expression)>0))
dimnames(expression) <- list(gene_ids,cell_ids)
original_expression <- expression
cell_metadata <- data.frame(sample=cells$sample,unit=cells$unit,row.names=cell_ids)
gene_metadata <- data.frame(gene_short_name=gene_ids,row.names=gene_ids)
warnings_seen <- character()
elapsed <- list()
stage <- function(name,fun) {
  began <- proc.time()[['elapsed']]
  result <- withCallingHandlers(fun(),warning=function(w) {
    warnings_seen <<- c(warnings_seen,paste(name,conditionMessage(w),sep=': '))
    invokeRestart('muffleWarning')
  })
  elapsed[[name]] <<- unname(proc.time()[['elapsed']]-began)
  result
}
RNGkind('Mersenne-Twister','Inversion','Rejection')
set.seed(p$random_state)
cds <- stage('new_cell_data_set',function() new_cell_data_set(expression,
  cell_metadata=cell_metadata,gene_metadata=gene_metadata))
normalized <- getFromNamespace('normalize_expr_data','monocle3')(
  FM=counts(cds),size_factors=size_factors(cds),norm_method=cfg$norm_method,pseudo_count=cfg$pseudo_count)
# Check normalized variance without constructing a dense cells-by-genes array.
normalized_t <- as(t(normalized),'dgCMatrix')
varying <- vapply(seq_len(ncol(normalized_t)),function(j) {
  begin <- normalized_t@p[j]+1L
  end <- normalized_t@p[j+1L]
  values <- if (begin<=end) normalized_t@x[begin:end] else numeric()
  if (length(values)<nrow(normalized_t)) values <- c(values,0)
  all(is.finite(values)) && length(values)>0 && max(values)>min(values)
},logical(1))
if (!all(varying)) stop('Selected genes have zero variance after declared normalization; no genes were removed')
rm(normalized,normalized_t)
cds <- stage('preprocess_cds',function() preprocess_cds(cds,method='PCA',
  num_dim=cfg$num_dim,norm_method=cfg$norm_method,pseudo_count=cfg$pseudo_count,scaling=cfg$scaling))
stopifnot(identical(rownames(cds@reduce_dim_aux[['PCA']][['model']][['svd_v']]),gene_ids),
  ncol(reducedDims(cds)$PCA)==cfg$num_dim,all(is.finite(reducedDims(cds)$PCA)))
cds <- stage('reduce_dimension',function() reduce_dimension(cds,
  reduction_method='UMAP',preprocess_method='PCA',max_components=2L,
  umap.metric=cfg$umap_metric,umap.min_dist=cfg$umap_min_dist,
  umap.n_neighbors=cfg$umap_n_neighbors,umap.fast_sgd=FALSE,umap.nn_method='annoy',
  cores=1L,n_sgd_threads=1L,n_epochs=cfg$umap_n_epochs,seed=p$random_state))
cds <- stage('cluster_cells',function() cluster_cells(cds,reduction_method='UMAP',
  k=cfg$cluster_k,cluster_method=cfg$cluster_method,num_iter=cfg$cluster_num_iter,
  partition_qval=cfg$partition_qval,weight=cfg$cluster_weight,
  resolution=cfg$cluster_resolution,random_seed=p$random_state))
partition <- monocle3::partitions(cds)[cell_ids]
graph_partition <- if (cfg$use_partition) partition else setNames(rep('all',length(cell_ids)),cell_ids)
partition_sizes <- table(graph_partition)
if (any(partition_sizes<=max(cfg$ncenter,cfg$graph_nn_k))) {
  stop('A graph partition has too few cells for declared ncenter/graph_nn_k; no native parameter capping is allowed')
}
control <- list(ncenter=cfg$ncenter,nn.k=cfg$graph_nn_k,prune_graph=cfg$prune_graph,
  minimal_branch_len=cfg$minimal_branch_len,nn.cores=1L,maxiter=cfg$graph_maxiter,
  eps=cfg$graph_eps,L1.gamma=cfg$L1_gamma,L1.sigma=cfg$L1_sigma,scale=cfg$graph_scale,
  euclidean_distance_ratio=cfg$euclidean_distance_ratio,
  geodesic_distance_ratio=cfg$geodesic_distance_ratio,
  orthogonal_proj_tip=cfg$orthogonal_proj_tip)
set.seed(p$random_state)
cds <- stage('learn_graph',function() learn_graph(cds,use_partition=cfg$use_partition,
  close_loop=cfg$close_loop,learn_graph_control=control))
cds <- stage('order_cells',function() order_cells(cds,root_cells=p$backend_root_cells))
stopifnot(identical(colnames(cds),cell_ids),identical(rownames(cds),gene_ids),
  isTRUE(all.equal(counts(cds),original_expression)))
umap <- reducedDims(cds)$UMAP[cell_ids,,drop=FALSE]
aux <- cds@principal_graph_aux[['UMAP']]
graph <- principal_graph(cds)[['UMAP']]
positions <- aux$dp_mst
closest <- aux$pr_graph_cell_proj_closest_vertex[cell_ids,,drop=FALSE]
closest_nodes <- colnames(positions)[as.integer(closest[,1])]
pt <- pseudotime(cds)[cell_ids]
stopifnot(!anyNA(closest_nodes),!anyNA(pt),all(pt>=0),all(is.finite(umap)),
  setequal(colnames(positions),V(graph)$name))
write_csv(data.frame(cell_id=cell_ids,dim1=umap[,1],dim2=umap[,2],
  cluster=as.character(monocle3::clusters(cds)[cell_ids]),partition=as.character(partition),
  pseudotime=as.numeric(pt),closest_principal_node=closest_nodes),'cells.csv')
write_csv(data.frame(node_id=colnames(positions),dim1=as.numeric(positions[1,]),
  dim2=as.numeric(positions[2,])),'nodes.csv')
edges <- as_data_frame(graph,what='edges')
names(edges)[1:2] <- c('source','target')
edges$native_weight <- if ('weight' %in% names(edges)) edges$weight else 1
edges$euclidean_length <- sqrt(colSums((positions[,edges$source,drop=FALSE]-positions[,edges$target,drop=FALSE])^2))
write_csv(edges[,c('source','target','native_weight','euclidean_length')],'edges.csv')
cell_graph <- aux$pr_graph_cell_proj_tree
projected <- as_data_frame(cell_graph,what='edges')
names(projected)[1:2] <- c('source','target')
write_csv(projected[,c('source','target','weight')],'projected_edges.csv')
anchor_cells <- cell_ids[getFromNamespace('find_nearest_vertex','monocle3')(
  positions[,aux$root_pr_nodes,drop=FALSE],t(umap))]
native_distances <- distances(cell_graph,v=anchor_cells,to=cell_ids)
stopifnot(isTRUE(all.equal(unname(apply(native_distances,2,min)),unname(as.numeric(pt)))))
write_json(list(requested_root_cells=as.list(p$backend_root_cells),
  root_principal_nodes=as.list(aux$root_pr_nodes),effective_root_anchor_cells=as.list(anchor_cells)), 'roots.json')
stage('save_monocle_objects',function() save_monocle_objects(cds,
  directory_path=file.path(native,'native_archive'),hdf5_assays=FALSE,
  comment='scLucid descriptive trajectory; scientific validation NOT_EVALUATED',
  verbose=FALSE,archive_control=list(archive_type='none')))
restored <- stage('load_monocle_objects',function() load_monocle_objects(file.path(native,'native_archive')))
stopifnot(identical(colnames(restored),cell_ids),identical(rownames(restored),gene_ids),
  isTRUE(all.equal(pseudotime(restored),pseudotime(cds))),
  isTRUE(all.equal(reducedDims(restored)$UMAP,umap)),
  isTRUE(all.equal(counts(restored),original_expression)))
writeLines(capture.output(sessionInfo()),file.path(native,'sessionInfo.txt'))
write_json(list(method='R_monocle3',backend_version=as.character(packageVersion('monocle3')),
  config=cfg,random_state=p$random_state,n_cells=length(cell_ids),n_genes=length(gene_ids),
  n_finite_pseudotime=sum(is.finite(pt)),n_unreachable=sum(is.infinite(pt)),
  n_clusters=length(unique(monocle3::clusters(cds))),n_partitions=length(unique(partition)),
  graph_components=components(graph)$no,n_principal_nodes=vcount(graph),n_principal_edges=ecount(graph),
  effective_graph_partition_sizes=as.list(partition_sizes),effective_graph_control=control,
  fixed_algorithm=list(preprocess='PCA',reduction='UMAP',max_components=2L,umap_nn_method='annoy',
    umap_fast_sgd=FALSE,cores=1L,n_sgd_threads=1L,graph_nn_cores=1L),
  rng=list(requested=p$random_state,umap_training=p$random_state,cluster=p$random_state,
    principal_graph=p$random_state,preprocess_native_internal=detected_internal_seed('preprocess_cds'),
    umap_transform_native_internal=detected_internal_seed('reduce_dimension')),
  counts_preserved=TRUE,selected_genes_preserved=TRUE,native_archive_roundtrip=TRUE,
  native_root_distance_reconstruction=TRUE,stage_elapsed_seconds=elapsed,warnings=as.list(warnings_seen),
  scientific_validation='NOT_EVALUATED'), 'audit.json')
