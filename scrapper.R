suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(DelayedArray)
  library(scrapper)
  library(BiocNeighbors)
})

# SNN graph with an optional kNN "seed".
# BiocNeighbors hard-codes the Annoy seed in C++, so the only way to perturb the
# approximate search is to change the input order. With seed_knn > 0 the cells are
# shuffled for the neighbour search only; the neighbour indices are then mapped back
# to the original cell order, so the graph (and therefore the clustering) sees the
# cells in the same order as without shuffling. seed_knn = 0 (or NULL) keeps the
# original order, i.e. the behaviour of the unmodified pipeline.
build_snn_seeded <- function(components, n_neig, seed_knn, nthreads,
                             BNPARAM = AnnoyParam()) {
  n <- ncol(components)
  if (is.null(seed_knn) || seed_knn == 0) {
    perm <- seq_len(n)
  } else {
    set.seed(seed_knn)
    perm <- sample.int(n)
  }
  knn <- findKNN(components[, perm, drop = FALSE], k = n_neig, transposed = TRUE,
                 get.index = "transposed", get.distance = FALSE,
                 num.threads = nthreads, BNPARAM = BNPARAM)
  # knn$index is k x n: column j = neighbours of cell perm[j], given as positions in perm
  idx <- matrix(perm[knn$index], nrow = nrow(knn$index))
  idx <- idx[, order(perm), drop = FALSE]  # column i = neighbours of original cell i
  buildSnnGraph(list(index = idx), num.neighbors = n_neig, num.threads = nthreads)
}

run_scrapper <- function(
  sce, n_cluster, n_comp = 50, n_neig = 15, n_hvg = 1000,
  seed_pca = 5489L, seed_knn = 0L, seed_graphclust = 42L,
  filter = c("manual", "auto"), time, clustering_info
) {
  filter <- match.arg(filter)
  nthreads <- 1
  # take the counts explicitly: assay(sce) silently returns whichever assay is first
  assay(sce, "counts") <- DelayedArray(assay(sce, "counts"))

  #### 1. find mithocondial genes  ####
  start_time <- Sys.time()
  is.mito <- grepl("^MT-", rownames(sce))
  rna.qc.metrics <- computeRnaQcMetrics(assay(sce, "counts"),
    subsets = list(mt = is.mito),
    num.threads = nthreads
  )
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Find mithocondrial genes. Time Elapsed:", time_elapsed))
  time$find_mit_gene <- time_elapsed

  # filter data ####
  start_time <- Sys.time()
  if (filter == "manual") {
    qc <- metadata(sce)$qc_thresholds
    mt_percent <- rna.qc.metrics$subsets$mt * 100
    write(paste0("mt pcts: ", paste0(round(head(mt_percent, 3), 8), collapse = ";")), stderr())
    write(paste0("cells detected: ", paste0(round(head(rna.qc.metrics$detected, 3), 8), collapse = ";")), stderr())
    write(paste0("cells sum: ", paste0(round(head(rna.qc.metrics$sum, 3), 8), collapse = ";")), stderr())
    keep <- rna.qc.metrics$detected >= qc[qc$metric == "nFeature", "min"] &
      rna.qc.metrics$detected <= qc[qc$metric == "nFeature", "max"] &
      mt_percent < qc[qc$metric == "percent.mt", "max"] &
      rna.qc.metrics$sum <= qc[qc$metric == "nCount", "max"]
  } else {
    rna.qc.thresholds <- suggestRnaQcThresholds(rna.qc.metrics)
    keep <- filterRnaQcMetrics(rna.qc.thresholds, rna.qc.metrics)
  }
  write(paste0("cells before: ", ncol(sce)), stderr())
  filtered <- sce[, keep, drop = FALSE]
  write(paste0("cells after: ", ncol(filtered)), stderr())
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Filter data. Time Elapsed:", time_elapsed))
  time$filter <- time_elapsed

  # normalization ####
  start_time <- Sys.time()
  size.factors <- centerSizeFactors(rna.qc.metrics$sum[keep])
  normalized <- normalizeCounts(assay(filtered, "counts"), size.factors)
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Normalization. Time Elapsed:", time_elapsed))
  time$normalization <- time_elapsed
  assay(filtered, "normalized") <- normalized

  # Identification of highly variable features (feature selection) ####
  start_time <- Sys.time()
  gene.var <- modelGeneVariances(
    assay(filtered, "normalized"),
    num.threads = nthreads
  )
  hvg.sce.var <- chooseHighlyVariableGenes(
    gene.var$statistics$residuals,
    top = n_hvg
  )
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Identification of highly variable features. Time Elapsed:", time_elapsed))
  time$hvg <- time_elapsed

  # PCA ####
  start_time <- Sys.time()
  pca <- runPca(
    (assay(filtered, "normalized")[hvg.sce.var, ]),
    num.threads = nthreads, number = n_comp,
    seed = seed_pca  # IRLBA start vector
  )
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("PCA. Time Elapsed:", time_elapsed))
  time$pca <- time_elapsed
  reducedDim(filtered, "PCA") <- t(pca$components)

  # t-sne ####
  start_time <- Sys.time()
  tsne.out <- runTsne(pca$components, num.threads = nthreads)
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("t-sne. Time Elapsed:", time_elapsed))
  time$t_sne <- time_elapsed
  reducedDim(filtered, "TSNE") <- tsne.out

  # umap ####
  start_time <- Sys.time()
  # runUmap ignores R's RNG (it has its own initialize.seed / optimize.seed), so
  # the old set.seed(1000000) here had no effect and is dropped
  umap.out <- runUmap(pca$components, num.threads = nthreads)
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("UMAP. Time Elapsed:", time_elapsed))
  time$umap <- time_elapsed
  reducedDim(filtered, "UMAP") <- umap.out

  # louvain  ####
  start_time <- Sys.time()
  snn.graph.louvain <- build_snn_seeded(pca$components, n_neig, seed_knn, nthreads)
  louvain_search <- binary_search(
    snn.graph.louvain,
    do_clustering = function(spe, resolution) {
      clusterGraph(spe, method = "multilevel", multilevel.resolution = resolution,
                   seed = seed_graphclust)
    },
    extract_nclust = function(result) length(unique(result$membership)),
    n_clust_target = n_cluster
  )
  louvain_clustering <- louvain_search$result$membership
  clustering_info$resolutions$louvain <- louvain_search$resolution
  clustering_info$num_runs$louvain <- louvain_search$num_runs
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  avg_time_elapsed <- time_elapsed / louvain_search$num_runs
  print(paste("Louvain clusterings. Total Search Time Elapsed:", time_elapsed))
  print(paste("Louvain clusterings. Average Time per Run:", avg_time_elapsed))
  print(paste("Louvain resolution:", clustering_info$resolutions$louvain))
  print(paste("Louvain runs:", clustering_info$num_runs$louvain))
  time$louvain <- avg_time_elapsed

  # leiden ####
  start_time <- Sys.time()
  snn.graph.leiden <- build_snn_seeded(pca$components, n_neig, seed_knn, nthreads)
  leiden_search <- binary_search(
    snn.graph.leiden,
    do_clustering = function(spe, resolution) {
      clusterGraph(spe, method = "leiden", leiden.resolution = resolution,
                   seed = seed_graphclust)
    },
    extract_nclust = function(result) length(unique(result$membership)),
    n_clust_target = n_cluster
  )
  leiden_clustering <- leiden_search$result$membership
  clustering_info$resolutions$leiden <- leiden_search$resolution
  clustering_info$num_runs$leiden <- leiden_search$num_runs
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  avg_time_elapsed <- time_elapsed / leiden_search$num_runs
  print(paste("Leiden clusterings. Total Search Time Elapsed:", time_elapsed))
  print(paste("Leiden clusterings. Average Time per Run:", avg_time_elapsed))
  print(paste("Leiden resolution:", clustering_info$resolutions$leiden))
  print(paste("Leiden runs:", clustering_info$num_runs$leiden))
  time$leiden <- avg_time_elapsed

  return(list(
    pca = reducedDim(filtered, "PCA"),
    hvgs = rownames(filtered)[hvg.sce.var],
    cell_ids = colnames(filtered),
    time = time,
    clustering_info = clustering_info,
    leiden = leiden_clustering,
    louvain = louvain_clustering
  ))
}
