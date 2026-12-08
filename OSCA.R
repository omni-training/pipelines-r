suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scuttle)
  library(AnnotationDbi)
  library(scran)
  library(scater)
  library(bluster)
  library(EnsDb.Hsapiens.v75)
  library(BiocNeighbors)
  library(BiocSingular)
})

# SNN graph as bluster's NNGraphParam(type = "rank") builds it, with an optional
# kNN "seed". KmknnParam() (bluster's default) is exact, so no seed can change it;
# AnnoyParam() is approximate but its seed is fixed in C++, so seed_knn > 0
# shuffles the cell order for the search only and maps the neighbours back, so
# the graph keeps the original vertex order. seed_knn = 0 gives exactly the
# graph clusterCells(..., NNGraphParam(k = k)) built before.
build_snn_seeded <- function(pc, k, seed_knn, BNPARAM = KmknnParam()) {
  n <- nrow(pc)
  if (is.null(seed_knn) || seed_knn == 0) {
    perm <- seq_len(n)
  } else {
    set.seed(seed_knn)
    perm <- sample.int(n)
  }
  nn <- findKNN(pc[perm, , drop = FALSE], k = k, BNPARAM = BNPARAM,
                get.distance = FALSE)$index        # n x k, row j = cell perm[j]
  idx <- matrix(perm[nn], nrow = nrow(nn))[order(perm), , drop = FALSE]
  neighborsToSNNGraph(idx, type = "rank")
}
  
run_osca <- function(
  sce, n_cluster, n_comp = 50, n_neig = 15, n_hvg = 1000,
  seed_pca = 42L, seed_knn = 0L, seed_graphclust = 42L,
  filter = c("manual", "auto"), time, clustering_info,
  pca_randomized = FALSE, knn_approx = FALSE
) {
  filter <- match.arg(filter)
  #### 1. find mithocondial genes  ####
  start_time <- Sys.time()
  chr.loc <- mapIds(EnsDb.Hsapiens.v75,
    keys = rownames(sce),
    keytype = "SYMBOL", column = "SEQNAME"
  )
  is.mito <- which(chr.loc == "MT")
  df <- perCellQCMetrics(sce, subsets = list(Mito = is.mito))
  # include them in the object
  colData(sce) <- cbind(colData(sce), df)
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Find mithocondial genes. Time Elapsed:", time_elapsed))
  time$find_mit_gene <- time_elapsed

  # 2. filter data ####
  start_time <- Sys.time()
  if (filter == "manual") {
    qc <- metadata(sce)$qc_thresholds
    keep <- df$detected > qc[qc$metric == "nFeature", "min"] &
      df$detected < qc[qc$metric == "nFeature", "max"] &
      df$subsets_Mito_percent < qc[qc$metric == "percent.mt", "max"] &
      df$sum < qc[qc$metric == "nCount", "max"]
  } else {
    reasons <- perCellQCFilters(df, sub.fields = "subsets_Mito_percent")
    keep <- !reasons$discard
  }
  write(paste0("cells before: ", ncol(sce)), stderr())
  sce <- sce[, keep]
  write(paste0("cells after: ", ncol(sce)), stderr())
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Filter data. Time Elapsed:", time_elapsed))
  time$filter <- time_elapsed

  # normalization ####
  start_time <- Sys.time()
  sce <- logNormCounts(sce)
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Normalization. Time Elapsed:", time_elapsed))
  time$normalization <- time_elapsed

  # Identification of highly variable features (feature selection) ####
  start_time <- Sys.time()
  dec.sce <- modelGeneVar(sce)
  hvg.sce.var <- getTopHVGs(dec.sce, n = n_hvg)
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("Identification of highly variable features. Time Elapsed:", time_elapsed))
  time$hvg <- time_elapsed

  # PCA ####
  start_time <- Sys.time()
  # runPCA has no seed argument: its default solver (bsparam() -> IRLBA) draws its
  # start vector from R's RNG, so the seed goes in with set.seed()
  set.seed(seed_pca)
  sce <- runPCA(sce, subset_row = hvg.sce.var, ncomponents = n_comp,
                BSPARAM = if (pca_randomized) BiocSingular::RandomParam() else bsparam())
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("PCA.Time Elapsed:", time_elapsed))
  time$pca <- time_elapsed

  # t-sne ####
  start_time <- Sys.time()
  set.seed(100000)
  sce <- runTSNE(sce, dimred = "PCA")
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("t-sne. Time Elapsed:", time_elapsed))
  time$t_sne <- time_elapsed

  # umap ####
  start_time <- Sys.time()
  set.seed(1000000)
  sce <- runUMAP(sce, dimred = "PCA")
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(paste("umap. Time Elapsed:", time_elapsed))
  time$umap <- time_elapsed

  BNPARAM <- if (knn_approx) AnnoyParam() else KmknnParam()

  # louvain  ####
  # The SNN graph is now built once per algorithm, as in scrapper.R;
  # clusterCells() used to rebuild the identical graph at every search step.
  # The clustering is the same igraph call bluster made (cluster.fun = "louvain");
  # igraph uses R's RNG, so set.seed() before every call gives each resolution
  # the same seed.
  start_time <- Sys.time()
  snn.graph <- build_snn_seeded(reducedDim(sce, "PCA"), n_neig, seed_knn, BNPARAM)
  louvain_search <- binary_search(
    snn.graph,
    do_clustering = function(spe, resolution) {
      set.seed(seed_graphclust)
      factor(igraph::membership(igraph::cluster_louvain(spe, resolution = resolution)))
    },
    extract_nclust = function(result) length(unique(result)),
    n_clust_target = n_cluster
  )
  louvain_clustering <- louvain_search$result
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
  snn.graph <- build_snn_seeded(reducedDim(sce, "PCA"), n_neig, seed_knn, BNPARAM)
  leiden_search <- binary_search(
    snn.graph,
    do_clustering = function(spe, resolution) {
      set.seed(seed_graphclust)
      factor(igraph::membership(igraph::cluster_leiden(spe, resolution = resolution)))
    },
    extract_nclust = function(result) length(unique(result)),
    n_clust_target = n_cluster
  )
  leiden_clustering <- leiden_search$result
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
    pca = reducedDim(sce, "PCA"),
    hvgs = hvg.sce.var,
    cell_ids = colnames(sce),
    time = time,
    clustering_info = clustering_info,
    leiden = leiden_clustering,
    louvain = louvain_clustering
  ))
}
