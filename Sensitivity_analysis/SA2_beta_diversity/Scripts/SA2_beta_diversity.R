###############################################################################
# SCRIPT NAME: SA2_beta_diversity.R
#
# DESCRIPTION:
#   Calculates taxonomic and functional beta diversity for each BioTime bird
#   study produced by SA1. Directly mirrors S2_get_beta_diversity logic:
#     - Podani & Baselga partitions (abundance- and presence-absence-based)
#     - Functional dissimilarities via gawdis + hypervolume PCoA axes
#
#   The only substantive difference from S2 is that "sites" are
#   SAMPLE_DESC × YEAR combinations (temporal site-years), enabling detection
#   of both spatial and temporal community turnover.
#
# INPUTS:
#   Sensitivity_analysis/SA1_get_data/processed/*_clean.rds
#
# OUTPUTS:
#   Sensitivity_analysis/SA2_beta_diversity/betadiv_input/*_beta_Input.rds
#   Sensitivity_analysis/SA2_beta_diversity/betadiv_output/<method>/*_beta_Output.rds
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-05-15
###############################################################################

# ── Packages ──────────────────────────────────────────────────────────────────
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  BAT,
  betapart,
  hypervolume,
  gawdis,
  tidyverse,
  magrittr,
  glue,
  vegan,
  FD,
  future,
  doFuture,
  doSNOW
)

# ── Paths ─────────────────────────────────────────────────────────────────────
proc_dir   <- "Sensitivity_analysis/SA1_get_data/processed"
input_dir  <- "Sensitivity_analysis/SA2_beta_diversity/betadiv_input"
output_dir <- "Sensitivity_analysis/SA2_beta_diversity/betadiv_output"

beta_methods <- c("Podani_pa", "Podani_abun", "Baselga_pa", "Baselga_abun")
for (m in beta_methods) dir.create(file.path(output_dir, m), showWarnings = FALSE, recursive = TRUE)
dir.create(input_dir, showWarnings = FALSE, recursive = TRUE)

# ── Helper: combine nested foreach results ─────────────────────────────────
appendList <- function(x, val) {
  stopifnot(is.list(x), is.list(val))
  xnames <- names(x)
  for (v in names(val)) {
    x[[v]] <- if (v %in% xnames && is.list(x[[v]]) && is.list(val[[v]]))
      appendList(x[[v]], val[[v]])
    else c(x[[v]], val[[v]])
  }
  x
}

# ── Helper: trait space via gawdis + PCoA (same as S2) ─────────────────────
calculate_trait_space_quality <- function(dist_matrix, pcoa_vectors, axes) {
  original_dist <- as.matrix(dist_matrix)
  pcoa_dist     <- as.matrix(dist(pcoa_vectors))
  msd <- mean((original_dist - pcoa_dist)^2, na.rm = TRUE)
  mad <- mean(abs(original_dist  - pcoa_dist), na.rm = TRUE)
  list(MSD = msd, MAD = mad)
}

# ── SLURM / local control ─────────────────────────────────────────────────────
slurm_arrayid <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
files         <- tools::file_path_sans_ext(list.files(proc_dir, pattern = "_clean\\.rds$"))
study_ids     <- gsub("_clean$", "", files)

if (slurm_arrayid != "") {
  ii <- as.numeric(slurm_arrayid)
  focal_studies <- study_ids[ii]
} else {
  focal_studies <- study_ids
}

# ── Main loop ─────────────────────────────────────────────────────────────────
for (study_id in focal_studies) {

  message(glue("\n── {study_id} ─────────────────────────────────────────"))

  # ── Load data ──────────────────────────────────────────────────────────────
  clean <- readRDS(file.path(proc_dir, glue("{study_id}_clean.rds")))
  comm  <- clean$comm
  trait <- clean$trait

  # Restrict to species with trait data
  comm <- comm %>% dplyr::select(any_of(rownames(trait)))
  if (ncol(comm) < 3 || nrow(comm) < 5) {
    message("  Skipping: too few species/sites after trait restriction.")
    next
  }

  comm_abun <- comm
  comm_pa   <- ifelse(comm > 0, 1, 0)

  # ── Step 1: Functional dissimilarity matrix (gawdis) ──────────────────────
  message("  Computing gawdis functional dissimilarities...")
  trait_numeric <- trait %>% dplyr::select(where(is.numeric))

  func_dist <- tryCatch(
    gawdis(trait_numeric, w.type = "optimized", opti.maxiter = 300),
    error = function(e) {
      message("  gawdis failed (", conditionMessage(e), "), falling back to Gower.")
      FD::gowdis(trait_numeric)
    }
  )

  # PCoA to obtain orthogonal trait axes
  pcoa_result <- ape::pcoa(func_dist)
  n_axes      <- min(ncol(trait_numeric) - 1, which(
    cumsum(pcoa_result$values$Relative_eig[pcoa_result$values$Relative_eig > 0]) >= 0.80
  )[1], na.rm = TRUE)
  n_axes      <- max(n_axes, 2L)

  trait_syndrome <- pcoa_result$vectors[, 1:n_axes, drop = FALSE] %>%
    as.data.frame() %>%
    setNames(paste0("PC", seq_len(n_axes)))

  # Quality diagnostics
  qc <- calculate_trait_space_quality(func_dist, trait_syndrome, n_axes)
  message(glue("  Trait space: {n_axes} axes, MSD={round(qc$MSD,4)}, MAD={round(qc$MAD,4)}"))

  # Save betadiv input
  saveRDS(
    list(comm = comm, trait_syndrome = trait_syndrome),
    file.path(input_dir, glue("{study_id}_beta_Input.rds"))
  )

  # ── Step 2: Taxonomic beta diversity ──────────────────────────────────────
  message("  Computing taxonomic beta diversity...")

  # Podani (abundance)
  tax_pod_abun <- tryCatch(
    BAT::beta(comm_abun, abund = TRUE),
    error = function(e) { message("  BAT::beta abun failed: ", conditionMessage(e)); NULL }
  )
  # Podani (presence-absence)
  tax_pod_pa <- tryCatch(
    BAT::beta(comm_pa, abund = FALSE),
    error = function(e) { message("  BAT::beta PA failed: ", conditionMessage(e)); NULL }
  )
  # Baselga (abundance)
  tax_bas_abun <- tryCatch(
    betapart::beta.pair.abund(comm_abun),
    error = function(e) { message("  betapart abun failed: ", conditionMessage(e)); NULL }
  )
  # Baselga (presence-absence)
  tax_bas_pa <- tryCatch(
    betapart::beta.pair(comm_pa, index.family = "sorensen"),
    error = function(e) { message("  betapart PA failed: ", conditionMessage(e)); NULL }
  )

  # ── Step 3: Functional beta diversity (hypervolumes) ─────────────────────
  message("  Computing functional hypervolumes...")

  # Subset trait syndrome to species present in comm
  trait_sub <- trait_syndrome[rownames(trait_syndrome) %in% colnames(comm), , drop = FALSE]
  comm_abun_sub <- comm_abun[, rownames(trait_sub), drop = FALSE]
  comm_pa_sub   <- comm_pa[,   rownames(trait_sub), drop = FALSE]

  # Bandwidth via cross-validation (Silverman rule as fallback)
  bw <- tryCatch(
    estimate_bandwidth(trait_sub, method = "cross-validation"),
    error = function(e) estimate_bandwidth(trait_sub, method = "silverman")
  )

  # Parallel hypervolume construction
  registerDoFuture()
  plan(multisession, workers = min(parallel::detectCores() - 1L, 4L))

  hv_list_abun <- foreach(
    i    = seq_len(nrow(comm_abun_sub)),
    .combine = appendList,
    .init    = list()
  ) %dopar% {
    site_sp <- colnames(comm_abun_sub)[comm_abun_sub[i, ] > 0]
    if (length(site_sp) < 3) return(list(NULL))
    w  <- as.numeric(comm_abun_sub[i, site_sp])
    hv <- hypervolume_gaussian(
      trait_sub[site_sp, , drop = FALSE],
      weight = w / sum(w),
      bandwidth = bw, verbose = FALSE
    )
    list(hv)
  }

  hv_list_pa <- foreach(
    i    = seq_len(nrow(comm_pa_sub)),
    .combine = appendList,
    .init    = list()
  ) %dopar% {
    site_sp <- colnames(comm_pa_sub)[comm_pa_sub[i, ] > 0]
    if (length(site_sp) < 3) return(list(NULL))
    hv <- hypervolume_gaussian(
      trait_sub[site_sp, , drop = FALSE],
      bandwidth = bw, verbose = FALSE
    )
    list(hv)
  }

  plan(sequential)  # reset to avoid resource leaks

  # Compute pairwise functional beta diversity using Podani & Baselga equations
  site_names   <- rownames(comm_abun_sub)
  site_pairs   <- combn(length(site_names), 2)
  n_pairs      <- ncol(site_pairs)

  fun_pod_abun <- fun_pod_pa <- fun_bas_abun <- fun_bas_pa <- matrix(
    NA_real_, nrow = length(site_names), ncol = length(site_names),
    dimnames = list(site_names, site_names)
  )

  for (k in seq_len(n_pairs)) {
    i <- site_pairs[1, k]; j <- site_pairs[2, k]
    hv_i_a <- hv_list_abun[[i]]; hv_j_a <- hv_list_abun[[j]]
    hv_i_p <- hv_list_pa[[i]];   hv_j_p <- hv_list_pa[[j]]

    if (!is.null(hv_i_a) && !is.null(hv_j_a)) {
      ov <- hypervolume_set(hv_i_a, hv_j_a, check.memory = FALSE, verbose = FALSE)
      union_a <- get_volume(ov@HVList$Union)
      int_a   <- get_volume(ov@HVList$Intersection)
      vi <- get_volume(hv_i_a); vj <- get_volume(hv_j_a)
      # Podani repl = (union - int) / union  (analogous to replacement)
      repl_a <- (union_a - int_a) / union_a
      # Baselga repl = (min(vi,vj) - int) / union
      repl_bas_a <- (min(vi, vj) - int_a) / union_a
      fun_pod_abun[i, j] <- fun_pod_abun[j, i] <- repl_a
      fun_bas_abun[i, j] <- fun_bas_abun[j, i] <- repl_bas_a
    }

    if (!is.null(hv_i_p) && !is.null(hv_j_p)) {
      ov <- hypervolume_set(hv_i_p, hv_j_p, check.memory = FALSE, verbose = FALSE)
      union_p <- get_volume(ov@HVList$Union)
      int_p   <- get_volume(ov@HVList$Intersection)
      vi <- get_volume(hv_i_p); vj <- get_volume(hv_j_p)
      repl_p     <- (union_p - int_p) / union_p
      repl_bas_p <- (min(vi, vj) - int_p) / union_p
      fun_pod_pa[i, j]  <- fun_pod_pa[j, i]  <- repl_p
      fun_bas_pa[i, j]  <- fun_bas_pa[j, i]  <- repl_bas_p
    }
  }

  # Convert matrices to dist objects with same structure as S2 outputs
  to_named_dist <- function(mat) as.dist(mat)

  # ── Step 4: Bundle and save ───────────────────────────────────────────────
  message("  Saving beta diversity outputs...")

  save_output <- function(tax, fun, method) {
    if (is.null(tax) && is.null(fun)) return(invisible(NULL))
    out <- list(Taxonomic = tax, Functional = fun)
    saveRDS(out, file.path(output_dir, method, glue("{study_id}_beta_Output.rds")))
  }

  save_output(tax_pod_abun, list(repl = to_named_dist(fun_pod_abun)), "Podani_abun")
  save_output(tax_pod_pa,   list(repl = to_named_dist(fun_pod_pa)),   "Podani_pa")
  save_output(tax_bas_abun, list(repl = to_named_dist(fun_bas_abun)), "Baselga_abun")
  save_output(tax_bas_pa,   list(repl = to_named_dist(fun_bas_pa)),   "Baselga_pa")

  message(glue("  Done: {study_id}"))
}

message("\nSA2 complete.")
