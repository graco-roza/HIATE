###############################################################################
# helper_functions.R
#
# PURPOSE
# -------
# All auxiliary functions for the temporal sensitivity analysis (S8).
# Sourced by temporal_sensitivity_birds.R (S8 main script).
#
# Sections:
#   1. Podani abundance beta diversity (replacement component)
#   2. BBGDM engine  (bbgdm, bb_apply, make_tab, run_bbgdm)
#   3. Effect-size metrics  (harrel_davis, median_overlap)
#   4. I-spline utilities  (ispline_curve_row, classify_shapes)
#   5. Result extraction  (extract_bbgdm_summary)
#
# AUTHOR: Caio Graco-Roza  |  LAST UPDATED: 2026-05-19
###############################################################################

# ── Required packages (loaded by main script via pacman; listed here for
#    clarity and defensive re-require where functions need them) ────────────────
require(tidyverse)
require(vegan)
require(gdm)
require(gtools)       # rdirichlet
require(Hmisc)        # hdquantile
require(glue)


# ══════════════════════════════════════════════════════════════════════════════
# 1. PODANI ABUNDANCE BETA DIVERSITY
# ══════════════════════════════════════════════════════════════════════════════

#' Podani & Schmera (2011) abundance-based replacement (Brepl)
#'
#' Decomposes the Bray-Curtis-Sørensen dissimilarity of two communities into
#' replacement (Brepl) and richness-difference (Brich) components following
#' Podani & Schmera (2011). This is the same formula used in BAT::beta() with
#' abund=TRUE and func="sorensen".
#'
#' For a site-pair (i, j):
#'   A = sum of min(xi, xj) over shared species  (shared abundance)
#'   B = total abundance at site i - A            (exclusive to i)
#'   C = total abundance at site j - A            (exclusive to j)
#'   Denominator (Sørensen-type) = 2A + B + C
#'   Brepl = 2 * min(B, C) / (2A + B + C)
#'   Brich = |B - C|       / (2A + B + C)
#'   Btotal = Brepl + Brich  (= Bray-Curtis dissimilarity)
#'
#' @param comm  Numeric matrix or data frame, sites × species, non-negative
#'              abundances (rows = sites, cols = species).
#' @return A list with three square matrices: \code{Btotal}, \code{Brepl},
#'         \code{Brich}. Row/col names match \code{rownames(comm)}.
#' @export
podani_abun_beta <- function(comm) {
  comm  <- as.matrix(comm)
  n     <- nrow(comm)
  snames <- rownames(comm)

  Btotal <- matrix(0, n, n, dimnames = list(snames, snames))
  Brepl  <- matrix(0, n, n, dimnames = list(snames, snames))
  Brich  <- matrix(0, n, n, dimnames = list(snames, snames))

  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      xi <- comm[i, ]
      xj <- comm[j, ]
      A  <- sum(pmin(xi, xj))
      B  <- sum(xi) - A
      C  <- sum(xj) - A
      D  <- 2 * A + B + C
      if (D == 0) next
      bt <- (B + C) / D
      br <- 2 * min(B, C) / D
      bc <- abs(B - C) / D
      Btotal[i, j] <- Btotal[j, i] <- bt
      Brepl[i, j]  <- Brepl[j, i]  <- br
      Brich[i, j]  <- Brich[j, i]  <- bc
    }
  }
  list(Btotal = Btotal, Brepl = Brepl, Brich = Brich)
}


# ══════════════════════════════════════════════════════════════════════════════
# 2. BBGDM ENGINE
# ══════════════════════════════════════════════════════════════════════════════

#' Build a GDM-formatted site-pair table from a dissimilarity matrix + predictors
#'
#' Replicates the make_tab() function from the HIATE S4 pipeline exactly.
#'
#' @param x    Square dissimilarity matrix (sites × sites), row/colnames = site IDs.
#' @param pred Data frame with columns: site (chr), x (lon), y (lat), and all
#'             predictor columns. Column "site" must match row/colnames of \code{x}.
#' @return A data frame with class \code{c("gdmData","data.frame")}.
#' @export
make_tab <- function(x, pred, within_site = FALSE) {
  m      <- as.matrix(x)
  snames <- rownames(m)

  # Extract upper triangle only — avoids materialising full N² table
  idx <- which(upper.tri(m), arr.ind = TRUE)
  s1  <- gsub("-", "_", snames[idx[, 1]])
  s2  <- gsub("-", "_", snames[idx[, 2]])
  dst <- m[idx]
  rm(m, idx); gc()

  # Build minimal pair data frame
  grp    <- paste0(pmin(s1, s2), "-", pmax(s1, s2))
  gdmTab <- data.frame(distance = dst, weights = 1L,
                       s1 = s1, s2 = s2,
                       stringsAsFactors = FALSE,
                       row.names = grp)
  rm(s1, s2, dst, grp)

  # Index-based predictor lookup — no merge/join, no copies
  pred_cols <- setdiff(names(pred), "site")
  i1 <- match(gdmTab$s1, pred$site)
  i2 <- match(gdmTab$s2, pred$site)
  for (col in pred_cols) {
    gdmTab[[paste0("s1.", col)]] <- pred[[col]][i1]
    gdmTab[[paste0("s2.", col)]] <- pred[[col]][i2]
  }
  rm(i1, i2)

  # Rename coordinate columns to GDM convention
  names(gdmTab)[names(gdmTab) == "s1.x"] <- "s1.xCoord"
  names(gdmTab)[names(gdmTab) == "s1.y"] <- "s1.yCoord"
  names(gdmTab)[names(gdmTab) == "s2.x"] <- "s2.xCoord"
  names(gdmTab)[names(gdmTab) == "s2.y"] <- "s2.yCoord"

  # Drop site-ID columns
  gdmTab$s1 <- NULL
  gdmTab$s2 <- NULL

  # Within-site filter: same location, different year
  if (within_site) {
    keep   <- paste(gdmTab$s1.xCoord, gdmTab$s1.yCoord) ==
              paste(gdmTab$s2.xCoord, gdmTab$s2.yCoord) &
              gdmTab$s1.YEAR != gdmTab$s2.YEAR
    gdmTab <- gdmTab[keep, ]
  }

  # Enforce GDM column order: distance, weights, s1.xCoord, s1.yCoord,
  # s2.xCoord, s2.yCoord, then all s1.* predictors, then all s2.* predictors
  s1_pred_cols <- sort(setdiff(grep("^s1\\.", names(gdmTab), value = TRUE),
                               c("s1.xCoord", "s1.yCoord")))
  s2_pred_cols <- sort(setdiff(grep("^s2\\.", names(gdmTab), value = TRUE),
                               c("s2.xCoord", "s2.yCoord")))
  gdmTab <- gdmTab[, c("distance", "weights",
                        "s1.xCoord", "s1.yCoord",
                        "s2.xCoord", "s2.yCoord",
                        s1_pred_cols, s2_pred_cols)]

  class(gdmTab) <- c("gdmData", "data.frame")
  gdmTab
}


#' Bayesian Bootstrap GDM
#'
#' Directly ported from the HIATE S4 helper. Runs \code{bootstraps} Bayesian
#' bootstrap replicates of a GDM, returning the full distribution of
#' I-spline coefficients and R² values.
#'
#' @param data       A \code{gdmData} data frame produced by \code{make_tab()}.
#' @param geo        Logical. Include geographic distance as a predictor?
#' @param splines    Integer vector of spline counts per predictor (NULL = default 3).
#' @param knots      Numeric matrix of knot positions (NULL = auto).
#' @param bootstraps Integer. Number of Bayesian bootstrap replicates.
#' @param ncores     Integer. Parallel cores (1 = serial).
#' @return A list with \code{coefs} (list of data frames, one per bootstrap) and
#'         \code{r2} (numeric vector of R² per bootstrap).
#' @export
bbgdm <- function(data, geo = TRUE, splines = NULL, knots = NULL,
                  bootstraps = 1000, ncores = 1, within_site = FALSE)  {
  # Count unique sites from row names (format "siteA-siteB")
  # extra="merge" handles cases where site names themselves contain hyphens

   nsites <- data %>%
    tibble::rownames_to_column("sites") %>%
    dplyr::select(sites) %>%
    tidyr::separate(sites, into = c("s1", "s2"), sep = "-", extra = "merge") %>%
    dplyr::distinct(s1) %>%
    nrow() + 1L

  # Helper: reshape flat coefficient vector into named predictor × 3 matrix
  n_pred     <- length(grep("^s1\\.", names(data))) - 2L  # minus xCoord, yCoord
  pred_names <- c("Geographic",
                  gsub("^s1\\.", "", names(data)[grep("^s1\\.", names(data))[-c(1,2)]]))

  make_coef_table <- function(tab) {
    matrix(tab, ncol = 3, nrow = length(pred_names), byrow = TRUE,
           dimnames = list(pred_names, paste0("coefficient.", 1:3)))
  }

  # Extract coefficients and R² immediately after each bootstrap and discard
  # the GDM model object — avoids accumulating 999 large objects in RAM.
  set.seed(123)
  coefs <- vector("list", bootstraps)
  r2    <- numeric(bootstraps)

  for (i in seq_len(bootstraps)) {
    mod      <- bb_apply(i, nsites, data, geo, splines, knots, within_site)
    coefs[[i]] <- if (!is.null(mod$coefficients))
                    data.frame(make_coef_table(mod$coefficients))
                  else NULL
    r2[i]    <- ifelse(!is.null(mod$explained), mod$explained, 0)
    rm(mod)
    if (i %% 100 == 0) gc(verbose = FALSE)
  }

  list(coefs = coefs, r2 = r2)
}


#' Single Bayesian bootstrap replicate for BBGDM
#'
#' @param x       Replicate index (unused beyond indexing).
#' @param nsites  Number of unique sites.
#' @param data    \code{gdmData} data frame.
#' @param geo     Logical.
#' @param splines Spline counts or NULL.
#' @param knots   Knot positions or NULL.
#' @return A fitted GDM object (or NULL on failure).
#' @export
bb_apply <- function(x, nsites, data, geo, splines, knots, within_site = FALSE) {
  if (within_site) {
    n_pairs <- nrow(data)
    w <- as.vector(gtools::rdirichlet(1, rep(1 / n_pairs, n_pairs)))
    wij <- w * n_pairs  # rescale so mean = 1
  } else {
    w   <- gtools::rdirichlet(nsites, rep(1 / nsites, nsites))
    wij <- w %*% t(w)
    wij <- wij[upper.tri(wij)]
  }
  tmp <- data
  tmp$weights <- wij
  tryCatch(
    gdm::gdm(tidyr::drop_na(tmp), geo = geo, splines = splines, knots = knots),
    error = function(e) NULL
  )
}


#' Run BBGDM for differentiation and homogenisation
#'
#' Matches the run_bbgdm() function in HIATE S4. Builds two models from the
#' same site-pair table: one on dissimilarity (differentiation) and one on
#' similarity = 1 - dissimilarity (homogenisation).
#'
#' @param x    Square dissimilarity matrix (Podani Brepl).
#' @param pred Data frame with columns: site, x (lon), y (lat), predictor cols.
#' @param bootstraps Integer. Bootstrap replicates (default 1000).
#' @param ncores     Integer. Parallel cores (default 1).
#' @return A list with elements \code{differentiation} and \code{homogenization},
#'         each a list with \code{coefs} and \code{r2}.
#' @export
run_bbgdm <- function(x, pred, bootstraps = 1000, ncores = 1, within_site = FALSE,
                      prebuilt_tab = FALSE) {
  # prebuilt_tab = TRUE: x is already a fully formed GDM site-pair table
  # (e.g. from make_tab_long() in the functional pipeline); skip make_tab().
  if (prebuilt_tab) {
    data_dissim <- x
  } else {
    data_dissim <- make_tab(x, pred, within_site = within_site)
  }
  data_sim    <- data_dissim %>% dplyr::mutate(distance = 1 - distance)
  model_dissim <- bbgdm(data_dissim, geo = TRUE, bootstraps = bootstraps,
                        ncores = ncores, within_site = within_site)
  model_sim    <- bbgdm(data_sim,    geo = TRUE, bootstraps = bootstraps,
                        ncores = ncores, within_site = within_site)
  list(differentiation = model_dissim, homogenization = model_sim)
}

# ══════════════════════════════════════════════════════════════════════════════
# 3. EFFECT-SIZE METRICS
# ══════════════════════════════════════════════════════════════════════════════

#' Pooled variance (generic)
pooled <- function(x, y, FUN) {
  nx <- length(x); ny <- length(y)
  sqrt(((nx - 1) * FUN(x)^2 + (ny - 1) * FUN(y)^2) / (nx + ny - 2))
}

#' Harrell-Davis median
hdmedian <- function(x) as.numeric(Hmisc::hdquantile(x, 0.5))

#' Harrell-Davis MAD
hdmad <- function(x) 1.4826 * hdmedian(abs(x - hdmedian(x)))

#' Pooled Harrell-Davis MAD
phdmad <- function(x, y) pooled(x, y, hdmad)


#' Harrell-Davis effect size: direction of differentiation vs. homogenisation
#'
#' Positive = differentiation > homogenisation (net replacement increasing
#' with human pressure); negative = homogenisation.
#'
#' @param homog Numeric vector of length \code{n}: R² from homogenisation BBGDM.
#' @param diffe Numeric vector of length \code{n}: R² from differentiation BBGDM.
#' @param prob  Quantile for HD estimator (default 0.5 = median).
#' @param n     Expected vector length (default 1000).
#' @return Numeric scalar effect size.
#' @export
harrel_davis <- function(homog, diffe, prob = 0.5, n = 1000) {
  ok_h <- !is.na(homog); ok_d <- !is.na(diffe)
  n_h  <- sum(ok_h);     n_d  <- sum(ok_d)
  prop_h <- n_h / n;     prop_d <- n_d / n

  if (n_h == 0 && n_d == 0) return(0)

  med_h <- if (n_h == 1) homog[ok_h] else if (n_h > 1) Hmisc::hdquantile(homog[ok_h], prob) else 0
  med_d <- if (n_d == 1) diffe[ok_d] else if (n_d > 1) Hmisc::hdquantile(diffe[ok_d], prob) else 0

  adj_h <- med_h * prop_h
  adj_d <- med_d * prop_d

  safe_mad <- function(x, y) {
    x0 <- na.omit(x); y0 <- na.omit(y)
    if (length(x0) < 2 && length(y0) < 2) return(NA_real_)
    if (length(x0) < 2) return(stats::mad(y0))
    if (length(y0) < 2) return(stats::mad(x0))
    phdmad(x0, y0)
  }

  pm <- safe_mad(homog[ok_h], diffe[ok_d])
  if (is.na(pm) || pm == 0) {
    raw <- adj_h - adj_d
    return(if (raw > 0) 1 else if (raw < 0) -1 else 0)
  }
  as.numeric((adj_h - adj_d) / pm)
}


#' Median overlap between homogenisation and differentiation R² distributions
#'
#' @param homog Numeric vector: R² from homogenisation BBGDM.
#' @param diffe Numeric vector: R² from differentiation BBGDM.
#' @param dens_n Integer. Kernel density grid points (default 512).
#' @return A list with \code{r2_diff} (median difference) and \code{hybrid}
#'         (overlap-penalised effect size).
#' @export
median_overlap <- function(homog, diffe, dens_n = 512) {
  n <- length(homog)
  if (length(diffe) != n)
    stop("homog and diffe must have the same length")

  ok_h <- !is.na(homog); ok_d <- !is.na(diffe)
  n_h  <- sum(ok_h);     n_d  <- sum(ok_d)
  prop_h <- n_h / n;     prop_d <- n_d / n

  med_h <- if (n_h > 0) median(homog[ok_h]) else 0
  med_d <- if (n_d > 0) median(diffe[ok_d]) else 0

  if (n_h == 0 && n_d == 0)
    return(list(r2_diff = 0, hybrid = 0))

  cont_ovl <- if (n_h >= 2 && n_d >= 2) {
    rng <- range(c(homog[ok_h], diffe[ok_d]))
    dx  <- diff(rng) / (dens_n - 1)
    fx  <- stats::density(homog[ok_h], from = rng[1], to = rng[2], n = dens_n)$y
    fy  <- stats::density(diffe[ok_d], from = rng[1], to = rng[2], n = dens_n)$y
    sum(pmin(fx, fy)) * dx
  } else 0

  fail_overlap <- min(1 - prop_h, 1 - prop_d)
  overlap <- min(max(cont_ovl + fail_overlap, 0), 1)

  corr_h <- med_h * prop_h
  corr_d <- med_d * prop_d

  list(
    r2_diff = corr_h - corr_d,
    hybrid  = (corr_h - corr_d) * (1 - overlap)
  )
}


# ══════════════════════════════════════════════════════════════════════════════
# 4. I-SPLINE UTILITIES
# ══════════════════════════════════════════════════════════════════════════════

#' Build an I-spline curve for one predictor using GDM's internal C routine
#'
#' @param k1,k2,k3 Numeric. Knot positions (min, median, max).
#' @param c1,c2,c3 Numeric. I-spline coefficients.
#' @param PSAMPLE  Integer. Grid resolution (default 200).
#' @return A tibble with columns \code{x} (predictor values) and \code{y}
#'         (cumulative turnover).
#' @export
ispline_curve_row <- function(k1, k2, k3, c1, c2, c3, PSAMPLE = 200) {
  preddata <- numeric(PSAMPLE)
  out <- .C("GetPredictorPlotData",
            pdata      = as.double(preddata),
            as.integer(PSAMPLE),
            as.double(c(c1, c2, c3)),
            as.double(c(k1, k2, k3)),
            as.integer(3L),
            PACKAGE    = "gdm")
  tibble::tibble(x = seq(k1, k3, length.out = PSAMPLE), y = out$pdata)
}


#' Classify the shape of an I-spline curve
#'
#' Divides the first derivative into three equal segments, computes their means,
#' and maps the slope pattern to one of five shape labels:
#' "Absent", "Linear", "Exponential", "Saturating", "Revlog", "Uncertain".
#'
#' @param c1,c2,c3 Numeric. I-spline coefficients.
#' @param k1,k2,k3 Numeric. Knot positions.
#' @param PSAMPLE  Integer grid resolution (default 200).
#' @param rel_tol  Relative tolerance for slope equality (default 0.05).
#' @param tail_cut Fraction of derivative to keep (1 = no trim, default 1).
#' @return Character scalar.
#' @export
classify_shapes <- function(c1, c2, c3, k1, k2, k3,
                            PSAMPLE = 200, rel_tol = 0.05, tail_cut = 1) {
  if (c1 == 0 && c2 == 0 && c3 == 0) return("Absent")
  pd <- ispline_curve_row(k1, k2, k3, c1, c2, c3, PSAMPLE)
  d  <- diff(pd$y) / diff(pd$x)
  L  <- length(d)
  if (tail_cut < 1) {
    drop <- floor(((1 - tail_cut) / 2) * L)
    d    <- d[(drop + 1):(L - drop)]
    L    <- length(d)
  }
  t3  <- floor(L / 3)
  s1  <- mean(d[1:t3])
  s2  <- mean(d[(t3 + 1):(2 * t3)])
  s3  <- mean(d[(2 * t3 + 1):L])
  tol <- rel_tol * max(abs(s1), abs(s2), abs(s3))

  eq12 <- abs(s1 - s2) <= tol;  eq23 <- abs(s2 - s3) <= tol
  lt12 <- (s2 - s1) > tol;      lt23 <- (s3 - s2) > tol
  gt12 <- (s1 - s2) > tol;      gt23 <- (s2 - s3) > tol

  dplyr::case_when(
    eq12 & eq23  ~ "Linear",
    lt12 & lt23  ~ "Exponential",
    gt12 & gt23  ~ "Saturating",
    gt12 & lt23  ~ "Revlog",
    eq12 & lt23  ~ "Exponential",
    lt12 & eq23  ~ "Exponential",
    eq12 & gt23  ~ "Saturating",
    gt12 & eq23  ~ "Saturating",
    lt12 & gt23  ~ "Saturating",
    TRUE         ~ "Uncertain"
  )
}


# ══════════════════════════════════════════════════════════════════════════════
# 5. RESULT EXTRACTION
# ══════════════════════════════════════════════════════════════════════════════

#' Extract a tidy summary from a run_bbgdm() result
#'
#' Computes for each predictor:
#'   - median I-spline coefficient sum across bootstraps (magnitude proxy)
#'   - Harrell-Davis direction score (positive = differentiation)
#'   - shape classification per bootstrap + frequency table
#'   - median R² for differentiation and homogenisation models
#'
#' @param bbgdm_result List returned by \code{run_bbgdm()}, with elements
#'                     \code{differentiation} and \code{homogenization}.
#' @param label        Character. Label for this model (e.g. "annual_2005").
#' @param predictor_ranges Named list with \code{min}, \code{med}, \code{max}
#'                         for each predictor (used for shape knots). Keys must
#'                         match predictor names. Pass NULL to skip shape.
#' @return A tibble with one row per predictor.
#' @export
extract_bbgdm_summary <- function(bbgdm_result, label,
                                  predictor_ranges = NULL) {
  diff_mod <- bbgdm_result$differentiation
  homog_mod <- bbgdm_result$homogenization

  r2_diff  <- diff_mod$r2
  r2_homog <- homog_mod$r2

  # Coefficient matrices: list of data frames (one per bootstrap)
  # Each data frame: rows = predictors, cols = coefficient.1/.2/.3
  coef_diff  <- diff_mod$coefs
  coef_homog <- homog_mod$coefs

  # Predictor names from first non-null bootstrap
  first_ok <- which(!sapply(coef_diff, is.null))
  if (length(first_ok) == 0) {
    warning("extract_bbgdm_summary: all differentiation bootstraps failed; returning empty tibble")
    return(tibble::tibble())
  }
  pred_names <- rownames(coef_diff[[first_ok[1]]])
  pred_names_env <- pred_names[pred_names != "Geographic"]

  n_boot <- length(r2_diff)

  # Per-bootstrap coefficient sums (one value per predictor per bootstrap)
  coef_sum_diff <- lapply(coef_diff, function(cf) {
    if (is.null(cf)) return(setNames(rep(NA_real_, length(pred_names)), pred_names))
    rowSums(cf)
  }) %>% do.call(rbind, .)  # n_boot × n_pred

  coef_sum_homog <- lapply(coef_homog, function(cf) {
    if (is.null(cf)) return(setNames(rep(NA_real_, length(pred_names)), pred_names))
    rowSums(cf)
  }) %>% do.call(rbind, .)

  # Build per-predictor summary
  purrr::map_dfr(pred_names_env, function(pred) {
    d_vals <- coef_sum_diff[, pred]
    h_vals <- coef_sum_homog[, pred]

    # Harrell-Davis direction (homog vs diff R² — use overall model R²
    # for direction, coefficient sums for magnitude)
    hd  <- harrel_davis(r2_homog, r2_diff, n = n_boot)
    mo  <- median_overlap(r2_homog, r2_diff)

    direction <- if (hd > 0) "homogenization" else "differentiation"

    # Magnitude: median absolute coefficient sum (differentiation model)
    mag_diff  <- median(d_vals, na.rm = TRUE)
    mag_homog <- median(h_vals, na.rm = TRUE)

    # Shape classification (requires predictor ranges)
    shape_tbl <- NULL
    if (!is.null(predictor_ranges) && pred %in% names(predictor_ranges)) {
      rng   <- predictor_ranges[[pred]]
      k1    <- rng[["min"]]; k2 <- rng[["med"]]; k3 <- rng[["max"]]
      shapes <- purrr::map_chr(coef_diff, function(cf) {
        if (is.null(cf)) return("Absent")
        row <- as.numeric(cf[pred, ])
        classify_shapes(row[1], row[2], row[3], k1, k2, k3)
      })
      shape_tbl <- table(shapes) / length(shapes)
    }

    out <- tibble::tibble(
      model          = label,
      predictor      = pred,
      direction      = direction,
      harrel_davis   = hd,
      median_overlap = mo$hybrid,
      mag_diff       = mag_diff,
      mag_homog      = mag_homog,
      r2_diff_med    = median(r2_diff,  na.rm = TRUE),
      r2_homog_med   = median(r2_homog, na.rm = TRUE)
    )

    # Attach shape frequencies as columns if available
    if (!is.null(shape_tbl)) {
      for (sh in c("Absent", "Linear", "Exponential", "Saturating",
                   "Revlog", "Uncertain")) {
        out[[paste0("shape_", tolower(sh))]] <-
          if (sh %in% names(shape_tbl)) as.numeric(shape_tbl[sh]) else 0
      }
    }
    out
  })
}


#' Build predictor data frame for make_tab() from a predictors tibble
#'
#' Converts the predictors_all table (one row per assemblageID × YEAR) into
#' the format expected by make_tab(): columns site, x, y, and predictors.
#' For annual/pooled SFT models the assemblageID is the site key.
#' For the temporal model the site key is assemblageID__YEAR.
#'
#' @param pred_df  Tibble with columns assemblageID, LONGITUDE, LATITUDE,
#'                 mean_temp, total_prec, hfp, hab_het, human_lc_prop.
#'                 For SFT models: one row per assemblageID (already averaged).
#'                 For temporal: one row per assemblageID__YEAR.
#' @param site_col Character. Name of the column to use as site ID
#'                 (default "assemblageID").
#' @return A data frame with columns site, x, y, and predictor columns.
#' @export
build_pred_table <- function(pred_df, site_col = "assemblageID") {
  pred_df %>%
    dplyr::rename(site = !!site_col,
                  x    = LONGITUDE,
                  y    = LATITUDE) %>%
    dplyr::select(site, x, y,
                  hfp, mean_temp, total_prec, hab_het, human_lc_prop) %>%
    as.data.frame()
}
