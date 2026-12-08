# 135 characters #####################################################################################################################
#
# ============================================================================
# RECOMMENDATIONS (read before using LD_matrix / snp_ids / gencov)
# ============================================================================
# 1. LD-awareness (LD_matrix / snp_ids / LD_pop):
#      - Supply LD_matrix directly whenever you already have it (e.g. computed
#        from an in-sample reference panel). This is always preferred over the
#        1000 Genomes download, since your own panel matches your GWAS
#        ancestry/LD structure exactly.
#      - Use snp_ids + LD_pop only when no in-house LD matrix is available.
#        This requires the 'ieugwasr' package and a working internet
#        connection; downloaded LD reflects a *generic* super-population and
#        may not match your study sample.
#      - If IVs were already LD-clumped/pruned (r^2 below some threshold) at
#        instrument-selection time, LD_matrix should be close to the identity;
#        pre-whitening is then a safe no-op, not a source of bias.
#
# 2. Sample overlap (gencov):
#      - Supply gencov whenever any two TRAITS' (exposures AND outcomes)
#        summary statistics were estimated on GWAS samples that share
#        participants -- MR2plus corrects exposure-exposure and
#        exposure-outcome overlap (the classical Burgess 2016 / Sanderson
#        2019 bias source) in addition to outcome-outcome overlap, unlike
#        base MR2 0.2.0 which only ever covered the m outcomes. Leaving
#        overlap uncorrected causes MR2's graphical model to mistake
#        shared-sample noise correlation for genuine (unmeasured)
#        pleiotropy, and biases the regression coefficients toward the
#        confounded/observational association when the overlap involves an
#        exposure.
#      - Must be per-IV: a list of n (p+m) x (p+m) matrices, or a
#        (p+m) x (p+m) x n array, in trait order c(colnames(betaHat_X),
#        colnames(betaHat_Y)) -- exposures first, then outcomes. A single
#        matrix broadcast to every IV is deliberately not accepted (see
#        .validate_gencov()).
#      - Only the OFF-DIAGONAL entries are used -- any diagonal you supply is
#        zeroed automatically. Per-trait noise variance (ascertainment/
#        winner's-curse bias) is a separate correction, not implemented here,
#        and not handled by this argument.
#      - The exposure-exposure overlap is removed in two places of the
#        regression update of each response: from the exposure cross-product
#        in the precision Q and from the exposure
#        cross-product in the link between responses, t(X_gamma) X B_l.
#      - See MR2plus_Derivation_LD_SampleOverlap.tex (project documentation, not installed with this package) for
#        the derivation of the outcome-outcome correction and of the
#        exposure-side corrections.
#
# 3. Using both together:
#      - LD and gencov corrections compose automatically: pass both
#        LD_matrix (or snp_ids) and gencov, and MR2() applies the combined
#        weighted correction sum_i (Omega^-1)_ii * Sigma_E,i, which reduces
#        to the simpler single-matrix formula when LD is absent (weights = 1)
#        and/or when gencov is homoscedastic (weights collapse to their sum).
#      - If 1000 Genomes SNP subsetting drops IVs (some rsIDs absent from the
#        reference panel), any per-IV gencov you supplied is subset to match
#        automatically, using the same retained-IV indices as LD_matrix.
#
# 4. Diagnostics:
#      - MR2() checks the positive-definiteness of the corrected sufficient
#        statistic at every MCMC iteration and applies a small eigenvalue
#        floor if needed, emitting a message. Repeated triggering across a
#        run is a sign that the assumed sample overlap (gencov) is
#        implausibly large relative to the genetic signal -- revisit the
#        phenotypic-correlation / overlap-count inputs used to build gencov.
# ============================================================================
#
#' @title MR2: Multi-response Mendelian randomization
#' @description Markov chain Monte Carlo implementation of Bayesian Multi-response Mendelian randomization model for two-sample
#' summary-level data, with optional correction for linkage disequilibrium (LD) between instrumental variables and for sample
#' overlap between the responses' GWAS
#'
#' @param betaHat_Y (number of IVs) times (number of responses) matrix of summary-level responses
#' @param betaHat_X (number of IVs) times (number of exposures) matrix of summary-level exposures
#' @param EVgamma A priori number of expected exposures directly associated with each response and its variance
#' @param tau Prior variance of the direct causal effect theta prior. Default \code{1}
#' @param niter Number of Markov chain Monte Carlo iterations (including burn-in)
#' @param burnin Number of Markov chain Monte Carlo iterations to be discarded as burn-in
#' @param thin Store the Markov chain Monte Carlo output at every thin-th iteration
#' @param monitor Refresh the console progress bar every monitored-th iteration
#' @param nonDecomp Logical, \code{TRUE} for a non-decomposable graphical model for the inverse correlation matrix
#' @param alpha Level of significance (\code{0.05} default) used to construct the proposal distribution of \code{gamma}
#' @param probAddDel Probability (\code{0.9} default) of adding/deleting one exposure during MCMC exploration
#' @param probAdd Probability (\code{0.5} default) of adding one exposure during MCMC exploration
#' @param probMix Probability (\code{0.25} default) of a geometric proposal for the exposure index being added/deleted
#' @param geomMean Mean of the geometric proposal distribution. Default is \code{EVgamma[1]}
#' @param graphParNiter Number of MCMC internal iterations for the graphical model. Default \code{max(16, m^2)}
#' @param LD_matrix Optional symmetric (number of IVs) times (number of IVs) linkage disequilibrium correlation matrix. When
#' supplied (or derived via \code{snp_ids}), \code{betaHat_Y} and \code{betaHat_X} are Cholesky pre-whitened before analysis so
#' that correlated instruments are correctly accounted for. See \insertCite{Zhu2018;textual}{MR2plus} for the same principle applied in
#' GSMR, and the accompanying derivation note for the full derivation
#' @param snp_ids Optional character vector of rsIDs matching the row names of \code{betaHat_Y} and \code{betaHat_X}, used to download
#' an LD matrix from 1000 Genomes \insertCite{Consortium2015;textual}{MR2plus} using the \code{ieugwasr} package if \code{LD_matrix}
#' is not supplied directly
#' @param LD_pop 1000 Genomes super-population code used when downloading LD via \code{snp_ids}. Default \code{"EUR"}
#' @param gencov Optional sample-overlap correction, covering the FULL trait space (exposures and outcomes jointly, unlike base
#' MR2 0.2.0 which only covered the outcomes). A list of (number of IVs) \code{(p+m) x (p+m)} matrices, one per IV, or an
#' equivalent \code{(p+m) x (p+m) x n} array, with the traits in the order of the columns of \code{betaHat_X} followed by those of \code{betaHat_Y}. A single matrix
#' broadcast to every IV is not accepted (per-IV granularity is required). See
#' \insertCite{Burgess2016;textual}{MR2plus} and \insertCite{Sanderson2019;textual}{MR2plus}, and the accompanying derivation note for the
#' outcome-outcome derivation this was extended from
#' @param seed Seed used to initialise the Markov chain Monte Carlo algorithm
#'
#' @details
#' For details regarding the model and the algorithm, see \insertCite{Zuber2023;textual}{MR2plus} and
#' \insertCite{Alexopoulos2021;textual}{MR2plus}. For the LD and sample-overlap corrections, see
#' the accompanying derivation note (not installed with the package, kept with the project documentation)
#'
#' @examples
#' \donttest{
#' # Simulated data included in the package (see ?example_data): 100 IVs,
#' # 10 exposures X1-X10 and 3 responses Y1-Y3, one true direct effect
#' # X1 -> Y1. EVgamma = c(1, 1): expected number of direct effects per
#' # response and its variance
#' fit <- function(d, ...) {
#'   MR2(d$betaHat_Y, d$betaHat_X, EVgamma = c(1, 1), niter = 50000,
#'       burnin = 15000, thin = 5, monitor = 5000, ...)
#' }
#' # mPIP of each exposure-response pair
#' post <- function(out, d) {
#'   round(PostProc(out, d$betaHat_Y, d$betaHat_X)$gammaPost, 2)
#' }
#'
#' # Example 1: linkage disequilibrium between the IVs (four blocks of
#' # 10, 40, 20 and 30 IVs, correlation 0.8 between consecutive IVs)
#' data(example_LD)
#' # Without the correction: false associations besides X1 -> Y1
#' post(fit(example_LD), example_LD)
#' # With LD_matrix: only X1 -> Y1
#' post(fit(example_LD, LD_matrix = example_LD$LD_matrix), example_LD)
#'
#' # Example 2: sample overlap between the GWAS (error correlation 0.8
#' # between the exposures, 0.4 between the responses and 0.1 between an
#' # exposure and a response)
#' data(example_overlap)
#' # Without the correction: false associations besides X1 -> Y1
#' post(fit(example_overlap), example_overlap)
#' # With gencov: only X1 -> Y1
#' post(fit(example_overlap, gencov = example_overlap$gencov),
#'      example_overlap)
#'
#' # Example 3: LD (correlation 0.5 between consecutive IVs) and the same
#' # sample overlap together
#' data(example_LD_overlap)
#' d <- example_LD_overlap
#' # Without the corrections: false associations besides X1 -> Y1
#' post(fit(d), d)
#' # With both: only X1 -> Y1
#' post(fit(d, LD_matrix = d$LD_matrix, gencov = d$gencov), d)
#'
#' # Example 4: LD, sample overlap and intercept (directional pleiotropy
#' # on Y1). The intercept is the column "Intercept" of betaHat_X
#' data(example_LD_overlap_intercept)
#' d <- example_LD_overlap_intercept
#' # X1 -> Y1 and the intercept of Y1 only
#' post(fit(d, LD_matrix = d$LD_matrix, gencov = d$gencov), d)
#' }
#'
#' @export
#'
#' @return A list with components \code{theta}, \code{G}, \code{R}, \code{D}, \code{postMean}, \code{timeMR2},
#' \code{hyperPar}, \code{samplerPar} and \code{opt}. The element \code{opt$correctionPar} records which corrections were applied
#' and the regularisation triggered by the positive-definiteness check of the outcome-outcome correction, if any:
#' \itemize{
#'   \item \code{LD_used}, \code{LD_pop} and \code{LD_delta}: LD correction
#'   \item \code{gencov_used}: sample-overlap correction
#'   \item \code{gencov_YY_delta_max}: regularisation of the outcome-outcome correction
#' }
#' The regularisation of the exposure-exposure and exposure-outcome corrections is only reported by console \code{message()}
#'
#' @references
#' \insertAllCited{}
#'
#' @importFrom grDevices gray
#' @importFrom graphics abline axis hist lines
#' @importFrom MASS mvrnorm
#' @importFrom mvnfast dmvn
#' @importFrom stats cor cov2cor dbeta dbinom dgeom kmeans lm nlm pgeom qgeom quantile rbinom rchisq rnorm runif sd var
#' @importFrom utils capture.output setTxtProgressBar txtProgressBar
#' @importFrom Rdpack reprompt


MR2 <- function(betaHat_Y, betaHat_X,
                EVgamma = c(2, 2), tau = 1,
                niter, burnin, thin, monitor,
                nonDecomp = FALSE,
                alpha = 0.05, probAddDel = 0.9, probAdd = 0.5, probMix = 0.25, geomMean = EVgamma[1],
                graphParNiter = NULL,
                LD_matrix = NULL, snp_ids = NULL, LD_pop = "EUR",
                gencov = NULL,
                seed = 31122021)
{
  cat("\n##\n## Multi-response Mendelian randomisation (MR2plus)\n## Version: 0.1.0\n##\n")
  cat("## Copyright (C) 2025 L. Bottolo and V. Zuber\n##\n## The model selected is:\n##\n")

  if (nonDecomp) cat("## MR2 with non-decomposable graph for unmeasured pleiotropy\n")
  else cat("## MR2 with decomposable graph for unmeasured pleiotropy\n")
  cat("##\n")

  set.seed(seed)
  startTime <- Sys.time()

  Y <- as.matrix(betaHat_Y)
  X <- as.matrix(betaHat_X)
  rm(betaHat_Y, betaHat_X)

  if (is.null(graphParNiter)) graphParNiter <- max(16L, ncol(Y)^2L)

  n <- nrow(Y); m <- ncol(Y); p <- ncol(X)

  if (is.null(colnames(Y))) colnames(Y) <- paste0("R",  seq_len(m))
  if (is.null(rownames(Y))) rownames(Y) <- paste0("IV", seq_len(n))
  if (is.null(colnames(X))) colnames(X) <- paste0("E",  seq_len(p))
  if (is.null(rownames(X))) rownames(X) <- rownames(Y)

  colnames_Y <- colnames(Y); rownames_Y <- rownames(Y)
  colnames_X <- colnames(X)

  ########## gencov validation (full trait space: exposures + outcomes, off-diagonal only) ##########
  ## Validated against the ORIGINAL n (before any 1000 Genomes-driven IV subsetting below),
  ## matching the n the user's gencov was actually built against; subset afterwards if needed.

  gencov_applied <- !is.null(gencov)
  if (gencov_applied) gencov <- .validate_gencov(gencov, p + m, n)

  ########## LD pre-whitening ##########

  w_i <- rep(1, n)          # default: no LD -> all diagonal weights of Omega^-1 equal 1
  LD_applied <- FALSE
  LD_delta <- NULL

  if (!is.null(LD_matrix) || !is.null(snp_ids))
  {
    pw <- ld_prewhiten(Y, X, LD_matrix = LD_matrix, snp_ids = snp_ids, LD_pop = LD_pop)
    Y <- pw$betaHat_Y
    X <- pw$betaHat_X
    LD_matrix <- pw$LD_matrix
    w_i <- diag(pw$Omega_inv)
    n <- nrow(Y)
    LD_applied <- TRUE
    LD_delta <- pw$LD_delta

    if (gencov_applied && !identical(pw$kept_idx, seq_len(length(pw$kept_idx))))
      gencov <- subset_gencov(gencov, pw$kept_idx)

    rownames_Y <- rownames(Y)
  }

  ## Split the validated (p+m) x (p+m) x n gencov array into its three blocks -- exposures
  ## first, outcomes second, matching the trait order documented in .validate_gencov(). Xi_YY
  ## feeds the existing outcome-residual (WCurr) correction unchanged; Xi_XX/Xi_XY are new,
  ## feeding BVS()'s regression (see apply_XX_correction() and BVS()'s muProp correction).
  Xi_XX <- Xi_XY <- Xi_YY <- NULL
  if (gencov_applied) {
    Xi_XX <- gencov[1:p, 1:p, , drop = FALSE]
    Xi_XY <- gencov[1:p, (p + 1):(p + m), , drop = FALSE]
    Xi_YY <- gencov[(p + 1):(p + m), (p + 1):(p + m), , drop = FALSE]
  }

  gencov_correction_term <- build_gencov_correction(Xi_YY, w_i, c(m, m))
  Xi_XX_correction        <- if (gencov_applied) build_gencov_correction(Xi_XX, w_i, c(p, p)) else NULL
  Xi_XY_correction        <- if (gencov_applied) build_gencov_correction(Xi_XY, w_i, c(p, m)) else NULL
  Xcross_trace_full       <- sum(diag(crossprod(X)))   # raw exposure signal+noise benchmark for apply_XX_correction()'s diagnostic

  ## Stopping criterion: the LD and sample-overlap corrections must leave the exposure and the outcome cross-products
  ## positive definite. If the subtracted overlap noise exceeds the signal (typically with a very strong overlap and/or
  ## strong LD, since the LD weights w_i inflate the subtracted term), the corrected cross-products are not valid precision
  ## matrices and the sampler would silently rely on the ridge added by apply_XX_correction()/apply_gencov_correction().
  ## Stop instead of returning unreliable results.
  if (gencov_applied) {
    ev_XX <- min(eigen(crossprod(X) - Xi_XX_correction, symmetric = TRUE, only.values = TRUE)$values)
    ev_YY <- min(eigen(crossprod(Y) - gencov_correction_term, symmetric = TRUE, only.values = TRUE)$values)
    if (ev_XX < 1e-6 || ev_YY < 1e-6)
      stop(sprintf(paste0("The %s correction makes the %s cross-product not positive definite (smallest eigenvalue %.1f). ",
                          "The subtracted sample-overlap noise exceeds the signal: check 'gencov'%s."),
                   if (LD_applied) "LD and sample-overlap" else "sample-overlap",
                   if (ev_XX < 1e-6) "exposure" else "outcome", min(ev_XX, ev_YY),
                   if (LD_applied) ", and consider clumping or pruning the IVs (strongly correlated IVs inflate the correction)" else ""),
           call. = FALSE)
  }

  cat("## LD correction:", if (LD_applied) sprintf("applied (%d IVs retained)", n) else "none (IVs assumed independent)", "\n")
  cat("## Sample overlap correction (gencov):", if (gencov_applied) "enabled (exposure-exposure, exposure-outcome, outcome-outcome)" else "none", "\n")
  cat("##\n\n")

  hyperPar <- NULL
  hyperPar$tau <- tau

  samplerPar <- NULL
  samplerPar$niter <- niter
  samplerPar$burnin <- burnin
  samplerPar$thin <- thin
  samplerPar$monitor <- monitor
  samplerPar$nonDecomp <- nonDecomp
  samplerPar$alpha <- alpha
  samplerPar$probAddDel <- probAddDel
  samplerPar$probAdd <- probAdd
  samplerPar$probMix <- probMix

  if (length(EVgamma) == 2) {
    samplerPar$geomMean <- geomMean
  } else {
    samplerPar$geomMean <- max(1, round(geomMean * p))
  }

  samplerPar$GPar$burnin <- 0
  samplerPar$GPar$niter <- graphParNiter
  samplerPar$BDgraphPar$burnin <- 0
  samplerPar$BDgraphPar$niter <- graphParNiter
  samplerPar$BDgraphPar$cores <- 1

  ########## Creating matrices to store MCMC output ##########

  gammaPropSave <- matrix(NA, niter, p * m,
                          dimnames = list(paste0("iter", seq_len(niter)),
                                          apply(expand.grid(x = colnames_X, y = colnames_Y), 1, paste, collapse = ",")))
  saved_iters <- seq(thin, niter, by = thin)
  saved_iters <- saved_iters[saved_iters > burnin]
  n_save <- length(saved_iters)

  BSave <- matrix(NA, n_save, p * m,
                  dimnames = list(paste0("iter", saved_iters),
                                  apply(expand.grid(x = colnames_X, y = colnames_Y), 1, paste, collapse = ",")))
  GSave <- RSave <- array(NA, c(m, m, n_save),
                          dimnames = list(colnames_Y, colnames_Y,
                                          paste0("iter", saved_iters)))
  DSave <- matrix(NA, m, n_save,
                  dimnames = list(colnames_Y,
                                  paste0("iter", saved_iters)))

  ########## Missing values ##########

  missC <- any(is.na(Y))

  NA_Y <- vector("list", m)
  for (k in seq_len(m)) NA_Y[[k]] <- which(!is.na(Y[, k]))

  ########## Computing p-values needed for gamma proposal (Gaussian responses only) ##########

  pStar <- p
  pval  <- matrix(NA, pStar, m)

  for (j in seq_len(pStar))
    for (k in seq_len(m)) {
      fit <- lm(Y[, k] ~ 0 + X[, j])
      pval[j, k] <- summary(fit)$coefficients[1, 4]
    }

  samplerPar$pval <- pval
  samplerPar$mlogpval <- -log10(samplerPar$pval)

  ########## Beta-binomial prior gamma ##########

  if (length(EVgamma) == 2)
  {
    Eqg <- EVgamma[1]; Varqg <- EVgamma[2]
    Epi <- Eqg / pStar
    betaMean <- Epi
    betaVar <- (Varqg - pStar * Epi * (1 - pStar * Epi)) / (pStar * (pStar - 1) * Epi)
    hyperPar$aPi <- (betaMean * betaVar - betaMean) / (betaMean - betaVar)
    hyperPar$bPi <- hyperPar$aPi * (1 - betaMean) / betaMean

    if (hyperPar$aPi < 0) { hyperPar$aPi <- Epi; hyperPar$bPi <- NA }
  } else {
    hyperPar$aPi <- EVgamma
    hyperPar$bPi <- NA
  }

  ########## Initial values gamma ##########

  gammaCurr <- rep(0, p * m)
  for (kk in 0:(m - 1))
  {
    thres <- -log10(samplerPar$alpha / pStar)
    gammaCurr[which(samplerPar$mlogpval[, kk + 1] > thres) + kk * p] <- 1
  }

  ########## Initial values decomposable graph, correlation matrix and Beta ##########

  GCurr <- diag(rep(1, m)); diag(GCurr) <- 0
  RCurr <- diag(rep(1, m))
  invRCurr <- solve(RCurr)
  BCurr <- rep(0, p * m)
  BCurr[which(gammaCurr != 0)] <- rnorm(length(which(gammaCurr != 0)), 0, 0.1)
  BMat <- matrix(BCurr, m, p, byrow = TRUE)
  d <- rep(1, m)
  D <- diag(d)
  XB <- X %*% t(BMat)

  invSigma <- diag(1 / d) %*% invRCurr %*% diag(1 / d)
  Sigma <- solve(invSigma)

  ########## Initial values Z ##########

  ZCurr <- (Y - XB) %*% diag(1 / d)
  if (missC) ZCurr[is.na(ZCurr)] <- rnorm(sum(is.na(ZCurr)))

  WCurr <- ZCurr %*% D

  ########## Initial values non-decomposable graph ##########

  BD <- NULL
  if (nonDecomp)
  {
    S0 <- apply_gencov_correction(WCurr, gencov_correction_term)
    capture.output(BD <- mod_BDgraphInit(WCurr, samplerPar, S_override = S0))
    invSigma <- BD$last_K
    Sigma <- solve(invSigma)
    d <- sqrt(diag(Sigma))
    RCurr <- diag(1 / d) %*% Sigma %*% diag(1 / d)
    invRCurr <- diag(d) %*% invSigma %*% diag(d)
    D <- diag(d)
    ZCurr <- WCurr %*% diag(1 / d)
  } else {
    GCurr <- diag(m)
  }

  ########## Starting MCMC ##########

  countIter <- 0
  gencov_YY_delta_max <- NULL
  pb <- txtProgressBar(min = 0, max = niter, style = 3)

  for (iter in seq_len(niter))
  {
    in_burnin <- iter <= burnin   # PD-violation warnings are suppressed during burn-in: those
                                  # draws are discarded from the posterior anyway, so flagging
                                  # them just adds noise -- see project memory "MR2 gencov
                                  # correction taxonomy" / CardioNHS diagnostic run, 2026-08-13
    Latent <- BVS(Y, NA_Y, X, XB, gammaCurr, BCurr, ZCurr, RCurr, invRCurr, d, hyperPar, samplerPar,
                  Xi_XX_correction, Xi_XY_correction, Xcross_trace_full, in_burnin)

    gammaProp <- Latent[[1]]
    gammaCurr <- Latent[[2]]
    BCurr     <- Latent[[3]]
    ZCurr     <- Latent[[4]]
    XB        <- Latent[[5]]

    WCurr <- ZCurr %*% D

    S <- apply_gencov_correction(WCurr, gencov_correction_term, in_burnin)
    if (!is.null(attr(S, "delta")))
      gencov_YY_delta_max <- max(gencov_YY_delta_max, attr(S, "delta"))

    if (nonDecomp) {
      capture.output(
      BD <- mod_BDgraph(data = WCurr, g.start = BD$last_graph, K.start = BD$last_K, samplerPar, S_override = S))
      invSigma <- BD$last_K
      Sigma <- solve(invSigma + diag(rep(10^(-10)), m))
      GCurr <- BD$last_graph
    } else {
      GCurr <- Sample_G(WCurr, GCurr, samplerPar)
      HIW <- Sim_HIW(GCurr, S + diag(rep(1, m)), n + 2)
      Sigma <- HIW[[1]]
      invSigma <- HIW[[2]]
    }

    d <- sqrt(diag(Sigma))
    RCurr <- diag(1 / d) %*% Sigma %*% diag(1 / d)
    invRCurr <- diag(d) %*% invSigma %*% diag(d)
    D <- diag(d)
    ZCurr <- WCurr %*% diag(1 / d)

    gammaPropSave[iter, ] <- gammaProp

    if (iter > burnin && iter %% thin == 0)
    {
      countIter <- countIter + 1
      BSave[countIter, ] <- BCurr
      GSave[, , countIter] <- GCurr
      RSave[, , countIter] <- RCurr
      DSave[, countIter] <- d
    }
    if (iter %% monitor == 0) setTxtProgressBar(pb, iter)
  }

  setTxtProgressBar(pb, niter)
  close(pb)
  cat("\n")

  DSave <- t(DSave)

  ########## Gamma proposal parameters ##########

  samplerPar$gammaPropMean <- matrix(colMeans(gammaPropSave), p, m)
  colnames(samplerPar$gammaPropMean) <- colnames_Y
  rownames(samplerPar$gammaPropMean) <- colnames_X
  colnames(samplerPar$pval) <- colnames_Y
  rownames(samplerPar$pval) <- colnames_X
  colnames(samplerPar$mlogpval) <- colnames_Y
  rownames(samplerPar$mlogpval) <- colnames_X

  ########## Posterior MCMC ##########

  digits <- 3
  postMean <- NULL
  postMean$gamma <- display_round(matrix(colMeans(abs(BSave) > 0), p, m), digits)
  postMean$theta <- display_round(matrix(colMeans(BSave), p, m), digits)
  postMean$G <- display_round(apply(GSave, c(1, 2), mean), digits)
  postMean$R <- display_round(apply(RSave, c(1, 2), mean), digits)
  postMean$D <- display_round(colMeans(DSave), digits)

  colnames(postMean$gamma) <- colnames_Y; rownames(postMean$gamma) <- colnames_X
  colnames(postMean$theta) <- colnames_Y; rownames(postMean$theta) <- colnames_X
  colnames(postMean$G) <- colnames_Y; rownames(postMean$G) <- colnames_Y
  colnames(postMean$R) <- colnames_Y; rownames(postMean$R) <- colnames_Y
  names(postMean$D) <- colnames_Y

  correctionPar <- list(LD_used = LD_applied, LD_pop = if (LD_applied && !is.null(snp_ids)) LD_pop else NULL,
                        LD_delta = LD_delta, gencov_used = gencov_applied,
                        gencov_YY_delta_max = gencov_YY_delta_max,
                        gencov_XX_delta_max = NULL,   # not yet tracked -- BVS()'s return contract
                        gencov_XY_delta_max = NULL)   # would need extending to surface these; see task list

  opt <- list(seed = seed, LD_matrix = LD_matrix, LD_applied = LD_applied, gencov_applied = gencov_applied,
             correctionPar = correctionPar)

  endTime <- Sys.time()
  timeMR2 <- paste0(display_round(as.numeric(difftime(endTime, startTime, units = "min")), digits = 3), "m")

  list(theta = BSave, G = GSave, R = RSave, D = DSave,
      postMean = postMean, timeMR2 = timeMR2,
      hyperPar = hyperPar, samplerPar = samplerPar, opt = opt)
}


########## BVS (Gaussian-only) ##########

BVS <- function(Y, NA_Y, X, XB, gammaCurr, BCurr, ZCurr, RCurr, invRCurr, d, hyperPar, samplerPar,
                Xi_XX_correction = NULL, Xi_XY_correction = NULL, Xcross_trace_full = NULL,
                suppress_message = FALSE)
{
  mlogpval <- samplerPar$mlogpval
  aPi <- hyperPar$aPi
  bPi <- hyperPar$bPi
  tau <- hyperPar$tau

  n <- nrow(Y); m <- ncol(Y); p <- ncol(X)
  pStar <- p
  ind <- seq_len(m)

  gammaProp <- rep(0, length(gammaCurr))
  ZTilde <- ZCurr + XB

  for (k in seq_len(m))
  {
    NAInd <- NA_Y[[k]]
    start <- (k - 1) * p + 1
    end   <- k * p
    gammaInd <- which(gammaCurr[start:end] > 0)

    ########## Proposing gamma ##########

    gammaPropList <- Sample_gamma(gammaCurr[start:end], pStar, mlogpval[, k], samplerPar)
    loggammaPropListRatio <- gammaPropList[[2]]
    gammaStar <- gammaPropList[[1]]

    if (length(gammaStar) > 0) {
      setOne  <- gammaStar + (k - 1) * p
      setZero <- (start:end)[-gammaStar]
    } else {
      setOne  <- NULL
      setZero <- start:end
    }

    if (!is.na(bPi)) {
      logpriorgammaRatio <- lbeta(length(gammaStar) + aPi, pStar - length(gammaStar) + bPi) -
                            lbeta(sum(gammaCurr[start:end]) + aPi, pStar - sum(gammaCurr[start:end]) + bPi)
    } else {
      logpriorgammaRatio <- dbinom(length(gammaStar), pStar, aPi, log = TRUE) -
                            dbinom(sum(gammaCurr[start:end]), pStar, aPi, log = TRUE)
    }

    if (length(gammaInd) > 0) {
      Xgamma  <- as.matrix(X[, gammaInd])
      tXgamma <- t(Xgamma)
    } else {
      Xgamma  <- matrix(0, n, 1)
      tXgamma <- t(Xgamma)
    }

    if (length(gammaStar) > 0) {
      XgammaStar  <- as.matrix(X[, gammaStar])
      tXgammaStar <- t(XgammaStar)
    } else {
      XgammaStar  <- matrix(0, n, 1)
      tXgammaStar <- t(XgammaStar)
    }

    ########## Proposing Beta (Gaussian conjugate update) ##########

    RR     <- RCurr[k, -k, drop = FALSE] %*% solve(RCurr[-k, -k])
    condSD <- sqrt(max(RCurr[k, k] - RR %*% RCurr[-k, k], .Machine$double.eps))
    condMu <- drop(RR %*% t(ZCurr[, -k, drop = FALSE]))   # length-n; precomputed once per k (efficiency: does not depend on i)

    ZTilde[, k] <- d[k] * ZCurr[, k] + XB[, k]
    const <- invRCurr[k, k] / (d[k]^2)
    c_vec <- invRCurr[k, ] / (d[k] * d)     # length m; c_vec[k] == const. Exposure-outcome
                                             # (Xi_XY) correction weights -- see project memory
                                             # "MR2 gencov correction taxonomy": t(Xgamma)%*%V_k
                                             # for the CORRECTED V_k equals the existing (raw)
                                             # t(Xgamma)%*%V_k minus Xi_XY_correction[gamma,]%*%c_vec,
                                             # so the correction is additive and needs no change
                                             # to ZTilde/T_k themselves
    T_k   <- rep(0, n)
    for (kk in ind[-k]) T_k <- T_k + ZCurr[, kk] * invRCurr[k, kk] / d[k]

    ## T_k = sum_{l != k} c_vec[l] * (y_l - X B_l), so t(Xgamma) %*% T_k contains
    ## -sum_{l != k} c_vec[l] * t(Xgamma) %*% X %*% B_l, a cross-product of the exposures with themselves.
    ## Like the exposure-exposure term of Q (apply_XX_correction()), it carries the exposure noise Xi_XX, which must be
    ## removed from it too: t(Xgamma) %*% X -> (t(Xgamma) %*% X - Xi_XX[gamma, ]). Leaving it out makes the diagonal blocks of the
    ## implied joint precision of (B_1, ..., B_m) use the corrected Gram matrix while the links between outcomes use the raw one,
    ## so that the outcomes can feed each other and, with large exposure-exposure overlap, every exposure is selected for
    ## several outcomes. See MR2plus_Derivation_LD_SampleOverlap.pdf (section on the exposure-side corrections). Zero when gencov is not supplied.
    coupCorr <- function(idx) {
      if (is.null(Xi_XX_correction) || length(idx) == 0) return(0)
      s <- rep(0, length(idx))
      for (kk in ind[-k]) s <- s + c_vec[kk] * drop(Xi_XX_correction[idx, , drop = FALSE] %*% BCurr[((kk - 1) * p + 1):(kk * p)])
      as.matrix(s)
    }

    xyCorrStar <- if (!is.null(Xi_XY_correction) && length(gammaStar) > 0)
      as.matrix(Xi_XY_correction[gammaStar, , drop = FALSE] %*% c_vec) else matrix(0, max(length(gammaStar), 1), 1)
    xyCorrInd  <- if (!is.null(Xi_XY_correction) && length(gammaInd) > 0)
      as.matrix(Xi_XY_correction[gammaInd, , drop = FALSE] %*% c_vec) else matrix(0, max(length(gammaInd), 1), 1)

    if (length(gammaStar) > 1) {
      Q    <- diag(rep(1 / tau, length(gammaStar))) +
              const * apply_XX_correction(crossprod(XgammaStar), gammaStar, Xi_XX_correction, Xcross_trace_full, suppress_message)
      invQ <- solve(Q)
    } else {
      Q    <- as.matrix(1 / tau) +
              const * apply_XX_correction(crossprod(XgammaStar), gammaStar, Xi_XX_correction, Xcross_trace_full, suppress_message)
      invQ <- solve(Q)
    }
    muProp <- invQ %*% (tXgammaStar %*% (const * ZTilde[, k] + T_k) - xyCorrStar + coupCorr(gammaStar))

    if (length(gammaInd) > 1) {
      Q_OLD    <- diag(rep(1 / tau, length(gammaInd))) +
                  const * apply_XX_correction(crossprod(Xgamma), gammaInd, Xi_XX_correction, Xcross_trace_full, suppress_message)
      invQ_OLD <- solve(Q_OLD)
    } else {
      Q_OLD    <- as.matrix(1 / tau) +
                  const * apply_XX_correction(crossprod(Xgamma), gammaInd, Xi_XX_correction, Xcross_trace_full, suppress_message)
      invQ_OLD <- solve(Q_OLD)
    }
    muProp_OLD <- invQ_OLD %*% (tXgamma %*% (const * ZTilde[, k] + T_k) - xyCorrInd + coupCorr(gammaInd))
    BProp <- mvrnorm(1, muProp, invQ)

    XBProp <- if (length(gammaStar) > 0) (as.matrix(X[, gammaStar]) %*% BProp)[, 1] else rep(0, n)

    ########## Updating Beta and gamma ##########

    gammaProp[setOne]  <- 1
    gammaProp[setZero] <- 0

    likeHolmes     <- -0.5 * determinant(Q_OLD, logarithm = TRUE)$modulus +
                       0.5 * t(muProp_OLD) %*% Q_OLD %*% as.matrix(muProp_OLD) -
                       0.5 * length(gammaInd) * log(tau)
    likeHolmesProp <- -0.5 * determinant(Q, logarithm = TRUE)$modulus +
                       0.5 * t(muProp) %*% Q %*% as.matrix(muProp) -
                       0.5 * length(gammaStar) * log(tau)
    logAccRatio <- likeHolmesProp - likeHolmes + loggammaPropListRatio + logpriorgammaRatio

    if (log(runif(1)) < logAccRatio)
    {
      if (length(gammaStar) > 0) {
        BCurr[setOne] <- BProp
        gammaCurr[setOne] <- 1
      }
      gammaCurr[setZero] <- 0
      BCurr[setZero] <- 0
      XB[, k] <- XBProp
    }

    ########## Updating Z latent variable (vectorised: conditional mean/sd don't depend on i) ##########

    obsInd  <- NAInd
    missInd <- setdiff(seq_len(n), obsInd)

    if (length(obsInd) > 0)  ZCurr[obsInd,  k] <- (Y[obsInd, k] - XB[obsInd, k]) / d[k]
    if (length(missInd) > 0) ZCurr[missInd, k] <- rnorm(length(missInd), condMu[missInd], condSD)
  }

  list(gammaProp, gammaCurr, BCurr, ZCurr, XB)
}


# CORRECTED (2026-11-06): the original proposal had a 0-based draw used as a 1-based index (no-op proposals), a wrong reverse position for deletions, missing factors for the
# forced moves and an ill-defined swap, so the reported proposal ratio was not the true ratio. See Departures_from_BVS4GCR (BayesCopReg, Article_2/Documents).

########## Sample_gamma ##########

# Proposal for the inclusion vector of one response (add / delete / swap moves; the position of the predictor to add is drawn from a mixture of a uniform and a
# truncated geometric distribution on the ranking of the excluded predictors). Returns the proposed set, the log of q(gamma | gamma*) / q(gamma* | gamma)
# and the type of move. The proposal probabilities are computed exactly, including the forced moves at the boundaries (empty and full model) and the position of
# the reverse move in the ranking of the NEW model, so that the Metropolis-Hastings ratio is exact.

Sample_gamma <- function(gammaCurr, p, mlogpval, samplerPar)
{
  probAddDel <- samplerPar$probAddDel
  probAdd <- samplerPar$probAdd
  probMix <- samplerPar$probMix
  geomMean <- samplerPar$geomMean

  ord <- sort(mlogpval, decreasing = TRUE, index.return = TRUE)$ix      # predictors from the strongest to the weakest univariable evidence
  setOne <- which(gammaCurr != 0)
  pgam <- length(setOne)

  # probability of each type of move at a model with q included predictors
  pAdd <- function(q) if (q >= p) 0 else if (q == 0) 1 else probAddDel * probAdd
  pDel <- function(q) if (q == 0) 0 else if (q >= p) 1 else probAddDel * (1 - probAdd)
  pSwap <- function(q) if (q == 0 || q >= p) 0 else 1 - probAddDel
  # position (1-based) of predictor j among the excluded predictors of the model 'set', in the order 'ord'
  posExcl <- function(j, set) which(setdiff(ord, set) == j)

  u <- runif(1)

  if (pgam == 0)
  {
    moveType <- "add"
  } else if (pgam == p) {
    moveType <- "delete"
  } else if (u < probAddDel) {
    moveType <- if (runif(1) < probAdd) "add" else "delete"
  } else {
    moveType <- "swap"
  }

  if (moveType == "add")
  {
    r <- Qrnd(p, pgam, probMix, geomMean)
    addJ <- setdiff(ord, setOne)[r]
    setOneProp <- c(setOne, addJ)
    qFwd <- log(pAdd(pgam)) + log(Qpdf(r, p, pgam, probMix, geomMean))
    qRev <- log(pDel(pgam + 1)) - log(pgam + 1)
  }

  if (moveType == "delete")
  {
    delJ <- setOne[sample.int(pgam, 1)]
    setOneProp <- setdiff(setOne, delJ)
    qFwd <- log(pDel(pgam)) - log(pgam)
    qRev <- log(pAdd(pgam - 1)) + log(Qpdf(posExcl(delJ, setOneProp), p, pgam - 1, probMix, geomMean))
  }

  if (moveType == "swap")
  {
    r <- Qrnd(p, pgam, probMix, geomMean)
    addJ <- setdiff(ord, setOne)[r]
    delJ <- setOne[sample.int(pgam, 1)]
    setOneProp <- c(setdiff(setOne, delJ), addJ)
    qFwd <- log(pSwap(pgam)) + log(Qpdf(r, p, pgam, probMix, geomMean)) - log(pgam)
    qRev <- log(pSwap(pgam)) + log(Qpdf(posExcl(delJ, setOneProp), p, pgam, probMix, geomMean)) - log(pgam)
  }

  setOneProp <- sort(setOneProp)
  list(setOneProp, qRev - qFwd)
}

########## Qrnd ##########

# Position (1, ..., p - pgam) of the excluded predictor to add: with probability u uniform, otherwise a geometric distribution (mean geomMean) truncated to 1, ..., p - pgam
Qrnd <- function(p, pgam, u, geomMean)
{
  m <- p - pgam

  if (runif(1) < u)
  {
    r <- sample.int(m, 1)
  } else {
    r <- 1 + qgeom(runif(1) * pgeom(m - 1, 1 / geomMean), 1 / geomMean)
  }

  return(r)
}

########## Qpdf ##########

Qpdf <- function(r, p, pgam, u, geomMean)
{
  m <- p - pgam
  ff <- u * (1 / m) + (1 - u) * (dgeom(r - 1, 1 / geomMean) / pgeom(m - 1, 1 / geomMean))

  return(ff)
}


########## Sample_G ##########

#' @title Sample the graphical model for the residual correlation between responses
#' @description Prefers the compiled Rcpp graph-MCMC engine (\code{generate_graph_cpp()}, see
#' \code{src/MR2_graph.cpp}) when available -- profiling shows this loop (chordality checks,
#' running-intersection cliques, junction tree, edge proposal/acceptance) accounts for the large
#' majority of MR2's runtime, since it is called \code{graphParNiter} times per MCMC iteration
#' and is dominated by many small function calls rather than heavy linear algebra: exactly the
#' regime where R's per-call interpreter overhead dominates and Rcpp gives the largest win. Falls
#' back to the pure-R \code{generate_graph_zo()} (identical Metropolis-Hastings target
#' distribution, validated against the Rcpp version on random chordal graphs; only the RNG stream
#' differs) if the package was not compiled with Rcpp/RcppArmadillo support
#' @keywords internal
Sample_G <- function(W, GCurr, samplerPar, delta = 2)
{
  burnin <- samplerPar$GPar$burnin
  niter  <- samplerPar$GPar$niter
  J   <- ncol(W)
  Phi <- diag(rep(1, J))
  WW  <- crossprod(W)

  if (exists("generate_graph_cpp", mode = "function"))
  {
    generate_graph_cpp(GCurr, delta, Phi, nrow(W), WW, burnin, niter)$g_next
  } else {
    generate_graph_zo(GCurr, delta, Phi, nrow(W), WW, burnin, niter)[[1]]
  }
}


########## LD pre-whitening ##########
#' @keywords internal
ld_prewhiten <- function(betaHat_Y, betaHat_X, LD_matrix = NULL, snp_ids = NULL, LD_pop = "EUR")
{
  n <- nrow(betaHat_Y)
  orig_names <- rownames(betaHat_Y)
  kept_idx <- seq_len(n)

  if (is.null(LD_matrix) && !is.null(snp_ids))
  {
    if (!requireNamespace("ieugwasr", quietly = TRUE))
      stop("Package 'ieugwasr' is needed to download LD from 1000 Genomes. ",
           "Install with: install.packages('ieugwasr')")

    cat("Downloading LD matrix from 1000 Genomes (population:", LD_pop, ")...\n")
    LD_raw <- ieugwasr::ld_matrix(variants = snp_ids, with_alleles = FALSE, pop = LD_pop)

    common <- intersect(orig_names, rownames(LD_raw))
    if (length(common) == 0) stop("No overlap between SNP row names of betaHat_Y and the LD reference panel.")
    if (length(common) < n) warning(sprintf("Only %d / %d SNPs found in LD reference panel; subsetting.", length(common), n))

    kept_idx  <- match(common, orig_names)
    betaHat_Y <- betaHat_Y[common, , drop = FALSE]
    betaHat_X <- betaHat_X[common, , drop = FALSE]
    LD_matrix <- LD_raw[common, common]
    n <- length(common)
  }

  if (is.null(LD_matrix))
    return(list(betaHat_Y = betaHat_Y, betaHat_X = betaHat_X, LD_matrix = NULL, Omega_inv = diag(n), kept_idx = kept_idx))

  if (!isSymmetric(unname(LD_matrix)) || nrow(LD_matrix) != n)
    stop("LD_matrix must be a symmetric n x n matrix where n = nrow(betaHat_Y).")
  if (any(abs(diag(LD_matrix) - 1) > 1e-8)) LD_matrix <- cov2cor(LD_matrix)

  ## Linear shrinkage toward the identity (Ledoit-Wolf/Wen & Stephens LD shrinkage family;
  ## same intensity and rationale as MrDAG's .validate_LD()). Bounds the condition number of
  ## LD_matrix, which bounds how large any diagonal entry of solve(LD_matrix) (the per-IV
  ## GLS-whitening weight w_i, reused below for the gencov correction) can get -- severe
  ## SNP-SNP collinearity otherwise inflates those weights by orders of magnitude, which can
  ## make a gencov-corrected sufficient statistic fail to be positive-definite even when
  ## neither the raw statistic nor the gencov correction is malformed on its own. Applied
  ## before the near-singularity check below, which remains as a residual safety net.
  ld_shrinkage <- 0.01
  LD_matrix <- (1 - ld_shrinkage) * LD_matrix + ld_shrinkage * diag(n)
  diag(LD_matrix) <- 1

  LD_delta <- NULL
  ev_min <- min(eigen(LD_matrix, symmetric = TRUE, only.values = TRUE)$values)
  if (ev_min < 1e-6) {
    lambda <- max(0, 1e-4 - ev_min)
    LD_matrix <- cov2cor(LD_matrix + lambda * diag(n))
    message(sprintf("LD matrix regularised: added lambda = %.2e to diagonal.", lambda))
    LD_delta <- lambda
  }

  ## X_w = L^{-1} X, where LD_matrix = L L' (L lower triangular)
  U <- chol(LD_matrix)          # upper triangular, U'U = LD_matrix
  L <- t(U)                     # lower triangular, L L' = LD_matrix
  Omega_inv <- chol2inv(U)      # = LD_matrix^{-1}, reused for the gencov weights w_i

  betaHat_Y_w <- forwardsolve(L, betaHat_Y)
  betaHat_X_w <- forwardsolve(L, betaHat_X)
  rownames(betaHat_Y_w) <- rownames(betaHat_Y)
  rownames(betaHat_X_w) <- rownames(betaHat_X)

  list(betaHat_Y = betaHat_Y_w, betaHat_X = betaHat_X_w, LD_matrix = LD_matrix, Omega_inv = Omega_inv,
       kept_idx = kept_idx, LD_delta = LD_delta)
}


########## Sample-overlap (gencov) correction ##########
## .validate_gencov() ports MrDAG's structure (see MrDAGSuite_copy/R/MrDAG.R,
## .validate_gencov()/.validate_LD()) into MR2plus, extended to cover the FULL trait space
## (exposures + outcomes jointly), not just the m outcomes MR2 0.2.0's gencov covered:
##   (a) a single matrix broadcast to every IV is deliberately not accepted -- unlike MR2
##       0.2.0, which allowed it, this matches MrDAG's rationale (per-IV granularity is
##       needed for any future leave-one-out/bootstrap diagnostics, and there is then only
##       one shape for downstream code to handle)
##   (b) gencov must be a list of n (p+m) x (p+m) matrices, or a (p+m) x (p+m) x n array,
##       in trait order c(colnames_X, colnames_Y) -- exposures first, then outcomes
##   (c) only the OFF-DIAGONAL entries are used: gencov captures cross-trait sample-overlap
##       correlation (entry [a,b], a != b) only. Any diagonal entries supplied are zeroed --
##       per-trait noise variance is a separate, ascertainment-related correction (not
##       implemented here; see project memory "MR2 winner's-curse applicability"), not
##       sample overlap, and is not handled by this argument
## Returns a standardised, diagonal-zeroed (p+m) x (p+m) x n array.
#' @keywords internal
.validate_gencov <- function(gencov, pm_data, n_data, keep_diag_idx = integer(0)) {

  as_array_from_list <- function(lst, pm_data, n_data) {
    if (length(lst) != n_data)
      stop(
        "'gencov' list/array must have one (p+m) x (p+m) matrix per IV (expected ", n_data,
        ", got ", length(lst), ").", call. = FALSE
      )
    arr <- array(0, dim = c(pm_data, pm_data, n_data))
    for (i in seq_len(n_data)) {
      Gi <- lst[[i]]
      if (!is.matrix(Gi) || nrow(Gi) != pm_data || ncol(Gi) != pm_data)
        stop("'gencov[[", i, "]]' is not a ", pm_data, " x ", pm_data, " matrix.", call. = FALSE)
      if (!isSymmetric(unname(Gi), tol = 1e-8))
        stop("'gencov[[", i, "]]' is not symmetric.", call. = FALSE)
      arr[, , i] <- Gi
    }
    arr
  }

  if (is.list(gencov)) {

    gencov <- as_array_from_list(gencov, pm_data, n_data)

  } else if (is.array(gencov) && length(dim(gencov)) == 3L) {

    if (!all(dim(gencov) == c(pm_data, pm_data, n_data)))
      stop(
        "'gencov' array must have dimension c(", pm_data, ", ", pm_data, ", ", n_data, ").",
        call. = FALSE
      )
    for (i in seq_len(n_data))
      if (!isSymmetric(unname(gencov[, , i]), tol = 1e-8))
        stop("'gencov[,,", i, "]' is not symmetric.", call. = FALSE)

  } else {
    stop(
      "'gencov' must be a list of n (p+m) x (p+m) matrices, or a (p+m) x (p+m) x n array, ",
      "in trait order c(colnames(betaHat_X), colnames(betaHat_Y)) -- one matrix per IV; a ",
      "single matrix broadcast to every IV is not accepted.",
      call. = FALSE
    )
  }

  ## Off-diagonal only: zero every trait's own diagonal entry, in every IV slice.
  ## (Re-enabled 2026-08-13, after a deliberate diagnostic run with the diagonal left in --
  ## see project memory "MR2 gencov correction taxonomy": with the diagonal in, the CardioNHS
  ## real-data run produced no post-burn-in PD-violation warning, but the posterior itself was
  ## badly degenerate -- theta in the hundreds and gamma collapsed to 1.0 everywhere -- i.e.
  ## near-singularity without crossing the eigenvalue-floor threshold. Confirms the diagonal
  ## is the actual source of instability, same root cause as MrDAG's own diagonal correction,
  ## and confirms this line needs to stay enabled: MR2plus only ever corrects off-diagonal
  ## sample overlap, per-trait noise variance/ascertainment is out of scope for this argument.)
  ## keep_diag_idx: TEMPORARY diagnostic escape hatch (2026-08-13, follow-up to the diagonal-
  ## included CardioNHS run above) -- lets a caller keep specific traits' own diagonal in, to
  ## isolate WHICH side (exposure vs outcome) drives the instability, rather than all-or-
  ## nothing. Default integer(0) zeroes every diagonal entry, i.e. normal MR2plus behaviour;
  ## not exposed as a real MR2() argument, only used for this one-off comparison.
  diag_idx <- setdiff(seq_len(pm_data), keep_diag_idx)
  for (j in diag_idx) gencov[j, j, ] <- 0

  gencov
}

#' @keywords internal
subset_gencov <- function(gencov, kept_idx)
{
  gencov[, , kept_idx, drop = FALSE]
}

#' @keywords internal
build_gencov_correction <- function(gencov_arr, w_i, dims)
{
  if (is.null(gencov_arr)) return(matrix(0, dims[1], dims[2]))
  correction <- matrix(0, dims[1], dims[2])
  for (i in seq_along(w_i)) correction <- correction + w_i[i] * gencov_arr[, , i]
  correction
}

#' @keywords internal
apply_gencov_correction <- function(WCurr, correction_term, suppress_message = FALSE)
{
  S <- crossprod(WCurr) - correction_term

  ev_min <- min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
  if (ev_min < 1e-6) {
    lambda <- max(0, 1e-4 - ev_min)
    delta_total <- lambda * nrow(S)
    pct <- 100 * delta_total / sum(diag(crossprod(WCurr)))
    S <- S + lambda * diag(nrow(S))
    if (!suppress_message) {
      message(sprintf(
        "[WARNING] Sample-overlap correction produced a NON-POSITIVE-DEFINITE outcome cross-product crossprod(WCurr) (min eigenvalue = %.1f, regularisation added = %.1f -- this is %.0f%% of crossprod(WCurr)'s own diagonal trace, i.e. the raw outcome signal+noise before any correction). A delta this large is NOT numerical noise: it means the subtracted gencov exceeds the actual signal among the outcomes. Treat this run's results as unreliable until the gencov magnitude for the affected outcome(s) is investigated.",
        ev_min, delta_total, pct))
      attr(S, "delta") <- delta_total   # only tracked post-burn-in, matching the message suppression -- burn-in draws are discarded anyway, so their delta isn't informative about the retained posterior's reliability
    }
  }
  S
}

#' @title Exposure-exposure sample-overlap correction for BVS()'s regression precision Q
#' @description Subtracts the (LD-weighted) exposure-exposure gencov correction from a
#' crossprod(X_gamma) submatrix before it enters BVS()'s Gaussian conjugate update, with the
#' same eigenvalue-floor regularisation as apply_gencov_correction(), adapted to this object
#' (the correction enters `crossXX` before `Q`'s own `diag(1/tau)` ridge term is added, so `Q`
#' itself has no automatic positive-definiteness guarantee once this subtraction is
#' introduced -- see project memory "MR2 gencov correction taxonomy" for why)
#' @keywords internal
apply_XX_correction <- function(crossXX, idx, Xi_XX_correction, trace_full, suppress_message = FALSE)
{
  if (is.null(Xi_XX_correction) || length(idx) == 0) return(crossXX)

  block <- Xi_XX_correction[idx, idx, drop = FALSE]
  S <- crossXX - block

  ev_min <- min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
  if (ev_min < 1e-6) {
    lambda <- max(0, 1e-4 - ev_min)
    delta_total <- lambda * length(idx)
    pct <- 100 * delta_total / trace_full
    S <- S + lambda * diag(length(idx))
    if (!suppress_message) {
      message(sprintf(
        "[WARNING] Exposure-exposure sample-overlap correction produced a NON-POSITIVE-DEFINITE exposure cross-product crossprod(X) (min eigenvalue = %.1f, regularisation added = %.1f -- this is %.0f%% of crossprod(X)'s own diagonal trace, i.e. the raw exposure signal+noise before any correction). A delta this large is NOT numerical noise: it means the subtracted Xi_XX exceeds the actual signal among the exposures. Treat this run's results as unreliable until the Xi_XX magnitude for the affected exposure(s) is investigated.",
        ev_min, delta_total, pct))
      attr(S, "delta") <- delta_total
    }
  }
  S
}


########## ripcliques_to_jtree_zo ##########

ripcliques_to_jtree_zo <- function(cliques)
{
  p <- dim(cliques)[1]
  clique_sizes <- colSums(cliques)
  num_cliques <- length(which(clique_sizes != 0))
  score <- rep(0, p)
  jtree <- matrix(0, p, p)
  if (num_cliques >= 2)
  {
    for (i in 2:num_cliques) {
      for (k in 1:(i - 1)) score[k] <- sum(intersect_zo(cliques[, i], cliques[, k]))
      if (max(score) != 0) {
        j <- which(score == max(score))[1]
        jtree[i, j] <- 1; jtree[j, i] <- 1
      }
    }
  }
  jtree
}

########## sepsize_zo ##########

sepsize_zo <- function(cliques, jtree)
{
  p <- dim(cliques)[1]
  sepsize <- matrix(0, p, p)
  clique_sizes <- colSums(cliques)
  num_cliques <- length(which(clique_sizes != 0))
  if (num_cliques >= 1)
  {
    for (i in 1:num_cliques) {
      if ((i + 1) <= num_cliques) {
        for (j in (i + 1):num_cliques) {
          if (jtree[i, j] == 1) {
            sepsize[i, j] <- sum(intersect_zo(cliques[, i], cliques[, j]))
            sepsize[j, i] <- sepsize[i, j]
          }
        }
      }
    }
  }
  sepsize
}

########## reachability_graph ##########

reachability_graph <- function(g)
{
  p <- dim(g)[1]
  A <- g
  reach_graph <- matrix(0, p, p)
  for (i in 1:(p - 1)) { reach_graph <- reach_graph + A; A <- A %*% g }
  reach_graph[reach_graph > 0] <- 1
  reach_graph
}

########## next_edge_candidate ##########

next_edge_candidate <- function(g_current)
{
  p <- max(dim(g_current)[1], dim(g_current)[2])
  iota <- sample(p)
  c(iota[1], iota[2])
}

########## check_edge_delete_zo ##########

check_edge_delete_zo <- function(i, j, cliques)
{
  p <- dim(cliques)[1]
  delete_ok <- 1
  C <- rep(0, p)
  count_cliques <- 0
  clique_sizes <- colSums(cliques)
  num_cliques <- length(which(clique_sizes != 0))
  edge_col_vec <- rep(0, p); edge_col_vec[i] <- 1; edge_col_vec[j] <- 1
  if (num_cliques >= 1)
  {
    for (k in 1:num_cliques) {
      clique_k <- cliques[, k]
      if (sum(intersect_zo(edge_col_vec, clique_k)) == 2) {
        C <- clique_k
        count_cliques <- count_cliques + 1
        if (count_cliques > 1) { delete_ok <- 0; C <- rep(9, 3); break }
      }
    }
  }
  list(delete_ok, C)
}

########## find_clique_containing_zo ##########

find_clique_containing_zo <- function(a, cliques) min(which(cliques[a, ] != 0))

########## neighbours_vertex_zo ##########

neighbours_vertex_zo <- function(g, v_i) g[, v_i]

########## parents_vertex_zo ##########

parents_vertex_zo <- function(g, i)
{
  p <- dim(g)[1]
  ps <- neighbours_vertex_zo(g, i)
  ps[i:p] <- 0
  ps
}

########## check_edge_add_same_component_zo ##########

check_edge_add_same_component_zo <- function(a, b, jtree, sepsize, cliques)
{
  edge_ok <- 0; quit <- 0; fork <- 0
  CASE_same_branch <- 0; CASE_sats_on_b2_branch <- 0; locate_a2 <- 0
  p <- dim(cliques)[1]
  ab_edge_vec <- rep(0, p); ab_edge_vec[a] <- 1; ab_edge_vec[b] <- 1
  index_b <- find_clique_containing_zo(b, cliques)
  index_a <- find_clique_containing_zo(a, cliques)
  index_b2 <- max(c(index_a, index_b))
  if (index_b2 == index_b) { b2 <- b; a2 <- a } else { b2 <- a; a2 <- b }
  index <- index_b2
  next_index <- which(parents_vertex_zo(jtree, index) != 0)
  if ((index_b2 - 1) >= 1)
  {
    for (dummy in 1:(index_b2 - 1)) {
      if (sum(next_index) == 0 & locate_a2 == 0) { CASE_same_branch <- 0; break }
      clique_next_index <- cliques[, next_index]
      if (clique_next_index[a2] == 1 & sum(next_index) != 0) {
        index_a2 <- next_index; locate_a2 <- 1; CASE_same_branch <- 1; break
      }
      index <- next_index
      next_index <- which(parents_vertex_zo(jtree, index) != 0)
    }
  }
  if (CASE_same_branch == 0) index_a2 <- find_clique_containing_zo(a2, cliques)
  clique_a2_int_clique_b2 <- intersect_zo(cliques[, index_a2], cliques[, index_b2])
  s <- sum(clique_a2_int_clique_b2)
  if (s == 0) { edge_ok <- 0; C <- rep(0, p); quit <- 1 }
  if (jtree[index_a2, index_b2] == 1) { edge_ok <- 1; C <- union_zo(ab_edge_vec, clique_a2_int_clique_b2); quit <- 1 }
  if (quit == 0)
  {
    if (CASE_same_branch == 1) {
      bottom <- index_b2
      next_parent_b2 <- which(parents_vertex_zo(jtree, index_b2) != 0)
      while ((sum(next_parent_b2) > 0) & (next_parent_b2 >= index_a2)) {
        if (sepsize[next_parent_b2, bottom] == s) {
          edge_ok <- 1; C <- union_zo(ab_edge_vec, clique_a2_int_clique_b2); quit <- 1; break
        }
        bottom <- next_parent_b2
        next_parent_b2 <- which(parents_vertex_zo(jtree, bottom) != 0)
        if (length(next_parent_b2) == 0) break
      }
    } else {
      ancestors_a2 <- rep(0, index_a2); ancestors_b2 <- rep(0, index_b2)
      ancestors_a2_col_vec <- rep(0, p); ancestors_b2_col_vec <- rep(0, p)
      next_ancestor_a2 <- index_a2; next_ancestor_b2 <- index_b2
      if (index_a2 >= 1) {
        for (count in 1:index_a2) {
          ancestors_a2[count] <- next_ancestor_a2
          ancestors_a2_col_vec[next_ancestor_a2] <- 1
          next_ancestor_a2 <- which(parents_vertex_zo(jtree, next_ancestor_a2) != 0)
          if (sum(next_ancestor_a2) == 0) break
        }
      }
      if (index_b2 >= 1) {
        for (count in 1:index_b2) {
          ancestors_b2[count] <- next_ancestor_b2
          ancestors_b2_col_vec[next_ancestor_b2] <- 1
          next_ancestor_b2 <- which(parents_vertex_zo(jtree, next_ancestor_b2) != 0)
          if (sum(next_ancestor_b2) == 0) break
        }
      }
      fork_set <- intersect_zo(ancestors_a2_col_vec, ancestors_b2_col_vec)
      fork <- max(which(fork_set != 0))
      num_seps_branch_b2 <- length(which(ancestors_b2 > fork))
      if (num_seps_branch_b2 > 0) {
        for (count in 1:num_seps_branch_b2) {
          index_row <- ancestors_b2[count]; index_col <- ancestors_b2[count + 1]
          if (sepsize[index_row, index_col] == s) {
            edge_ok <- 1; C <- union_zo(ab_edge_vec, clique_a2_int_clique_b2)
            quit <- 1; CASE_sats_on_b2_branch <- 1; break
          }
        }
      }
      if (quit == 0 & CASE_sats_on_b2_branch == 0) {
        num_seps_branch_a2 <- length(which(ancestors_a2 > fork))
        if (num_seps_branch_a2 > 0) {
          for (count in 1:num_seps_branch_a2) {
            index_row <- ancestors_a2[count + 1]; index_col <- ancestors_a2[count]
            if (sepsize[index_row, index_col] == s) {
              edge_ok <- 1; C <- union_zo(ab_edge_vec, clique_a2_int_clique_b2); quit <- 1; break
            }
          }
        }
      }
    }
  }
  if (quit == 0) { edge_ok <- 0; C <- NULL }
  list(edge_ok, C)
}

########## next_graph_candidate_zo ##########

next_graph_candidate_zo <- function(g_current, jtree, sepsize, cliques, reach_graph)
{
  g_proposal <- g_current
  CASE_add <- 0; CASE_delete <- 0
  a <- b <- C <- NULL
  while (identical(g_proposal, g_current))
  {
    edge <- next_edge_candidate(g_current)
    i <- edge[1]; j <- edge[2]
    if (g_current[i, j] == 1) {
      ss <- check_edge_delete_zo(i, j, cliques)
      CASE_delete <- ss[[1]]
      if (CASE_delete == 1) { g_proposal[i, j] <- 0; g_proposal[j, i] <- 0; a <- i; b <- j; C <- ss[[2]] }
    } else {
      if (reach_graph[i, j] == 0) {
        CASE_add <- 1; a <- i; b <- j; C <- c(a, b)
        g_proposal[i, j] <- 1; g_proposal[j, i] <- 1
      } else {
        ss <- check_edge_add_same_component_zo(i, j, jtree, sepsize, cliques)
        CASE_add <- ss[[1]]
        if (CASE_add == 1) { a <- i; b <- j; C <- ss[[2]]; g_proposal[i, j] <- 1; g_proposal[j, i] <- 1 }
      }
    }
  }
  list(g_proposal, a, b, C, CASE_add, CASE_delete)
}

########## ln_h_ratio_zo ##########

ln_h_ratio_zo <- function(C, a, b, delta, Phi)
{
  C_nodes <- which(C != 0)
  D <- c(a, b)
  Sq2 <- setdiff(C_nodes, D)
  numSq2 <- length(Sq2)
  delta_star <- delta - 1
  Phi_CC <- rbind(cbind(matrix(Phi[Sq2, Sq2], length(Sq2), length(Sq2)), matrix(Phi[Sq2, D], length(Sq2), length(D))),
                  cbind(matrix(Phi[D, Sq2], length(D), length(Sq2)), matrix(Phi[D, D], length(D), length(D))))
  L <- t(chol(Phi_CC))
  L_DD <- L[c(numSq2 + 1, numSq2 + 2), c(numSq2 + 1, numSq2 + 2)]
  l_aa <- L_DD[1, 1]; l_bb <- L_DD[2, 2]
  ln_top <- (delta_star + numSq2 + 2) * (log(l_aa) + log(l_bb))
  ln_bottom <- (delta_star + numSq2 + 1) / 2 * (log(l_aa^2 * L_DD[2, 1]^2 + l_aa^2 * l_bb^2))
  ln_gam_bit <- -log(2 * sqrt(pi)) + lgamma((delta_star + numSq2 + 1) / 2) - lgamma((delta_star + numSq2 + 2) / 2)
  ln_top - ln_bottom + ln_gam_bit
}

########## generate_graph_zo ##########

generate_graph_zo <- function(g_current, delta, Phi, N, S_N, warmup, iters_to_keep)
{
  p <- max(dim(Phi)[1], dim(Phi)[2])
  iter <- iters_to_keep
  if (iter <= warmup) stop("not enough iterations specified")
  accept_count_sample <- 0
  g_next <- g_current

  for (i in seq_len(iter))
  {
    g_current <- g_next
    ss <- check_chordal(g_current)
    order <- ss[[2]]
    cliques <- chordal_to_ripcliques_zo(g_current, order)
    jtree <- ripcliques_to_jtree_zo(cliques)
    sepsize <- sepsize_zo(cliques, jtree)
    reach_graph <- reachability_graph(g_current)
    u <- runif(1)

    output <- next_graph_candidate_zo(g_current, jtree, sepsize, cliques, reach_graph)
    g_proposal <- output[[1]]; a <- output[[2]]; b <- output[[3]]; C <- output[[4]]
    CASE_add <- output[[5]]; CASE_delete <- output[[6]]

    likelihood_ratio <- 0
    if (CASE_add == 1) {
      ln_likelihood_ratio <- ln_h_ratio_zo(C, a, b, delta, Phi) - ln_h_ratio_zo(C, a, b, delta + N, Phi + S_N)
      likelihood_ratio <- exp(ln_likelihood_ratio)
    } else if (CASE_delete == 1) {
      ln_likelihood_ratio <- ln_h_ratio_zo(C, a, b, delta + N, Phi + S_N) - ln_h_ratio_zo(C, a, b, delta, Phi)
      likelihood_ratio <- exp(ln_likelihood_ratio)
    }

    accept_prob <- min(1, likelihood_ratio)
    if (u <= accept_prob) {
      g_next <- g_proposal
      if (i > warmup) accept_count_sample <- accept_count_sample + 1
    } else {
      g_next <- g_current
    }
  }

  list(g_next, accept_count_sample / iters_to_keep)
}


########## Sim_HIW ##########

Sim_HIW <- function(G, S, n)
{
  TT <- max(dim(G)[1], dim(G)[2])
  cc <- check_chordal(G)
  if (cc[[1]] == 0) stop("graph not decomp")
  order <- cc[[2]]
  cliques <- chordal_to_ripcliques_zo(G, order)
  Tost_Thi_hat <- g_constrain_zo(S, order, cliques)[[1]]
  sigma_identity <- generate_HIW_g_delta_identity_zo(G, cliques, n)[[1]]
  mysigma <- transform_g_conditional_HIW_no_mcs_zo(sigma_identity, G, cliques, n, diag(rep(1, TT)), Tost_Thi_hat)
  list(mysigma[[1]], mysigma[[2]])
}

########## setdiff_zo ##########

setdiff_zo <- function(a1, a2)
{
  b <- a1 - a2
  if (length(b) > 0) for (j in seq_along(b)) if (b[j] < 0) b[j] <- a1[j]
  b
}

########## setdiag ##########

setdiag <- function(M, v) { diag(M) <- v; M }

########## neighbours_vertex_cell ##########

neighbours_vertex_cell <- function(G, i) which(G[i, ] != 0)

########## union_zo ##########

union_zo <- function(v1, v2)
{
  b <- v1 + v2
  if (length(b) > 0) for (j in seq_along(b)) if (b[j] > 1) b[j] <- 1
  b
}

########## intersect_zo ##########

intersect_zo <- function(a1, a2) a1 * a2

########## check_chordal ##########

check_chordal <- function(g)
{
  g <- setdiag(g, 1)
  p <- dim(g)[1]
  order <- rep(0, p)
  chordal <- 1
  numbered <- 1
  order[1] <- 1
  for (i in 2:p)
  {
    capU <- setdiff(1:p, numbered)
    score <- rep(0, length(capU))
    if (length(capU) > 0)
      for (u_i in seq_along(capU)) score[u_i] <- length(intersect(neighbours_vertex_cell(g, capU[u_i]), numbered))
    u <- capU[which(score == max(score))[1]]
    numbered <- c(numbered, u)
    order[i] <- u
    pa <- intersect(neighbours_vertex_cell(g, u), order[1:(i - 1)])
    if (!identical(matrix(g[pa, pa], length(pa), length(pa)), matrix(1, length(pa), length(pa)))) { chordal <- 0; break }
  }
  list(chordal, order)
}

########## chordal_to_ripcliques_zo ##########

chordal_to_ripcliques_zo <- function(G, order)
{
  p <- dim(G)[1]
  pa <- matrix(0, p, p)
  num_pa <- rep(0, p)
  for (i in 2:p) {
    v <- order[i]
    pre_v <- rep(0, p); pre_v[order[1:(i - 1)]] <- 1
    pa_i <- intersect_zo(neighbours_vertex_zo(G, v), pre_v)
    num_pa[i] <- length(which(pa_i != 0))
    pa[, v] <- pa_i
  }
  ladder <- rep(0, p)
  for (i in 1:p) if ((i == p) | (sum(pa[, order[i]]) >= sum(pa[, order[i + 1]]))) ladder[i] <- order[i]
  cliques <- matrix(0, p, p)
  idx <- 0
  for (i in 1:p) {
    if (ladder[i] != 0) {
      v_col_i <- rep(0, p); v_col_i[ladder[i]] <- 1
      idx <- idx + 1
      cliques[, idx] <- union_zo(v_col_i, pa[, ladder[i]])
    }
  }
  cliques
}

########## seps_resids_hists_zo ##########

seps_resids_hists_zo <- function(cliques)
{
  p <- dim(cliques)[1]
  num_cliques <- max(which(colSums(cliques) != 0))
  seps <- matrix(0, p, p)
  resids <- hists <- matrix(0, p, p)
  hists[, 1] <- cliques[, 1]
  if (num_cliques >= 2) {
    for (index in 2:num_cliques) {
      hists[, index] <- union_zo(cliques[, index], hists[, index - 1])
      seps[, index] <- intersect_zo(cliques[, index], hists[, index - 1])
      resids[, index] <- setdiff_zo(cliques[, index], hists[, index - 1])
    }
  }
  list(seps, resids, hists)
}

########## generate_HIW_g_delta_identity_zo ##########

generate_HIW_g_delta_identity_zo <- function(g, cliques, delta)
{
  num_cliques <- max(which(colSums(cliques) != 0))
  ss <- seps_resids_hists_zo(cliques)
  residuals <- ss[[2]]
  num_Rj <- rep(0, num_cliques)
  p <- max(dim(g)[1], dim(g)[2])
  perfect_order <- rep(0, p)
  c_1 <- which(cliques[, 1] != 0)
  perfect_order[1:length(c_1)] <- c_1
  index_finish <- length(c_1)
  if (num_cliques >= 2) {
    for (j in 2:num_cliques) {
      Rj <- which(residuals[, j] != 0)
      num_Rj[j] <- length(Rj)
      index_start <- index_finish + 1
      index_finish <- index_start + num_Rj[j] - 1
      perfect_order[index_start:index_finish] <- Rj
    }
  }
  rev_perf <- rev(perfect_order)
  g_rev_perf <- g[rev_perf, rev_perf]
  Psi <- matrix(0, p, p)
  for (i in 1:p) {
    if (i == p) {
      Psi[p, p] <- rchisq(1, df = delta)^0.5
    } else {
      nu_i <- sum(g_rev_perf[i, (i + 1):p])
      Psi[i, i] <- rchisq(1, df = delta + nu_i)^0.5
    }
  }
  for (i in 1:(p - 1)) for (j in (i + 1):p) Psi[i, j] <- if (g_rev_perf[i, j] == 0) 0 else rnorm(1)

  K_rev_perf <- t(Psi) %*% Psi
  sigma_id_rev_perf <- solve(K_rev_perf)
  inverse_permute <- match(seq_len(p), rev_perf)
  K_id <- K_rev_perf[inverse_permute, inverse_permute]
  sigma_id <- sigma_id_rev_perf[inverse_permute, inverse_permute]
  list(sigma_id, K_id, sigma_id_rev_perf, K_rev_perf)
}

########## g_constrain_zo ##########

g_constrain_zo <- function(B, order, cliques)
{
  p <- dim(B)[1]
  seps <- seps_resids_hists_zo(cliques)[[1]]
  num_cliques <- max(which(colSums(cliques) != 0))
  sum_big_K_cliques <- sum_big_K_seps <- matrix(0, p, p)
  if (num_cliques >= 1) {
    for (j in 1:num_cliques) {
      cj <- which(cliques[, j] != 0)
      big_Kj <- matrix(0, p, p)
      big_Kj[cj, cj] <- solve(B[cj, cj])
      sum_big_K_cliques <- sum_big_K_cliques + big_Kj
    }
    for (j in 1:num_cliques) {
      sj <- which(seps[, j] != 0)
      big_Kj <- matrix(0, p, p)
      if (length(sj) > 0) big_Kj[sj, sj] <- solve(B[sj, sj])
      sum_big_K_seps <- sum_big_K_seps + big_Kj
    }
  }
  K_hat <- sum_big_K_cliques - sum_big_K_seps
  B_hat <- solve(K_hat + diag(rep(1e-8, dim(K_hat)[2])))
  list(B_hat, K_hat)
}

########## transform_g_conditional_HIW_no_mcs_zo ##########

transform_g_conditional_HIW_no_mcs_zo <- function(sigma_B, g, cliques, delta, B, D)
{
  p <- dim(g)[1]
  num_cliques <- max(which(colSums(cliques) != 0))
  ss <- seps_resids_hists_zo(cliques)
  seps <- ss[[1]]; residuals <- ss[[2]]
  num_Cj <- num_Sj <- num_Rj <- rep(0, num_cliques)
  num_Cj[1] <- sum(cliques[, 1])
  perfect_order <- rep(0, p)
  perfect_order[1:num_Cj[1]] <- which(cliques[, 1] != 0)
  index_finish <- num_Cj[1]
  if (num_cliques >= 2) {
    for (j in 2:num_cliques) {
      Rj <- which(residuals[, j] != 0)
      Sj <- which(seps[, j] != 0)
      num_Cj[j] <- length(which(cliques[, j] != 0))
      num_Rj[j] <- length(Rj); num_Sj[j] <- length(Sj)
      index_start <- index_finish + 1
      index_finish <- index_start + num_Rj[j] - 1
      perfect_order[index_start:index_finish] <- Rj
    }
  }
  rev_perf <- rev(perfect_order)
  g_rev_perf <- g[rev_perf, rev_perf]
  B_rev_perf <- B[rev_perf, rev_perf]
  D_rev_perf <- D[rev_perf, rev_perf]
  sigma_B_rev_perf <- sigma_B[rev_perf, rev_perf]
  choleskyK_B <- chol(solve(sigma_B_rev_perf))
  c1 <- num_Cj[1]
  indexC1_in_Upsilon_D <- (p - c1 + 1):p
  Upsilon_D <- matrix(0, p, p)
  B_1 <- B_rev_perf[indexC1_in_Upsilon_D, indexC1_in_Upsilon_D]
  Q_1 <- chol(solve(B_1))
  D_1 <- D_rev_perf[indexC1_in_Upsilon_D, indexC1_in_Upsilon_D]
  P_1 <- chol(solve(D_1))
  O_1 <- solve(Q_1) %*% P_1
  Upsilon_D[indexC1_in_Upsilon_D, indexC1_in_Upsilon_D] <- choleskyK_B[indexC1_in_Upsilon_D, indexC1_in_Upsilon_D] %*% O_1

  if (num_cliques >= 2) {
    for (j in 2:num_cliques) {
      cj <- num_Cj[j]
      Rj <- which(residuals[, j] != 0); rj <- num_Rj[j]
      Sj <- which(seps[, j] != 0); sj <- num_Sj[j]
      indexRj_in_Upsilon_D <- if (rj > 0) sort(match(Rj, rev_perf)) else integer(0)
      indexSj_in_Upsilon_D <- if (sj > 0) sort(match(Sj, rev_perf)) else integer(0)
      indexCj_in_Upsilon_D <- c(indexRj_in_Upsilon_D, indexSj_in_Upsilon_D)

      B_j <- B_rev_perf[indexCj_in_Upsilon_D, indexCj_in_Upsilon_D]
      Q_j <- chol(solve(B_j))
      D_j <- D_rev_perf[indexCj_in_Upsilon_D, indexCj_in_Upsilon_D]
      P_j <- chol(solve(D_j))
      O_j <- solve(Q_j) %*% P_j

      indexRj_inOj <- if (rj > 0) 1:rj else NULL
      indexSj_inOj <- if ((rj + 1) <= cj) (rj + 1):cj else NULL

      Upsilon_D[indexRj_in_Upsilon_D, indexRj_in_Upsilon_D] <-
        as.matrix(choleskyK_B[indexRj_in_Upsilon_D, indexRj_in_Upsilon_D]) %*% as.matrix(O_j[indexRj_inOj, indexRj_inOj])
      Upsilon_D[indexRj_in_Upsilon_D, indexSj_in_Upsilon_D] <-
        as.matrix(choleskyK_B[indexRj_in_Upsilon_D, indexRj_in_Upsilon_D]) %*% O_j[indexRj_inOj, indexSj_inOj] +
        choleskyK_B[indexRj_in_Upsilon_D, indexSj_in_Upsilon_D] %*% as.matrix(O_j[indexSj_inOj, indexSj_inOj])
    }
  }
  K_D_rev_perf <- t(Upsilon_D) %*% Upsilon_D
  sigma_D_rev_perf <- solve(K_D_rev_perf)
  inverse_permute <- match(seq_len(p), rev_perf)
  K_D <- K_D_rev_perf[inverse_permute, inverse_permute]
  sigma_D <- sigma_D_rev_perf[inverse_permute, inverse_permute]
  list(sigma_D, K_D)
}


########## mod_BDgraphInit ##########

mod_BDgraphInit <- function(data, samplerPar,
                            n = NULL, not.cont = NULL, df.prior = 2, g.prior = 0.5,
                            threshold = 1e-08, S_override = NULL)
{
  burnin <- samplerPar$BDgraphPar$burnin
  niter <- samplerPar$BDgraphPar$niter
  cores <- samplerPar$BDgraphPar$cores

  if (niter < burnin) stop("Number of iterations must be higher than the burn-in")

  burnin <- floor(burnin)
  cores <- BDgraph::get_cores(cores = cores)
  list_S_n_p <- BDgraph::get_S_n_p(data = data, method = "ggm", n = n, not.cont = not.cont)
  S <- if (!is.null(S_override)) S_override else list_S_n_p$S   # gencov-corrected sufficient statistic when supplied
  n <- list_S_n_p$n
  p <- list_S_n_p$p
  colnames_data <- list_S_n_p$colnames_data
  b <- df.prior
  b_star <- b + n
  D <- diag(p)
  Ds <- D + S
  Ts <- chol(solve(Ds))
  g_prior <- BDgraph::get_g_prior(g.prior = g.prior, p = p)
  G <- BDgraph::get_g_start(g.start = "empty", g_prior = g_prior, p = p)
  G[g_prior == 1] <- 1
  G[g_prior == 0] <- 0
  G[lower.tri(G, diag = TRUE)] <- 0
  G <- G + t(G)
  K <- BDgraph::get_K_start(G = G, g.start = "empty", Ts = Ts, b_star = b_star, threshold = threshold)
  p_links <- K_hat <- matrix(0, p, p)

  invisible(capture.output(
  result <- .C("ggm_bdmcmc_ma", as.integer(niter), as.integer(burnin),
               G = as.integer(G), as.double(g_prior), as.double(Ts),
               K = as.double(K), as.integer(p), as.double(threshold),
               K_hat = as.double(K_hat), p_links = as.double(p_links),
               as.integer(b), as.integer(b_star), as.double(Ds), as.integer(niter), PACKAGE = "BDgraph")))

  K_hat <- matrix(result$K_hat, p, p, dimnames = list(colnames_data, colnames_data))
  last_graph <- matrix(result$G, p, p, dimnames = list(colnames_data, colnames_data))
  last_K <- matrix(result$K, p, p)
  p_links <- matrix(result$p_links, p, p, dimnames = list(colnames_data, colnames_data))
  p_links[lower.tri(p_links)] <- 0

  list(p_links = p_links, last_K = last_K, last_graph = last_graph)
}


########## mod_BDgraph ##########

mod_BDgraph <- function(data, g.start, K.start, samplerPar,
                        n = NULL, not.cont = NULL, df.prior = 2, g.prior = 0.5,
                        threshold = 1e-08, S_override = NULL)
{
  burnin <- samplerPar$BDgraphPar$burnin
  niter <- samplerPar$BDgraphPar$niter
  cores <- samplerPar$BDgraphPar$cores

  if (niter < burnin) stop("Number of iterations must be larger than the burn-in")

  burnin <- floor(burnin)
  cores <- BDgraph::get_cores(cores = cores)
  list_S_n_p <- BDgraph::get_S_n_p(data = data, method = "ggm", n = n, not.cont = not.cont)
  S <- if (!is.null(S_override)) S_override else list_S_n_p$S   # gencov-corrected sufficient statistic when supplied
  n <- list_S_n_p$n
  p <- list_S_n_p$p
  colnames_data <- list_S_n_p$colnames_data
  b <- df.prior
  b_star <- b + n
  D <- diag(p)
  Ds <- D + S
  Ts <- chol(solve(Ds))
  g_prior <- BDgraph::get_g_prior(g.prior = g.prior, p = p)
  G <- g.start
  G[g_prior == 1] <- 1
  G[g_prior == 0] <- 0
  G[lower.tri(G, diag = TRUE)] <- 0
  G <- G + t(G)
  K <- K.start
  p_links <- K_hat <- matrix(0, p, p)

  invisible(capture.output(
  result <- .C("ggm_bdmcmc_ma", as.integer(niter), as.integer(burnin),
               G = as.integer(G), as.double(g_prior), as.double(Ts),
               K = as.double(K), as.integer(p), as.double(threshold),
               K_hat = as.double(K_hat), p_links = as.double(p_links),
               as.integer(b), as.integer(b_star), as.double(Ds), as.integer(niter), PACKAGE = "BDgraph")))

  K_hat <- matrix(result$K_hat, p, p, dimnames = list(colnames_data, colnames_data))
  last_graph <- matrix(result$G, p, p, dimnames = list(colnames_data, colnames_data))
  last_K <- matrix(result$K, p, p)
  p_links <- matrix(result$p_links, p, p, dimnames = list(colnames_data, colnames_data))
  p_links[lower.tri(p_links)] <- 0

  list(p_links = p_links, last_K = last_K, last_graph = last_graph)
}
