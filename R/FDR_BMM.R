# 135 characters #####################################################################################################################
#' @title False Discovery Rate based on Beta densities finite mixture model
#' @description Post-processing of MR2 Markov chain Monte Carlo output. Estimation of the cutoff of the marginal posterior inclusion
#' probability (mPIP) or posterior edge inclusion probability (PEIP) for a given nominal False Discovery Rate level
#'
#' @param PIP Ordered mPIP or PEIP returned by
#' \code{BMM_EM()}
#' @param w Matrix of allocation probabilities returned by \code{BMM_EM()}
#' @param FDR_nominal Nominal level of False Discovery Rate to be controlled. Default value set at \code{0.05}
#' @param plotting Logical; whether to plot the estimated FDR curve. Default \code{FALSE}
#'
#' @details
#' For details regarding the False Discovery Rate control based on the Beta densities finite mixture model, see
#' \insertCite{Broet2004;textual}{MR2plus} and \insertCite{Zuber2023;textual}{MR2plus}
#'
#' @export
#'
#' @return The value returned is a list with components \code{cutoff}, \code{cutoff_idx}, \code{FDR_est}, \code{FNR_est}, \code{opt}
#' \describe{
#'   \item{\code{cutoff}}{ Cutoff of the mPIP or PEIP for a given nominal FDR level }
#'   \item{\code{cutoff_idx}}{ Index of the ordered mPIP or PEIP that corresponds to the estimated cutoff }
#'   \item{\code{FDR_est}}{ Estimated False Discovery Rate }
#'   \item{\code{FNR_est}}{ Estimated False Negative Rate }
#'   \item{\code{opt}}{ List of options used \code{list(FDR_nominal, plotting)} } }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' \donttest{
#' # Simulated data included in the package (see ?example_data): LD between
#' # the IVs and sample overlap between the GWAS, 100 IVs, 10 exposures
#' # X1-X10 and 3 responses Y1-Y3. The only true direct effect is X1 -> Y1,
#' # which makes it possible to compare the estimated False Discovery Rate
#' # (FDR) with the observed False Discovery Proportion (FDP)
#' data(example_LD_overlap)
#' d <- example_LD_overlap
#' true_effect <- d$theta != 0
#'
#' # MR2plus, Beta mixture model of the mPIP and cutoff of the mPIP for a
#' # nominal FDR of 5%. Returns the cutoff, the estimated FDR, the number of
#' # detected pairs, the number of false detections and the observed FDP
#' FDR_FDP <- function(...) {
#'   MR2_output <- MR2(d$betaHat_Y, d$betaHat_X, EVgamma = c(1, 1),
#'                     niter = 50000, burnin = 15000, thin = 5,
#'                     monitor = 5000, ...)
#'   mPIP <- PostProc(MR2_output, d$betaHat_Y, d$betaHat_X)$gammaPost
#'   BMM_EM_output <- BMM_EM(as.vector(mPIP), K = 2)
#'   FDR_BMM_output <- FDR_BMM(BMM_EM_output$PIP, BMM_EM_output$w,
#'                             FDR_nominal = 0.05)
#'   detected <- mPIP >= FDR_BMM_output$cutoff
#'   false_detected <- detected & !true_effect
#'   c(cutoff = FDR_BMM_output$cutoff,
#'     FDR_estimated = FDR_BMM_output$FDR_est,
#'     detected = sum(detected), false = sum(false_detected),
#'     FDP = sum(false_detected) / max(1, sum(detected)))
#' }
#'
#' # Without the corrections
#' round(FDR_FDP(), 2)
#' # With the LD and sample-overlap corrections
#' round(FDR_FDP(LD_matrix = d$LD_matrix, gencov = d$gencov), 2)
#' }


FDR_BMM <- function(PIP, w, FDR_nominal = 0.05, plotting = FALSE)
{
  N <- length(PIP)

  ########## Local FDR ##########

  ## Reverse order: highest PIP first
  rev_idx <- seq(N, 1)
  w_FPR   <- w[rev_idx, 1]          # P(null | PIP) sorted high to low
  w_FNR   <- 1 - w_FPR

  cum_FDR <- cumsum(w_FPR) / seq_len(N)

  if (sum(cum_FDR < FDR_nominal) > 0)
  {
    cutoff_idx <- max(which(cum_FDR < FDR_nominal))
    cutoff     <- PIP[rev_idx][cutoff_idx]

    FDR_est <- mean(w_FPR[seq_len(cutoff_idx)])
    FNR_est <- mean(w_FNR[(cutoff_idx + 1):N])
  } else {

    if (all(PIP > 0.5))
    {
      cutoff_idx <- 0
      cutoff     <- min(PIP) - 0.01
      FDR_est    <- NA
      FNR_est    <- NA
    } else {
      cutoff_idx <- 1
      cutoff     <- min(PIP) + 0.01
      FDR_est    <- mean(w_FPR[1])
      FNR_est    <- mean(w_FNR[2:N])
    }

  }

  ########## Plotting ##########

  if (isTRUE(plotting) && sum(cum_FDR < FDR_nominal) > 0)
  {
    plot(PIP[rev_idx], cum_FDR,
         xaxt = "n", xlim = c(0, 1), ylim = c(0, 1),
         cex.lab = 1, cex.main = 1,
         xlab = "PIP", ylab = "Nominal and estimated FDR",
         main = "Local and global FDR")
    axis(1, at = seq(0, 1, length.out = 5), labels = seq(0, 1, length.out = 5))
    abline(h = FDR_nominal, lty = 2, lwd = 2, col = "red")
    abline(v = cutoff,      lty = 2, lwd = 2, col = "red")
  }

  opt <- list(FDR_nominal = FDR_nominal, plotting = plotting)

  output <- list(cutoff     = cutoff,
                 cutoff_idx = cutoff_idx,
                 FDR_est    = FDR_est,
                 FNR_est    = FNR_est,
                 opt        = opt)

  return(output)
}
