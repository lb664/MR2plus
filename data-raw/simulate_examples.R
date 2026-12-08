### Simulated data sets of the examples of the README and of ?MR2 (data/example_*.RData) ###
#
# Run from the package folder:  source("data-raw/simulate_examples.R")
#
# Four small data sets are simulated, with the same design and an increasing number of problems to correct for:
#
#   example_LD                    linkage disequilibrium (LD) between the IVs
#   example_overlap               sample overlap between the GWAS of the traits
#   example_LD_overlap            both
#   example_LD_overlap_intercept  both, plus directional pleiotropy (an intercept)
#
# In every data set only one exposure has a direct effect, X1 on Y1, so any other exposure-response pair with a high
# marginal posterior inclusion probability (mPIP) is a false detection.


### Settings ###

nIV <- 100      # number of instrumental variables (IVs)
p   <- 10       # number of exposures, X1 to X10
q   <- 3        # number of responses, Y1 to Y3

# One seed per data set, to be able to regenerate each one on its own
if (!exists("seeds")) seeds <- c(LD = 20, overlap = 1, LD_overlap = 7, LD_overlap_intercept = 7)
# Folder where the data sets are saved
if (!exists("outdir")) outdir <- "data"

# Size of the effect of every IV on every exposure (standard deviation, in z-score units)
sd_IV_exposure <- 1.5
# The only true direct effect, X1 on Y1
theta_X1_Y1 <- 0.8
# Standard deviation of the pleiotropic effect that every IV has on the three responses (the same for all of them,
# which is what makes the responses correlated)
sd_pleiotropy <- 0.5
# Average pleiotropic effect on Y1 in the data set with the intercept (directional pleiotropy)
mu_intercept <- 0.6

IV_names <- paste0("rs", 1:nIV)


### LD between the IVs ###

# The IVs are split in four blocks of consecutive IVs of different size. Within a block the correlation between two IVs
# is rho^|i - j|, i.e., rho between consecutive IVs and decaying with the distance. IVs of different blocks are
# uncorrelated.
block_sizes <- c(10, 40, 20, 30)

make_LD_matrix <- function(rho) {
  LD_matrix <- matrix(0, nIV, nIV)
  first <- 1
  for (size in block_sizes) {
    block <- first:(first + size - 1)
    LD_matrix[block, block] <- rho ^ abs(outer(1:size, 1:size, "-"))
    first <- first + size
  }
  dimnames(LD_matrix) <- list(IV_names, IV_names)
  LD_matrix
}


### Sample overlap between the traits ###

# Correlation between the estimation errors of the traits, exposures first and then responses:
#   strong between the exposures (0.8), medium between the responses (0.4), weak between an exposure and a response (0.1).
make_overlap_correlation <- function() {
  C <- matrix(0.1, p + q, p + q)
  C[1:p, 1:p] <- 0.8
  C[p + 1:q, p + 1:q] <- 0.4
  diag(C) <- 1
  C
}

# The same for every IV, as the array that MR2() expects: (p + q) x (p + q) x nIV, exposures first, off-diagonal only
make_gencov <- function(C, trait_names) {
  C_offdiag <- C
  diag(C_offdiag) <- 0
  array(C_offdiag, dim = c(nrow(C), ncol(C), nIV), dimnames = list(trait_names, trait_names, IV_names))
}


### Simulation of one data set ###

# R:   LD matrix of the IVs (identity if the IVs are independent)
# C:   correlation matrix of the estimation errors of the traits (identity if there is no sample overlap)
# mu:  average pleiotropic effect on each response (all zero if there is no directional pleiotropy)
#
# The summary statistics are the true effects (smoothed by the LD) plus the estimation errors. The errors are
# independent across the IVs and correlated across the traits as C.
simulate_example <- function(R, C, mu = c(0, 0, 0)) {

  # True effects of the IVs on the exposures
  bX <- matrix(rnorm(nIV * p, sd = sd_IV_exposure), nIV, p)

  # True direct effects of the exposures on the responses: only X1 on Y1
  theta <- matrix(0, p, q)
  theta[1, 1] <- theta_X1_Y1

  # True effects of the IVs on the responses: direct effects plus the pleiotropic pathway shared by the responses
  pleiotropy <- matrix(rnorm(nIV, sd = sd_pleiotropy), nIV, q) + matrix(mu, nIV, q, byrow = TRUE)
  bY <- bX %*% theta + pleiotropy

  # Estimation errors of the exposures and the responses together
  errors <- matrix(rnorm(nIV * (p + q)), nIV, p + q) %*% chol(C)

  # Summary statistics
  betaHat_X <- R %*% bX + errors[, 1:p]
  betaHat_Y <- R %*% bY + errors[, p + 1:q]
  colnames(betaHat_X) <- paste0("X", 1:p)
  colnames(betaHat_Y) <- paste0("Y", 1:q)
  rownames(betaHat_X) <- rownames(betaHat_Y) <- IV_names

  list(betaHat_Y = betaHat_Y, betaHat_X = betaHat_X, theta = theta)
}


### Example 1: LD ###

# IVs in LD (rho = 0.8), no sample overlap
set.seed(seeds["LD"])
R <- make_LD_matrix(0.8)
sim <- simulate_example(R, C = diag(p + q))
example_LD <- list(betaHat_Y = sim$betaHat_Y, betaHat_X = sim$betaHat_X, LD_matrix = R, theta = sim$theta)


### Example 2: sample overlap ###

# Independent IVs, the GWAS of the traits share participants
set.seed(seeds["overlap"])
C <- make_overlap_correlation()
sim <- simulate_example(diag(nIV), C)
example_overlap <- list(betaHat_Y = sim$betaHat_Y, betaHat_X = sim$betaHat_X,
                        gencov = make_gencov(C, c(colnames(sim$betaHat_X), colnames(sim$betaHat_Y))), theta = sim$theta)


### Example 3: LD and sample overlap ###

# IVs in LD (rho = 0.5) and the same sample overlap
set.seed(seeds["LD_overlap"])
R <- make_LD_matrix(0.5)
sim <- simulate_example(R, C)
example_LD_overlap <- list(betaHat_Y = sim$betaHat_Y, betaHat_X = sim$betaHat_X, LD_matrix = R,
                           gencov = make_gencov(C, c(colnames(sim$betaHat_X), colnames(sim$betaHat_Y))), theta = sim$theta)


### Example 4: LD, sample overlap and intercept ###

# As Example 3, plus directional pleiotropy: a non-zero average pleiotropic effect on Y1
set.seed(seeds["LD_overlap_intercept"])
sim <- simulate_example(R, C, mu = c(mu_intercept, 0, 0))

# The intercept is a column of ones added to the exposures. It has no estimation error, so in gencov it has a row and
# a column of zeros, at its position in the trait order (after X10)
betaHat_X_intercept <- cbind(sim$betaHat_X, Intercept = 1)
C_intercept <- matrix(0, p + q + 1, p + q + 1)
C_intercept[-(p + 1), -(p + 1)] <- C
trait_names <- c(colnames(betaHat_X_intercept), colnames(sim$betaHat_Y))

example_LD_overlap_intercept <- list(betaHat_Y = sim$betaHat_Y, betaHat_X = betaHat_X_intercept, LD_matrix = R,
                                     gencov = make_gencov(C_intercept, trait_names), theta = sim$theta,
                                     mu = c(mu_intercept, 0, 0))


### Save ###

for (name in c("example_LD", "example_overlap", "example_LD_overlap", "example_LD_overlap_intercept"))
  save(list = name, file = file.path(outdir, paste0(name, ".RData")), compress = "xz")
