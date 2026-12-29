# =============================================================================
# tvgc.R - Time-Varying Granger Causality Test
# =============================================================================
#
# R implementation of the time-varying Granger causality test of:
#
#   Shi, S., Hurn, S. & Phillips, P. C. B. (2020). Causal change detection in
#   possibly integrated systems: revisiting the money-income relationship.
#   Journal of Financial Econometrics, 18(1), 158-180.
#   https://doi.org/10.1093/jjfinec/nbz004
#
# The function follows the structure of the Stata command tvgc described in:
#
#   Baum, C. F., Hurn, S., Lindsay, K. & Otero, J. (2022). Testing for
#   time-varying Granger causality. The Stata Journal, 22(2), 355-378.
#   https://doi.org/10.1177/1536867X221106403
#
# The test is built on the lag-augmented VAR of:
#
#   Toda, H. Y. & Yamamoto, T. (1995). Statistical inference in vector
#   autoregressions with possibly integrated processes. Journal of
#   Econometrics, 66(1-2), 225-250.
#   https://doi.org/10.1016/0304-4076(94)01616-8
#
#   Dolado, J. J. & Lutkepohl, H. (1996). Making Wald tests work for
#   cointegrated VAR systems. Econometric Reviews, 15(4), 369-386.
#   https://doi.org/10.1080/07474939608800362
#
# -----------------------------------------------------------------------------
# Implementation notes
# -----------------------------------------------------------------------------
#
#   1. The three window schemes are extracted from a single Nt x Nt matrix of
#      Wald statistics per tested variable:
#      - Row 1        -> Forward Expanding (FE): fixed start, growing end.
#      - Diagonal     -> Rolling (RO): fixed-width window of size `window`.
#      - Column max   -> Recursive Evolving (RE): for each end point, the
#                        maximum over all admissible start points.
#
#   2. Lag augmentation: the VAR has p + d lags and only the first p are
#      restricted under H0 (Toda & Yamamoto 1995).
#
#   3. Bootstrap series are generated recursively from the null VAR(p), with the
#      first p observations as initial values. Residuals are resampled
#      equation by equation (default) or jointly across equations.
#
#   4. Every bootstrap replication of every tested variable has its own seed,
#      derived from `seed`, so critical values do not depend on `cores`. The
#      caller's random number generator state is restored on exit.
#
#   5. Parallelism uses parallel::mclapply (not available on Windows).
#
#   6. Optional heteroskedasticity-consistent (HC0-HC3) Wald statistics.
#
#   7. The result is an object of class "tvgc" with print and summary methods.
#
# -----------------------------------------------------------------------------
# Dependencies
# -----------------------------------------------------------------------------
#
#   Required : base R (stats, utils)
#   Suggested: ggplot2 (for tvgc_plot), parallel (for cores > 1)
#
# -----------------------------------------------------------------------------
# Usage
# -----------------------------------------------------------------------------
#
#   res <- tvgc(data_mat, p = 2, d = 1, boot = 499, seed = 42)
#   res
#   summary(res)
#   tvgc_plot(res, dates = dates_vec, pct = 95)
#
#   # data_mat must be a numeric matrix or data.frame with NO date column.
#   # Column 1 = dependent variable (Y); columns 2:K = tested variables (X).
#   # Pass the date vector separately to tvgc_plot() via the `dates` argument.
#
# -----------------------------------------------------------------------------
# Author
# -----------------------------------------------------------------------------
#
#   J. E. Anguiano Pita
#   SECIHTI - Universidad de Guadalajara (CUCEA / DEEC)
#
# =============================================================================
#' Time-Varying Granger Causality Test
#'
#' @description
#' Tests whether each RHS variable Granger-causes the first (dependent) column
#' of \code{data}, using three window schemes simultaneously:
#'
#' \describe{
#'   \item{Forward-Expanding (FE)}{Start fixed at \eqn{t = 1}, end grows from
#'     \eqn{t + w - 1} to \eqn{T}. Captures structural change occurring after
#'     the beginning of the sample.}
#'   \item{Rolling (RO)}{Fixed-width window of size \code{window} slides from
#'     \eqn{t = 1} to \eqn{t = T - w + 1}. Captures localised instability.}
#'   \item{Recursive-Expanding (RE)}{For each end-point \eqn{tt}, the maximum
#'     Wald statistic over all valid start points \eqn{t \le tt} is recorded.
#'     Captures any onset of Granger causality regardless of starting date.}
#' }
#'
#' The test statistic in each window is a Wald statistic for the joint
#' exclusion of the first \code{p} lags of each RHS variable from the equation
#' for column 1. Lag-augmentation by \code{d} extra lags (Toda & Yamamoto 1995;
#' Dolado & Lütkepohl 1996) ensures validity under unknown integration order.
#'
#' Bootstrap critical values are computed under H0 using residual resampling
#' on a bootstrap sub-sample of \code{sizecontrol + boot_window - 1}
#' regression observations, with rolling windows of \code{boot_window}
#' observations. The critical value is a percentile of the maximum Wald
#' statistic over that sub-sample, so the nominal level refers to a period of
#' \code{sizecontrol} observations and not to the whole sample (Shi, Hurn &
#' Phillips 2020; Baum et al. 2022). The bootstrap series are generated
#' recursively from the null VAR(p) estimated on the whole sample, with the first
#' \code{p} observations as initial values; residuals are resampled equation by
#' equation (see \code{resample}).
#'
#' @param data
#'   A numeric matrix or data.frame. The \strong{first column} is the dependent
#'   variable (Y); columns 2 through K are the RHS variables whose
#'   Granger-causal role is tested. \strong{Do not include a date column}:
#'   dates are irrelevant for lag computation (which is position-based) and
#'   are rejected with an error. Pass dates separately to \code{tvgc_plot()}.
#'   Missing or non-finite values are not allowed.
#' @param p
#'   Lag order of the VAR (integer, default \code{2}). Only the first \code{p}
#'   lags are restricted under H0; the extra \code{d} augmentation lags are
#'   always unrestricted.
#' @param d
#'   Maximum integration order of the system (integer, default \code{1}).
#'   Sets the number of extra lags added under the Toda–Yamamoto procedure.
#'   Use \code{d = 0} for a stationary system (no augmentation).
#' @param window
#'   Initial (minimum) window width in regression observations (integer),
#'   that is, observations that remain after the first \code{p + d}
#'   observations, which serve only as lags. The Stata command \code{tvgc}
#'   counts those \code{p + d} observations inside its \code{window} option, so
#'   \code{window = w} here corresponds to \code{window(w + p + d)} there.
#'   Defaults to \code{floor(0.2 * nrow(data))}. Must satisfy
#'   \code{p + d + 1 + window + sizecontrol - 1 <= nrow(data)}.
#'   The window must also exceed the number of regressors per equation,
#'   \code{ncol(data) * (p + d) + 1 + trend}.
#' @param boot
#'   Number of bootstrap replications for critical values (integer,
#'   default \code{199}). Values below 20 are raised to 20 with a warning.
#'   Use \code{boot >= 499} for publication.
#' @param seed
#'   Integer random seed (default \code{123}), or \code{NULL} to draw the
#'   seeds from the current state of the random number generator. A separate
#'   seed is derived for every bootstrap replication of every tested variable,
#'   so the critical values are exactly reproducible and do not depend on
#'   \code{cores}. The caller's random number generator state is restored on
#'   exit.
#'
#'   Matlab and R use different random number generators, so bootstrap
#'   critical values will differ numerically from those of Shi, Hurn &
#'   Phillips (2020). The Wald statistics, which are deterministic, can be
#'   compared directly. Conclusions should be stable across seeds when
#'   \code{boot >= 499}.
#' @param sizecontrol Number of observations over which the size of the test is
#'   controlled. The bootstrap sample has \code{boot_window + sizecontrol - 1}
#'   regression observations.
#' @param boot_window Width of the rolling windows used in the bootstrap, in
#'   regression observations. The default, \code{NULL}, uses \code{window}, as
#'   in Shi, Hurn and Phillips (2020). Set \code{boot_window = 6 * sizecontrol}
#'   to reproduce the behaviour of version 1.1.1.
#' @param trend
#'   Logical. If \code{TRUE}, a linear time trend is included in the VAR
#'   (default \code{FALSE}).
#' @param robust
#'   Logical. If \code{TRUE}, heteroskedasticity-consistent (HC / sandwich)
#'   standard errors are used for the Wald statistic (default \code{FALSE}).
#' @param hc_type
#'   Character. HC variance estimator to use when \code{robust = TRUE}.
#'   One of \code{"HC0"}, \code{"HC1"}, \code{"HC2"}, \code{"HC3"}
#'   (default \code{"HC0"}). The default is the sandwich estimator of Shi,
#'   Phillips & Hurn (2018) and of the Stata command \code{tvgc, robust}:
#'   \eqn{(X'X)^{-1}(\sum_t \hat e_t^2 x_t x_t')(X'X)^{-1}}, with residuals from
#'   the unrestricted regression in each window and no degrees-of-freedom
#'   correction. The same statistic is computed in every bootstrap replication,
#'   so critical values and test statistic are comparable.
#'   \describe{
#'     \item{HC0}{White (1980) sandwich, no finite-sample correction
#'       (default; as in the original paper and in Stata).}
#'     \item{HC1}{HC0 scaled by \eqn{n/(n-k)}. Minimal df correction.}
#'     \item{HC2}{Divides squared residuals by \eqn{1 - h_{ii}}
#'       (hat-matrix diagonal).}
#'     \item{HC3}{Divides squared residuals by \eqn{(1 - h_{ii})^2}.
#'       More conservative in small windows; not part of the original method.}
#'   }
#' @param resample
#'   \code{"equation"} (default) draws the residuals of each equation
#'   separately with replacement, as in Shi, Hurn & Phillips (2020) and in the
#'   Stata command. \code{"joint"} draws whole residual rows, which keeps the
#'   contemporaneous correlation between equations.
#' @param cores
#'   Number of parallel workers (integer, default \code{1} = sequential).
#'   Uses \code{parallel::mclapply} (fork-based). On Windows this argument is
#'   ignored and the function runs sequentially with a message. On Mac/Linux,
#'   set to \code{parallel::detectCores() - 1L} for maximum parallelism.
#'   Progress bars are suppressed in parallel mode.
#'   Results do not depend on the number of workers.
#' @param verbose
#'   Logical. If \code{TRUE} (default), progress messages and progress bars
#'   are shown.
#'
#' @return
#' An object of class \code{"tvgc"}, a named list with the following elements:
#' \describe{
#'   \item{\code{stats}}{(K-1) x 3 numeric matrix of test statistics.
#'     Rows = RHS variables; columns = \code{Max_Wald_FE}, \code{Max_Wald_RO},
#'     \code{Max_Wald_RE}.}
#'   \item{\code{cv90}, \code{cv95}, \code{cv99}}{(K-1) x 3 matrices of
#'     bootstrap critical values at the 90th, 95th, and 99th percentiles,
#'     with the same layout as \code{stats}.}
#'   \item{\code{mats}}{Named list of (K-1) elements, one per RHS variable
#'     (e.g. \code{res$mats$X}). Each element is itself a named list with
#'     three numeric vectors of length \code{Nt = nrow(data) - window - p - d + 1}:
#'     \code{FE} (forward-expanding), \code{RO} (rolling), and
#'     \code{RE} (recursive-expanding). Each value is the Wald statistic
#'     at the corresponding end-of-window position.}
#'   \item{\code{p}, \code{d}, \code{window}, \code{boot},
#'     \code{sizecontrol}, \code{lag_start}, \code{trend}, \code{robust},
#'     \code{hc_type}}{Parameters used in the run.}
#' }
#' The \code{stats} matrix also carries an attribute \code{"depname"} with the
#' name of the dependent variable (column 1 of \code{data}), used by
#' \code{tvgc_plot()}.
#'
#' @references
#' Shi, S., Hurn, S. & Phillips, P. C. B. (2020). Causal change detection in
#' possibly integrated systems: revisiting the money-income relationship.
#' \emph{Journal of Financial Econometrics}, 18(1), 158-180.
#' \doi{10.1093/jjfinec/nbz004}
#'
#' Baum, C. F., Hurn, S., Lindsay, K. & Otero, J. (2022). Testing for
#' time-varying Granger causality. \emph{The Stata Journal}, 22(2), 355-378.
#' \doi{10.1177/1536867X221106403}
#'
#' Toda, H. Y. & Yamamoto, T. (1995). Statistical inference in vector
#' autoregressions with possibly integrated processes.
#' \emph{Journal of Econometrics}, 66(1–2), 225–250.
#' \doi{10.1016/0304-4076(94)01616-8}
#'
#' Dolado, J. J. & Lütkepohl, H. (1996). Making Wald tests work for
#' cointegrated VAR systems. \emph{Econometric Reviews}, 15(4), 369–386.
#' \doi{10.1080/07474939608800362}
#'
#' @examples
#' # Bivariate I(1) system; small settings so that the example runs quickly
#' set.seed(1)
#' n <- 120
#' y <- apply(matrix(rnorm(n * 2), n, 2), 2, cumsum)
#' colnames(y) <- c("Y", "X")
#' res <- tvgc(y, p = 1, d = 1, window = 40, sizecontrol = 4, boot = 20,
#'             seed = 42, verbose = FALSE)
#' res
#' summary(res)
#'
#' \donttest{
#' tvgc_plot(res, pct = 95)
#' }
#'
#' \dontrun{
#' # Publication settings, dates on the x axis, parallel execution (Mac / Linux)
#' res <- tvgc(y, p = 2, d = 1, boot = 499, seed = 42,
#'             cores = parallel::detectCores() - 1L)
#' dates <- seq(as.Date("2000-01-01"), by = "month", length.out = n)
#' tvgc_plot(res, dates = dates, pct = 95)
#' }
#'
#' @seealso \code{\link{tvgc_plot}}
#' @export
# =============================================================================
tvgc <- function(data, p = 2, d = 1, window = NULL, boot = 199, seed = 123L,
                 sizecontrol = 12, trend = FALSE, robust = FALSE, hc_type = "HC0",
                 cores = 1L, verbose = TRUE, boot_window = NULL,
                 resample = c("equation", "joint")) {
  
  # ---------- input validation ----------------------------------------------
  .is_count <- function(x, min = 1L)
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) && x >= min
  .is_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  
  if (is.data.frame(data) && !all(vapply(data, is.numeric, logical(1L))))
    stop("'data' contains non-numeric columns (for example a date column). ",
         "Remove them and pass the dates to tvgc_plot() instead.", call. = FALSE)
  data <- as.matrix(data)
  if (!is.numeric(data))
    stop("'data' must be a numeric matrix or data.frame without a date column.",
         call. = FALSE)
  storage.mode(data) <- "double"
  Tobs <- nrow(data)
  K    <- ncol(data)
  if (K < 2L)
    stop("'data' needs at least two columns: the dependent variable and one ",
         "variable to test.", call. = FALSE)
  if (any(!is.finite(data)))
    stop("'data' contains missing or non-finite values.", call. = FALSE)
  nms <- if (!is.null(colnames(data))) colnames(data) else paste0("V", seq_len(K))
  
  if (!.is_count(p, 1L))           stop("'p' must be a positive integer.", call. = FALSE)
  if (!.is_count(d, 0L))           stop("'d' must be a non-negative integer.", call. = FALSE)
  if (!.is_count(sizecontrol, 1L)) stop("'sizecontrol' must be a positive integer.", call. = FALSE)
  if (!.is_count(cores, 1L))       stop("'cores' must be a positive integer.", call. = FALSE)
  if (!is.numeric(boot) || length(boot) != 1L || !is.finite(boot))
    stop("'boot' must be a single number.", call. = FALSE)
  if (!.is_flag(trend))   stop("'trend' must be TRUE or FALSE.", call. = FALSE)
  if (!.is_flag(robust))  stop("'robust' must be TRUE or FALSE.", call. = FALSE)
  if (!.is_flag(verbose)) stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1L && is.finite(seed)))
    stop("'seed' must be NULL or a single number.", call. = FALSE)
  if (!is.null(window) && !(is.numeric(window) && length(window) == 1L && is.finite(window)))
    stop("'window' must be NULL or a single number.", call. = FALSE)
  if (!is.character(hc_type) || length(hc_type) != 1L)
    stop("'hc_type' must be one of \"HC0\", \"HC1\", \"HC2\", \"HC3\".", call. = FALSE)
  hc_type <- match.arg(toupper(hc_type), c("HC0", "HC1", "HC2", "HC3"))
  resample <- match.arg(resample)
  p <- as.integer(p); d <- as.integer(d)
  
  wwid <- if (is.null(window) || window <= 0) as.integer(floor(0.2 * Tobs)) else as.integer(window)
  if (boot < 20)
    warning("'boot' was raised to 20, the minimum number of replications.", call. = FALSE)
  bootrepl  <- max(20L, as.integer(boot))
  sc        <- as.integer(sizecontrol)
  lag_start <- p + d + 1L   # first row with a complete lag block
  n_par     <- K * (p + d) + 1L + as.integer(trend)   # regressors per equation
  
  if (lag_start + wwid + sc - 1L > Tobs)
    stop("initial window + sizecontrol exceeds available observations", call. = FALSE)
  if (wwid <= n_par)
    stop(sprintf("'window' (%d) must exceed the number of regressors per equation (%d).",
                 wwid, n_par), call. = FALSE)
  # Default (Shi, Hurn & Phillips 2020): bootstrap windows as wide as the
  # minimum window used on the data.
  if (is.null(boot_window)) boot_window <- wwid
  if (!.is_count(boot_window, 1L))
    stop("'boot_window' must be NULL or a positive integer.", call. = FALSE)
  wwid_b <- as.integer(boot_window)
  if (wwid_b <= n_par)
    stop(sprintf("'boot_window' (%d) must exceed the number of regressors per equation (%d).",
                 wwid_b, n_par), call. = FALSE)
  if (sc + wwid_b > Tobs - 2L * (p + d) + 1L)
    stop(sprintf(paste("'sizecontrol' + 'boot_window' (%d) is too large for %d observations:",
                       "it must not exceed nrow(data) - 2 * (p + d) + 1 = %d."),
                 sc + wwid_b, Tobs, Tobs - 2L * (p + d) + 1L), call. = FALSE)
  
  # ---------- random number generation --------------------------------------
  # One seed per (variable, replication): critical values do not depend on the
  # number of workers. The caller's generator state is restored on exit.
  .rng_state <- function()
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      get(".Random.seed", envir = globalenv()) else NULL
  .rng_restore <- function(s) {
    if (is.null(s)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    } else assign(".Random.seed", s, envir = globalenv())
  }
  rng_keep <- .rng_state()
  if (!is.null(seed)) set.seed(seed)
  boot_seeds <- matrix(sample.int(.Machine$integer.max, bootrepl * (K - 1L)),
                       bootrepl, K - 1L)
  if (is.null(seed)) rng_keep <- .rng_state()
  on.exit(.rng_restore(rng_keep), add = TRUE)
  
  # ---------- parallel setup ------------------------------------------------
  # parallel::mclapply uses process forking and is unavailable on Windows.
  on_windows <- .Platform$OS.type == "windows"
  n_cores    <- if (on_windows) 1L else max(1L, as.integer(cores))
  .lapply    <- if (n_cores > 1L) {
    function(X, FUN) parallel::mclapply(X, FUN, mc.cores = n_cores,
                                        mc.set.seed = TRUE)
  } else {
    lapply
  }
  if (on_windows && cores > 1L)
    message("Parallel execution is not supported on Windows; running sequentially.")
  
  # ---------- helpers -------------------------------------------------------
  
  # .binv: batched inverse of M symmetric positive definite k x k matrices.
  # `A` is a list of k * k vectors of length M (element [r, c] is A[[(c - 1) * k + r]]).
  .binv <- function(A, k, M) {
    inv <- vector("list", k * k)
    for (i in seq_len(k)) for (j in seq_len(k))
      inv[[(j - 1L) * k + i]] <- if (i == j) rep(1, M) else rep(0, M)
    for (cc in seq_len(k)) {
      piv <- A[[(cc - 1L) * k + cc]]
      for (j in seq_len(k)) {
        A[[(j - 1L) * k + cc]]   <- A[[(j - 1L) * k + cc]] / piv
        inv[[(j - 1L) * k + cc]] <- inv[[(j - 1L) * k + cc]] / piv
      }
      for (r in seq_len(k)) if (r != cc) {
        fr <- A[[(cc - 1L) * k + r]]
        for (j in seq_len(k)) {
          A[[(j - 1L) * k + r]]   <- A[[(j - 1L) * k + r]] - fr * A[[(j - 1L) * k + cc]]
          inv[[(j - 1L) * k + r]] <- inv[[(j - 1L) * k + r]] - fr * inv[[(j - 1L) * k + cc]]
        }
      }
    }
    inv
  }
  
  # .lags: build a lagged copy of `mat` for each lag order in `lv`.
  # Returns a matrix of dimensions nrow(mat) x (ncol(mat) * length(lv));
  # pre-sample rows are filled with NA.
  .lags <- function(mat, lv) {
    n  <- nrow(mat); nc <- ncol(mat)
    out <- matrix(NA_real_, n, nc * length(lv))
    for (li in seq_along(lv)) {
      l <- lv[li]
      if (l < n)
        out[(l + 1L):n, ((li - 1L) * nc + 1L):(li * nc)] <-
          mat[1L:(n - l), , drop = FALSE]
    }
    out
  }
  
  # .buildX: assemble the OLS design matrix for a window indexed by `idx`.
  # Column layout: [Y_lag1 ... Y_lagp | Z_lag(p+1) ... Z_lag(p+d) | (trend,) 1]
  # All blocks are coerced to double to prevent type-mismatch in crossprod().
  .buildX <- function(xl, zl, idx) {
    n   <- length(idx)
    tau <- if (trend) {
      matrix(as.double(c(idx, rep(1L, n))), n, 2L)   # [t, 1]
    } else {
      matrix(1.0, n, 1L)                              # [1]
    }
    xl_sub <- matrix(as.double(xl[idx, , drop = FALSE]), n, ncol(xl))
    if (!is.null(zl)) {
      zl_sub <- matrix(as.double(zl[idx, , drop = FALSE]), n, ncol(zl))
      cbind(xl_sub, zl_sub, tau)
    } else {
      cbind(xl_sub, tau)
    }
  }
  
  # .wstat: compute the Wald statistic for H0: lags of each variable j
  # (j = 2..K) do not Granger-cause variable 1, within window (Y, Xf).
  #
  # Under the design layout in .buildX, variable j occupies columns
  # j, j+K, j+2K, ... across the p lag blocks (1-based indexing).
  # The restriction matrix R (p x ncol(Xf)) selects exactly those columns.
  #
  # Returns a length-K vector; W[1] is unused, W[j] is the statistic for
  # H0: variable j does not Granger-cause variable 1.
  .wstat <- function(Y, Xf, use_robust = FALSE, hc = "HC0") {
    ok  <- stats::complete.cases(Y, Xf)
    Y   <- Y[ok, , drop = FALSE]
    Xf  <- Xf[ok, , drop = FALSE]
    n   <- sum(ok)
    nb  <- ncol(Xf)
    if (n <= nb) return(rep(NA_real_, K))
    
    y    <- Y[, 1L]
    XpXi <- tryCatch(solve(crossprod(Xf)), error = function(e) NULL)
    if (is.null(XpXi)) return(rep(NA_real_, K))
    
    b  <- drop(XpXi %*% crossprod(Xf, y))
    e2 <- drop(y - Xf %*% b)^2
    
    # Variance estimator: homoskedastic OLS or HC0/HC1/HC2/HC3 sandwich
    om <- if (!use_robust) {
      (sum(e2) / n) * XpXi
    } else {
      # Hat-matrix diagonal (leverage) needed for HC2 and HC3
      h  <- if (hc %in% c("HC2", "HC3")) rowSums((Xf %*% XpXi) * Xf) else NULL
      e2_adj <- switch(hc,
                       HC0 = e2,
                       HC1 = e2 * (n / (n - nb)),
                       HC2 = e2 / pmax(1 - h, 1e-10),
                       HC3 = e2 / pmax((1 - h)^2, 1e-10)
      )
      XpXi %*% (t(Xf) %*% (Xf * e2_adj)) %*% XpXi
    }
    om <- (om + t(om)) / 2   # symmetrise to guard against floating-point drift
    
    W <- rep(NA_real_, K)
    for (j in 2L:K) {
      lag_cols_j <- j + (seq_len(p) - 1L) * K   # columns: j, j+K, j+2K, ...
      R  <- matrix(0, p, nb)
      for (k in seq_len(p)) R[k, lag_cols_j[k]] <- 1L
      Rb <- R %*% b
      Ri <- tryCatch(solve(R %*% om %*% t(R)), error = function(e) NULL)
      if (!is.null(Ri)) W[j] <- as.numeric(t(Rb) %*% Ri %*% Rb)
    }
    W
  }
  
  # ---------- pre-compute lag matrices --------------------------------------
  
  Xl <- .lags(data, seq_len(p))                              # lags 1..p
  Zl <- if (d > 0L) .lags(data, (p + 1L):(p + d)) else NULL # lags (p+1)..(p+d)
  
  X_chk <- .buildX(Xl, Zl, lag_start:Tobs)
  if (qr(X_chk)$rank < ncol(X_chk))
    stop("the regressor matrix is rank deficient: check for constant or ",
         "perfectly collinear series.", call. = FALSE)
  
  # ---------- Stage 1: Wald statistics over all windows --------------------
  #
  # mats[[i]] is an Nt x Nt matrix where entry [t, col] holds the Wald
  # statistic for variable (i+1) in the window t:(col + wwid - 1).
  # The three window schemes are extracted from mats after the loop:
  #   FE: row 1 (start fixed at t=1)
  #   RO: diagonal (rolling window of fixed width wwid)
  #   RE: column-wise max over rows 1..col (recursive-expanding)
  #
  # Parallelism: each row t is independent, so we parallelize over t.
  # Progress bar runs only in sequential mode (forked workers cannot share
  # the parent's stdout cleanly).
  
  # Grid layout:
  #   Valid start points : lag_start .. (Tobs - wwid + 1)  -> Nt_row rows
  #   Valid end points   : (lag_start + wwid - 1) .. Tobs  -> Nt_col cols
  #   row t -> actual start = lag_start + t - 1
  #   col c -> actual end   = lag_start + wwid + c - 2
  #
  # This ensures each row uses a DISTINCT start point, so FE (row 1) and RE
  # (col max over rows 1..c) are genuinely different: FE fixes start = lag_start
  # while RE searches over all valid starts <= end - wwid + 1.
  
  Nt_row <- Tobs - wwid - lag_start + 2L
  Nt_col <- Nt_row
  Nt     <- Nt_col
  
  mats <- lapply(seq_len(K - 1L), function(i) matrix(NA_real_, Nt_row, Nt_col))
  names(mats) <- nms[-1L]
  
  if (verbose) message("Stage 1/2: computing Wald statistics")
  if (n_cores == 1L && verbose)
    pb_test <- utils::txtProgressBar(min = 0, max = Nt_row, style = 3, width = 50)
  
  row_results <- .lapply(seq_len(Nt_row), function(t) {
    t_actual <- lag_start + t - 1L          # actual start index in data
    row_vals <- vector("list", K - 1L)
    for (i in seq_len(K - 1L)) row_vals[[i]] <- rep(NA_real_, Nt_col)
    
    for (tt in (t_actual + wwid - 1L):Tobs) {
      idx <- t_actual:tt
      if (length(idx) < p + 2L) next
      W   <- .wstat(data[idx, , drop = FALSE], .buildX(Xl, Zl, idx),
                    use_robust = robust, hc = hc_type)
      col <- tt - (lag_start + wwid - 2L)   # column index (1-based)
      if (col >= 1L && col <= Nt_col)
        for (i in 2L:K) row_vals[[i - 1L]][col] <- W[i]
    }
    if (n_cores == 1L && verbose) utils::setTxtProgressBar(pb_test, t)
    row_vals
  })
  
  if (n_cores == 1L && verbose) close(pb_test)
  
  for (t in seq_len(Nt_row))
    for (i in seq_len(K - 1L))
      mats[[i]][t, ] <- row_results[[t]][[i]]
  
  # ---------- Reshape mats: raw Nt x Nt matrices -> named FE / RO / RE lists -
  #
  # Each element of mats is now a list with three named numeric vectors of
  # length Nt, one per window scheme:
  #   FE — forward-expanding  : row 1 of the raw matrix
  #   RO — rolling            : diagonal of the raw matrix
  #   RE — recursive-expanding: column-wise max over rows 1..col
  #
  # Access example: res$mats$MXN$FE, res$mats$MXN$RO, res$mats$MXN$RE
  
  mats <- lapply(mats, function(m) {
    fe <- m[1L, ]      # FE: start fixed at lag_start (row 1), end grows
    ro <- diag(m)      # RO: diagonal — end - start + 1 = wwid exactly
    re <- sapply(seq_len(Nt_col), function(col) {
      # RE: for each end-point, sup over all valid start points (rows 1..col)
      vals <- m[seq_len(min(col, Nt_row)), col]
      if (all(is.na(vals))) NA_real_ else max(vals, na.rm = TRUE)
    })
    list(FE = fe, RO = ro, RE = re)
  })
  
  # ---------- Summary statistics --------------------------------------------
  #
  # Max_Wald_FE/RO/RE: maximum of each scheme's series across all windows.
  
  gcres <- matrix(
    NA_real_, K - 1L, 3L,
    dimnames = list(nms[-1L], c("Max_Wald_FE", "Max_Wald_RO", "Max_Wald_RE"))
  )
  for (i in seq_len(K - 1L)) {
    gcres[i, 1L] <- max(mats[[i]]$FE, na.rm = TRUE)
    gcres[i, 2L] <- max(mats[[i]]$RO, na.rm = TRUE)
    gcres[i, 3L] <- max(mats[[i]]$RE, na.rm = TRUE)
  }
  
  # ---------- Stage 2: Bootstrap critical values ----------------------------
  #
  # Bootstrap design (size control through `sizecontrol`):
  #   - Bootstrap window width : wwid_b = boot_window (default: window)
  #   - Sub-sample length      : full_b = sizecontrol + wwid_b - 1 regression rows,
#     preceded by p + d rows that only provide lags; window t_b starts at row
#     lag_start + t_b - 1, as in the main stage.
  #   - Residuals fitted from  : the full-sample restricted VAR under H0
  #
  # Residuals are resampled per equation (default) or jointly (`resample`).
  #
  # Parallelism: each variable j is independent, so we parallelize over j.
  
  full_b <- sc + wwid_b - 1L   # last valid end-point in bootstrap sub-sample
  n_use  <- full_b + p + d      # rows needed (includes pre-sample for lags)
  
  # Null VAR(p) fitted on the whole sample (observations p + 1, ..., Tobs).
  # The bootstrap series are generated recursively from it, with the first p
  # observations of the data as initial values (Shi, Hurn & Phillips 2020,
  # Section 4). The augmentation lags are not part of the null model: they
  # only enter the Wald regressions.
  rows0 <- (p + 1L):Tobs
  Y0    <- matrix(as.double(data[rows0, , drop = FALSE]), ncol = K)
  Xn    <- cbind(Xl[rows0, , drop = FALSE],
                 if (trend) as.double(rows0) else NULL, 1)
  nXn   <- ncol(Xn)
  n_res <- length(rows0)                 # number of residual rows
  if (any(!is.finite(Xn)) || n_res <= nXn)
    stop("Too few observations to estimate the null VAR(p) for the bootstrap.",
         call. = FALSE)
  n_use <- min(n_use, Tobs)              # rows of one bootstrap sample
  n_e   <- n_use - p                     # innovations to draw
  
  bsmat <- matrix(NA_real_, bootrepl, 3L * (K - 1L))
  
  if (verbose) message("Stage 2/2: bootstrap critical values")
  
  boot_results <- .lapply(2L:K, function(j) {
    
    lag_cols_j <- j + (seq_len(p) - 1L) * K
    
    # Restricted VAR(p) under H0: equation 1 drops the p lags of variable j.
    B   <- matrix(0, nXn, K)
    e_r <- matrix(NA_real_, n_res, K)
    for (eq in seq_len(K)) {
      keep <- if (eq == 1L) setdiff(seq_len(nXn), lag_cols_j) else seq_len(nXn)
      b_eq <- drop(solve(crossprod(Xn[, keep]), crossprod(Xn[, keep], Y0[, eq])))
      B[keep, eq] <- b_eq
      e_r[, eq]   <- Y0[, eq] - drop(Xn[, keep, drop = FALSE] %*% b_eq)
    }
    Kp  <- K * p
    Ab  <- B[seq_len(Kp), , drop = FALSE]
    c0  <- B[nXn, ]
    tr0 <- if (trend) B[nXn - 1L, ] else rep(0, K)
    
    if (verbose)
      message(sprintf("  H0: %s does not Granger-cause %s  [%d replications]",
                      nms[j], nms[1L], bootrepl))
    if (n_cores == 1L && verbose)
      pb_boot <- utils::txtProgressBar(min = 0, max = bootrepl,
                                       style = 3, width = 50)
    
    res_j <- matrix(NA_real_, bootrepl, 3L)
    
    for (b in seq_len(bootrepl)) {
      set.seed(boot_seeds[b, j - 1L])
      eb <- if (resample == "equation") {
        # each equation's residuals drawn separately, as in the original paper
        ri <- matrix(sample.int(n_res, n_e * K, replace = TRUE), n_e, K)
        matrix(e_r[cbind(as.vector(ri), rep(seq_len(K), each = n_e))], n_e, K)
      } else {
        # rows drawn jointly: keeps contemporaneous cross-equation correlation
        e_r[sample.int(n_res, n_e, replace = TRUE), , drop = FALSE]
      }
      bdata <- matrix(0, n_use, K)
      bdata[seq_len(p), ] <- as.matrix(data)[seq_len(p), ]
      for (tb in (p + 1L):n_use) {
        xlag <- as.vector(t(bdata[(tb - 1L):(tb - p), , drop = FALSE]))
        bdata[tb, ] <- drop(crossprod(Ab, xlag)) + c0 + tr0 * tb + eb[tb - p, ]
      }
      
      Xl_b <- .lags(bdata, seq_len(p))
      Zl_b <- if (d > 0L) .lags(bdata, (p + 1L):(p + d)) else NULL
      
      mat_b <- matrix(NA_real_, sc, sc)
      if (!robust) {
        # Homoskedastic Wald statistics from cumulative cross-products: every
        # window is a difference of cumulative sums, so no regression is refitted.
        idx_all <- lag_start:n_use
        Xall <- .buildX(Xl_b, Zl_b, idx_all)
        yall <- bdata[idx_all, 1L]
        kk   <- ncol(Xall)
        XX   <- Xall[, rep(seq_len(kk), times = kk), drop = FALSE] *
                Xall[, rep(seq_len(kk), each = kk), drop = FALSE]
        cxx  <- rbind(0, apply(XX, 2L, cumsum))
        cxy  <- rbind(0, apply(Xall * yall, 2L, cumsum))
        cyy  <- c(0, cumsum(yall^2))
        # All windows at once: batched Gauss-Jordan inversion of the k x k
        # cross-product matrices (they are symmetric positive definite).
        tb  <- rep(seq_len(sc), times = sc:1)
        tt  <- tb + wwid_b - 2L + sequence(sc:1)
        nbv <- tt - tb + 1L
        Mw  <- length(tb)
        Aw  <- lapply(seq_len(kk * kk), function(cc) cxx[tt + 1L, cc] - cxx[tb, cc])
        iv  <- .binv(Aw, kk, Mw)
        xtyw <- lapply(seq_len(kk), function(cc) cxy[tt + 1L, cc] - cxy[tb, cc])
        bbw <- lapply(seq_len(kk), function(i)
          Reduce(`+`, lapply(seq_len(kk), function(j) iv[[(j - 1L) * kk + i]] * xtyw[[j]])))
        rssw <- (cyy[tt + 1L] - cyy[tb]) - Reduce(`+`, lapply(seq_len(kk), function(i) bbw[[i]] * xtyw[[i]]))
        pl  <- length(lag_cols_j)
        omw <- lapply(seq_len(pl * pl), function(cc) {
          a <- (cc - 1L) %% pl + 1L; bcol <- (cc - 1L) %/% pl + 1L
          (pmax(rssw, 0) / nbv) * 0.5 * (iv[[(lag_cols_j[bcol] - 1L) * kk + lag_cols_j[a]]] +
                                          iv[[(lag_cols_j[a] - 1L) * kk + lag_cols_j[bcol]]])
        })
        omi <- .binv(omw, pl, Mw)
        Wv  <- Reduce(`+`, lapply(seq_len(pl * pl), function(cc) {
          a <- (cc - 1L) %% pl + 1L; bcol <- (cc - 1L) %/% pl + 1L
          bbw[[lag_cols_j[a]]] * omi[[cc]] * bbw[[lag_cols_j[bcol]]]
        }))
        okw <- nbv > kk & is.finite(Wv)
        mat_b[cbind(tb[okw], (tt - wwid_b + 1L)[okw])] <- Wv[okw]
      } else {
      
      for (t_b in seq_len(sc)) {
        tt_b_start <- t_b + wwid_b - 1L
        if (tt_b_start > full_b) next
        for (tt_b in tt_b_start:full_b) {
          # Window start/end shifted by p + d so that every bootstrap window
          # has the same number of regression rows as in the main stage.
          idx_b <- (t_b + lag_start - 1L):(tt_b + lag_start - 1L)
          if (length(idx_b) < p + 2L) next
          
          Yb   <- bdata[idx_b, , drop = FALSE]
          Xfb  <- .buildX(Xl_b, Zl_b, idx_b)
          ok_b <- stats::complete.cases(Yb, Xfb)
          nb   <- sum(ok_b)
          if (nb <= ncol(Xfb)) next
          
          Yb2  <- Yb[ok_b, , drop = FALSE]
          Xfb2 <- Xfb[ok_b, , drop = FALSE]
          yb   <- Yb2[, 1L]
          
          XpXi_b <- tryCatch(solve(crossprod(Xfb2)), error = function(e) NULL)
          if (is.null(XpXi_b)) next
          
          bb  <- drop(XpXi_b %*% crossprod(Xfb2, yb))
          e2b <- drop(yb - Xfb2 %*% bb)^2
          omb <- if (!robust) {
            (sum(e2b) / nb) * XpXi_b
          } else {
            hb  <- if (hc_type %in% c("HC2", "HC3"))
              rowSums((Xfb2 %*% XpXi_b) * Xfb2) else NULL
            e2b_adj <- switch(hc_type,
                              HC0 = e2b,
                              HC1 = e2b * (nb / (nb - ncol(Xfb2))),
                              HC2 = e2b / pmax(1 - hb, 1e-10),
                              HC3 = e2b / pmax((1 - hb)^2, 1e-10)
            )
            XpXi_b %*% (t(Xfb2) %*% (Xfb2 * e2b_adj)) %*% XpXi_b
          }
          omb <- (omb + t(omb)) / 2
          
          lag_cols_jb <- j + (seq_len(p) - 1L) * K
          R   <- matrix(0, p, length(bb))
          for (k in seq_len(p)) R[k, lag_cols_jb[k]] <- 1L
          Rb  <- R %*% bb
          Ri  <- tryCatch(solve(R %*% omb %*% t(R)), error = function(e) NULL)
          
          col_b <- tt_b - wwid_b + 1L
          if (!is.null(Ri) && col_b >= 1L && col_b <= sc)
            mat_b[t_b, col_b] <- as.numeric(t(Rb) %*% Ri %*% Rb)
        }
      }
      
      }
      res_j[b, 1L] <- max(mat_b[1L, ], na.rm = TRUE)   # FE
      res_j[b, 2L] <- max(diag(mat_b),  na.rm = TRUE)   # RO
      re_b <- sapply(seq_len(sc), function(col) {        # RE
        vals <- mat_b[seq_len(col), col]
        if (all(is.na(vals))) NA_real_ else max(vals, na.rm = TRUE)
      })
      res_j[b, 3L] <- max(re_b, na.rm = TRUE)
      
      if (n_cores == 1L && verbose) utils::setTxtProgressBar(pb_boot, b)
    }
    
    if (n_cores == 1L && verbose) close(pb_boot)
    res_j
  })
  
  for (j in 2L:K) {
    fc <- (j - 2L) * 3L + 1L   # column offset in bsmat for variable j
    bsmat[, fc:(fc + 2L)] <- boot_results[[j - 1L]]
  }
  
  bsmat[!is.finite(bsmat)] <- NA_real_
  
  # ---------- Critical values -----------------------------------------------
  
  .cv <- function(q) {
    m <- matrix(NA_real_, K - 1L, 3L,
                dimnames = list(nms[-1L],
                                c("Max_Wald_FE", "Max_Wald_RO", "Max_Wald_RE")))
    for (j in 2L:K) {
      fc       <- (j - 2L) * 3L + 1L
      cols     <- fc:(fc + 2L)
      m[j - 1L, ] <- apply(bsmat[, cols, drop = FALSE], 2L,
                           stats::quantile, probs = q, na.rm = TRUE)
    }
    m
  }
  
  cv90 <- .cv(0.90); cv95 <- .cv(0.95); cv99 <- .cv(0.99)
  
  attr(gcres, "depname") <- nms[1L]
  
  if (anyNA(cv95))
    warning("Some bootstrap critical values could not be computed (NA). ",
            "Increase 'sizecontrol' or the sample size.", call. = FALSE)
  
  structure(list(
    stats       = gcres,
    cv90        = cv90,  cv95 = cv95,  cv99 = cv99,
    mats        = mats,
    p           = p,     d    = d,     window = wwid,
    boot        = bootrepl,            sizecontrol = sc, boot_window = wwid_b, resample = resample,
    lag_start   = lag_start,
    trend       = trend, robust = robust, hc_type = hc_type
  ), class = "tvgc")
}
# =============================================================================
#' Print a Time-Varying Granger Causality Result
#'
#' @param x An object of class \code{"tvgc"} returned by \code{\link{tvgc}}.
#' @param digits Number of decimal places shown.
#' @param ... Ignored.
#' @return \code{x}, invisibly.
#' @export
# =============================================================================
print.tvgc <- function(x, digits = 4L, ...) {
  la <- if (x$d > 0L) "LA-" else ""
  tr <- if (isTRUE(x$trend)) " with trend" else ""
  cat(sprintf("\nTime-varying %sVAR Granger causality test%s\n", la, tr))
  cat(sprintf("H0: %s is NOT Granger-caused\n\n", attr(x$stats, "depname")))
  cat("Test statistics:\n")
  st <- x$stats; attr(st, "depname") <- NULL
  print(round(st, digits))
  for (pct in c("90", "95", "99")) {
    cat(sprintf("\n%sth percentile critical values [%d bootstrap replications]:\n",
                pct, x$boot))
    print(round(x[[paste0("cv", pct)]], digits))
  }
  invisible(x)
}
# =============================================================================
#' Summarise a Time-Varying Granger Causality Result
#'
#' @param object An object of class \code{"tvgc"} returned by \code{\link{tvgc}}.
#' @param ... Ignored.
#' @return A data frame with one row per tested variable and window scheme:
#'   the maximum Wald statistic, the three bootstrap critical values and the
#'   smallest significance level (1\%, 5\% or 10\%) at which the statistic
#'   exceeds its critical value (\code{"no"} otherwise).
#' @export
# =============================================================================
summary.tvgc <- function(object, ...) {
  st <- object$stats
  schemes <- sub("Max_Wald_", "", colnames(st), fixed = TRUE)
  out <- do.call(rbind, lapply(seq_len(nrow(st)), function(i) {
    s <- unname(st[i, ])
    c90 <- unname(object$cv90[i, ]); c95 <- unname(object$cv95[i, ]); c99 <- unname(object$cv99[i, ])
    data.frame(variable = rownames(st)[i], scheme = schemes, statistic = s,
               cv90 = c90, cv95 = c95, cv99 = c99,
               reject = ifelse(s > c99, "1%", ifelse(s > c95, "5%", ifelse(s > c90, "10%", "no"))),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}
# =============================================================================
#' Plot Time-Varying Granger Causality Results
#'
#' @description
#' Produces one ggplot per RHS variable per window scheme (FE, RO, RE),
#' following the style of area + critical-value line + shaded rejection periods.
#' Periods where the Wald statistic exceeds the bootstrap critical value are
#' highlighted with a grey shaded band. Each plot is stored as a separate
#' named object in the returned list.
#'
#' @param res
#'   Object returned by \code{\link{tvgc}}.
#' @param dates
#'   Optional \code{Date} vector of length equal to \code{nrow(data)}
#'   (the original sample size passed to \code{tvgc()}). Used to label the
#'   x-axis. If \code{NULL} (default), integer observation indices are used.
#'   \strong{Note}: dates must not be included in the \code{data} argument
#'   of \code{tvgc()}; pass them here instead.
#' @param pct
#'   Which bootstrap critical value to overlay: \code{90}, \code{95}
#'   (default), or \code{99}.
#' @param vars
#'   Which RHS variables to plot. Character vector of variable names
#'   (e.g. \code{vars = "MXN"}) or integer index vector (e.g. \code{vars = 1}).
#'   \code{NULL} (default) plots all RHS variables. All three window schemes
#'   (FE, RW, RE) are always plotted for each selected variable.
#'
#' @return
#' Invisibly, a named list of \code{ggplot} objects. Each element is named
#' \code{"<var>_<scheme>"}, e.g. \code{plots$lm1_FE}, \code{plots$lm1_RW},
#' \code{plots$lm1_RE}. Each plot is also printed to the active graphics device.
#'
#' @references
#' Shi, S., Hurn, S. & Phillips, P. C. B. (2020). Causal change detection in
#' possibly integrated systems: revisiting the money-income relationship.
#' \emph{Journal of Financial Econometrics}, 18(1), 158-180.
#' \doi{10.1093/jjfinec/nbz004}
#'
#' Baum, C. F., Hurn, S., Lindsay, K. & Otero, J. (2022). Testing for
#' time-varying Granger causality. \emph{The Stata Journal}, 22(2), 355-378.
#' \doi{10.1177/1536867X221106403}
#'
#' @examples
#' \dontrun{
#' res   <- tvgc(data_mat, p = 2, d = 1, boot = 199, seed = 123)
#' dates <- seq(as.Date("2000-01-03"), by = "day", length.out = nrow(data_mat))
#'
#' # Plot all variables — all three schemes (FE, RW, RE) are always shown
#' plots <- tvgc_plot(res, dates = dates, pct = 95)
#'
#' # Access individual plots by variable and scheme
#' plots$lm1_FE   # Forward Expanding Window
#' plots$lm1_RW   # Rolling Window
#' plots$lm1_RE   # Recursive Evolving Window
#'
#' # Plot only one variable (still produces three plots: FE, RW, RE)
#' tvgc_plot(res, dates = dates, pct = 95, vars = "lm1")
#'
#' # Save a specific plot
#' ggplot2::ggsave("lm1_RE.pdf", plots$lm1_RE, width = 8, height = 5)
#' }
#'
#' @seealso \code{\link{tvgc}}
#' @export
# =============================================================================
tvgc_plot <- function(res, dates = NULL, pct = 95, vars = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Please install ggplot2: install.packages('ggplot2')")
  
  cv_key <- paste0("cv", pct)
  if (!cv_key %in% names(res))
    stop("pct must be 90, 95, or 99")
  
  
  cv_mat  <- res[[cv_key]]
  mats    <- res$mats
  wwid    <- res$window
  xnames  <- rownames(res$stats)
  depname <- attr(res$stats, "depname")
  
  # --- variable selection ---------------------------------------------------
  if (is.null(vars)) {
    idx_plot <- seq_along(xnames)
  } else if (is.numeric(vars)) {
    idx_plot <- as.integer(vars)
    bad <- idx_plot[idx_plot < 1L | idx_plot > length(xnames)]
    if (length(bad))
      stop(sprintf("vars index out of range: %s. Available: 1-%d.",
                   paste(bad, collapse = ", "), length(xnames)))
  } else {
    idx_plot <- match(vars, xnames)
    missing  <- vars[is.na(idx_plot)]
    if (length(missing))
      stop(sprintf("Variable(s) not found in results: %s. Available: %s.",
                   paste(missing, collapse = ", "),
                   paste(xnames,  collapse = ", ")))
  }
  
  cv_label   <- sprintf("Bootstrap critical value (%d%%)", pct)
  scheme_labels <- c(FE = "Forward Expanding Window",
                     RW = "Rolling Window",   # user-facing key
                     RO = "Rolling Window",   # internal key (kept for safety)
                     RE = "Recursive Evolving Window")
  
  plots <- list()
  
  # --- helper: build one plot -----------------------------------------------
  .one_plot <- function(wald_vec, cv_val, x_vals, titulo) {
    
    # Keep only finite Wald values; cv is a scalar — add as separate data frame
    # to avoid the "rows removed" warning from NA wald values
    df_wald <- data.frame(
      Date = x_vals,
      wald = wald_vec
    )
    df_wald <- df_wald[is.finite(df_wald$wald), ]
    
    # Critical value data frame: spans the same x range as the Wald series
    df_cv <- data.frame(
      Date = df_wald$Date,
      cv   = if (is.finite(cv_val)) cv_val else NA_real_
    )
    
    if (nrow(df_wald) == 0) {
      warning("No finite Wald statistics to plot.")
      return(NULL)
    }
    
    # ---- Shaded rejection periods -------------------------------------------
    df_wald$rechazo  <- is.finite(cv_val) & (df_wald$wald > cv_val)
    fechas_bloque    <- df_wald[df_wald$rechazo, ]
    
    if (nrow(fechas_bloque) > 0 && inherits(x_vals, "Date")) {
      gaps  <- c(TRUE, diff(fechas_bloque$Date) > 31)
      grupo <- cumsum(gaps)
      periodos <- data.frame(
        inicio = as.Date(tapply(as.integer(fechas_bloque$Date), grupo, min),
                         origin = "1970-01-01"),
        fin    = as.Date(tapply(as.integer(fechas_bloque$Date), grupo, max),
                         origin = "1970-01-01")
      )
    } else if (nrow(fechas_bloque) > 0) {
      gaps  <- c(TRUE, diff(fechas_bloque$Date) > 1)
      grupo <- cumsum(gaps)
      periodos <- data.frame(
        inicio = tapply(fechas_bloque$Date, grupo, min),
        fin    = tapply(fechas_bloque$Date, grupo, max)
      )
    } else {
      periodos <- data.frame(inicio = NA, fin = NA)[0, ]
    }
    
    # Widen each block by half an observation on both sides, so that an episode
    # of a single observation is visible; stay inside the plotted range.
    if (nrow(periodos) > 0 && nrow(df_wald) > 1) {
      half  <- stats::median(diff(as.numeric(df_wald$Date))) / 2
      rango <- range(df_wald$Date)
      periodos$inicio <- pmax(periodos$inicio - half, rango[1])
      periodos$fin    <- pmin(periodos$fin + half, rango[2])
    }
    
    # ---- Y-axis: 4-6 ticks --------------------------------------------------
    # Include cv in max_y so the critical value line is never clipped
    max_y <- max(c(df_wald$wald, cv_val), na.rm = TRUE)
    if (!is.finite(max_y) || max_y == 0) max_y <- 5
    
    .pick_step <- function(mx) {
      candidates <- c(100, 50, 25, 20, 15, 10, 5, 2.5, 2, 1, 0.5)
      for (s in candidates) {
        upper    <- ceiling(mx / s) * s
        n_breaks <- length(seq(s, upper, by = s))
        if (n_breaks >= 4 && n_breaks <= 6)
          return(list(step = s, upper = upper))
      }
      s <- ceiling(mx / 4); if (s == 0) s <- 1
      list(step = s, upper = ceiling(mx / s) * s)
    }
    
    y_params    <- .pick_step(max_y)
    y_step      <- y_params$step
    upper_limit <- y_params$upper
    
    # ---- Build plot ---------------------------------------------------------
    p <- ggplot2::ggplot(df_wald, ggplot2::aes(x = Date)) +
      {
        if (nrow(periodos) > 0)
          ggplot2::geom_rect(
            data = periodos,
            ggplot2::aes(xmin = inicio, xmax = fin,
                         ymin = -Inf,   ymax = Inf,
                         fill = "Rejection of H0"),
            alpha = 0.5, inherit.aes = FALSE
          )
      } +
      ggplot2::geom_area(
        ggplot2::aes(y = wald, fill = "Wald statistic"),
        color = "#004C73", alpha = 0.8
      ) +
      # Critical value drawn from its own data frame to avoid row-removal warnings
      ggplot2::geom_line(
        data     = df_cv,
        ggplot2::aes(x = Date, y = cv, color = cv_label),
        linewidth = 1.2,
        na.rm     = TRUE
      ) +
      ggplot2::scale_fill_manual(
        name   = NULL,
        values = c("Wald statistic"  = "#006699",
                   "Rejection of H0" = "grey80")
      ) +
      ggplot2::scale_color_manual(
        name   = NULL,
        values = setNames("darkorange", cv_label)
      ) +
        ggplot2::labs(title = titulo, x = if (is.null(dates)) "Observation" else "Date", y = "Wald statistic") +
      ggplot2::scale_y_continuous(
        limits = c(0, upper_limit),
        breaks = seq(y_step, upper_limit, by = y_step),
        expand = ggplot2::expansion(mult = c(0, 0.05))
      ) +
      ggplot2::theme_minimal(base_size = 14) +
      ggplot2::theme(
        panel.background     = ggplot2::element_rect(fill  = "white"),
        panel.border         = ggplot2::element_rect(color = "black",
                                                     fill  = NA,
                                                     linewidth = 1),
        axis.line            = ggplot2::element_line(color = "black",
                                                     linewidth = 0.8),
        panel.grid.major     = ggplot2::element_line(color = "grey95",
                                                     linewidth = 0.2),
        panel.grid.minor     = ggplot2::element_line(color = "grey98",
                                                     linewidth = 0.1),
        plot.title           = ggplot2::element_text(face = "bold", size = 13),
        legend.position      = "bottom",
        legend.background    = ggplot2::element_rect(fill  = "white",
                                                     color = NA),
        legend.margin        = ggplot2::margin(2, 6, 2, 2),
        legend.text          = ggplot2::element_text(size = 9),
        legend.key.size      = ggplot2::unit(0.4, "cm")
      )
    
    # Add date x-axis only when dates are Date objects
    if (inherits(x_vals, "Date")) {
      p <- p + ggplot2::scale_x_date(
        limits      = c(min(df_wald$Date, na.rm = TRUE),
                        max(df_wald$Date, na.rm = TRUE)),
        date_breaks = "4 years",
        date_labels = "%Y",
        expand      = c(0, 0)
      )
    }
    
    p
  }
  # --------------------------------------------------------------------------
  
  for (ii in seq_along(idx_plot)) {
    i  <- idx_plot[ii]
    vn <- xnames[i]
    
    # x_idx: actual end-point observation index for each column
    # end = lag_start + wwid - 2 + col
    x_idx <- (res$lag_start + wwid - 2L) + seq_len(length(mats[[i]]$FE))
    if (!is.null(dates)) {
      if (length(dates) < max(x_idx))
        stop("'dates' is shorter than the series length")
      x_vals <- dates[x_idx]
    } else {
      x_vals <- x_idx
    }
    
    # User-facing key is RW; internal mats key is RO
    scheme_series <- list(
      FE = list(wald = mats[[i]]$FE, cv = cv_mat[i, 1L]),
      RW = list(wald = mats[[i]]$RO, cv = cv_mat[i, 2L]),
      RE = list(wald = mats[[i]]$RE, cv = cv_mat[i, 3L])
    )
    
    for (scheme in c("FE", "RW", "RE")) {
      titulo <- sprintf("%s: Does %s Granger-cause %s?",
                        scheme_labels[[scheme]], vn, depname)
      p <- .one_plot(
        wald_vec = scheme_series[[scheme]]$wald,
        cv_val   = scheme_series[[scheme]]$cv,
        x_vals   = x_vals,
        titulo   = titulo
      )
      key        <- paste0(vn, "_", scheme)
      plots[[key]] <- p
      print(p)
    }
  }
  
  invisible(plots)
}

#' Date the episodes of Granger causality
#'
#' An episode is a run of consecutive observations in which the Wald statistic
#' exceeds the bootstrap critical value. Each date is the last observation of
#' the corresponding window.
#'
#' @param res An object returned by \code{\link{tvgc}}.
#' @param dates Optional vector with one date per observation of the data. If
#'   \code{NULL}, observation indices are reported.
#' @param pct Critical value level: 90, 95 or 99.
#' @param vars Tested variables (names or indices). \code{NULL} uses all.
#' @param min_duration Shortest episode to report, in observations.
#'
#' @return A data frame with one row per episode and the columns
#'   \code{variable}, \code{scheme} (\code{FE}, \code{RW}, \code{RE}),
#'   \code{start}, \code{end}, \code{duration}, \code{peak} (date of the largest
#'   statistic), \code{max_wald} and \code{cv}. It has no rows if there are no
#'   episodes.
#' @export
tvgc_dates <- function(res, dates = NULL, pct = 95, vars = NULL,
                       min_duration = 1) {
  if (!inherits(res, "tvgc")) stop("'res' must be an object returned by tvgc().")
  if (length(pct) != 1L || !pct %in% c(90, 95, 99)) stop("pct must be 90, 95, or 99")
  if (!is.numeric(min_duration) || length(min_duration) != 1L ||
      !is.finite(min_duration) || min_duration < 1)
    stop("'min_duration' must be a number of at least 1.")
  xnames <- rownames(res$stats)
  idx <- if (is.null(vars)) seq_along(xnames) else
    if (is.numeric(vars)) as.integer(vars) else match(vars, xnames)
  if (anyNA(idx) || any(idx < 1L | idx > length(xnames)))
    stop("'vars' not found. Available: ", paste(xnames, collapse = ", "), ".")

  cv_mat <- res[[paste0("cv", pct)]]
  n      <- length(res$mats[[1L]]$FE)
  obs    <- res$lag_start + res$window - 2L + seq_len(n)
  if (!is.null(dates) && length(dates) < max(obs))
    stop("'dates' is shorter than the series length")
  x <- if (is.null(dates)) obs else dates[obs]

  out <- list()
  keys <- c(FE = "FE", RW = "RO", RE = "RE")
  for (i in idx) {
    for (j in seq_along(keys)) {
      wald <- res$mats[[i]][[keys[[j]]]]
      cv   <- unname(cv_mat[i, j])
      runs <- rle(is.finite(wald) & is.finite(cv) & wald > cv)
      last  <- cumsum(runs$lengths)
      first <- last - runs$lengths + 1L
      for (k in which(runs$values & runs$lengths >= min_duration)) {
        s    <- first[k]:last[k]
        peak <- s[which.max(wald[s])]
        out[[length(out) + 1L]] <- data.frame(
          variable = xnames[i], scheme = names(keys)[j],
          start = x[first[k]], end = x[last[k]], duration = runs$lengths[k],
          peak = x[peak], max_wald = unname(wald[peak]), cv = cv)
      }
    }
  }
  if (length(out)) return(do.call(rbind, out))
  data.frame(variable = character(0), scheme = character(0), start = x[0],
             end = x[0], duration = integer(0), peak = x[0],
             max_wald = numeric(0), cv = numeric(0))
}
