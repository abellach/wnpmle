#' Takeuchi information criterion over the transformation parameter
#'
#' Fits the Box-Cox and logarithmic transformation models over grids of the
#' transformation parameter and plots the TIC-corrected log-likelihood
#' \eqn{\ell - \{\mathrm{tr}(\mathcal{I}_n^{-1}\widehat\Sigma_n) - p\} = p - \mathrm{TIC}/2}
#' (see \code{\link{TIC}}) for both families on a single axis, in the same
#' layout and on the same scale as \code{\link{plot_loglik}}: higher is better,
#' and the maximum is the model with the smallest TIC. The ordinary
#' log-likelihood is added in grey. The logarithmic parameter \eqn{r} is on the left,
#' the Box-Cox parameter \eqn{\rho} on the right. The two families meet at
#' zero: \eqn{r \to 0} and \eqn{\rho = 1} give the Ghosh-Lin model (the
#' Fine-Gray model for \code{type = "cmprsk"}), and \eqn{\rho \to 0} and
#' \eqn{r = 1} the proportional odds model. Further arguments such as
#' \code{type = "cmprsk"} are passed to \code{\link{wnpmle_fit}} via \code{...}.
#'
#' Every grid point needs a fit with the censoring-corrected sandwich and a
#' fit with the inverse Fisher information, so this is much slower than
#' \code{\link{plot_loglik}}; the default grids are therefore coarser.
#'
#' @inheritParams plot_loglik
#' @param rho_grid Box-Cox parameter values (default \code{seq(0.05, 1.2, by = 0.05)}).
#' @param r_grid Logarithmic parameter values (default \code{seq(0.05, 1.2, by = 0.05)}).
#' @param show_loglik Logical; if \code{TRUE} (default), the ordinary
#'   log-likelihood (as in \code{\link{plot_loglik}}) is added in grey.
#' @param legend_pos Position of the legend, as in \code{\link[graphics]{legend}}
#'   (default \code{"bottom"}); \code{NULL} for no legend. Filled triangles
#'   mark the smallest TIC in each family.
#'
#' @return A data frame with columns \code{model}, \code{param}, \code{loglik},
#'   \code{penalty}, \code{p}, \code{AIC} and \code{TIC}, invisibly.
#'
#' @seealso \code{\link{TIC}}, \code{\link{plot_loglik}}
#'
#' @examples
#' \donttest{
#'   dat <- bladder_prep()
#'   res <- plot_tic(Surv(time, status) ~ treat + num + size, data = dat,
#'                   id = "id", rho_grid = c(0.5, 1), r_grid = c(0.5, 1))
#'   res
#' }
#'
#' @export
plot_tic <- function(formula, data, id = "id",
                     rho_grid    = seq(0.05, 1.2, by = 0.05),
                     r_grid      = seq(0.05, 1.2, by = 0.05),
                     tau         = NULL,
                     mark_points = TRUE,
                     show_loglik = TRUE,
                     legend_pos  = "bottom",
                     file        = NULL,
                     width       = 6,
                     height      = 4.5,
                     verbose     = TRUE,
                     ...) {

  # TIC (with details) for one model; NA row if a fit fails
  one_tic <- function(model, p_val, init_beta) {
    fs <- tryCatch(wnpmle_fit(formula, data = data, id = id, model = model,
                              rho = p_val, tau = tau, se = "sandwich_adj",
                              init_beta = init_beta, ...),
                   error = function(e) NULL)
    if (is.null(fs)) return(list(res = rep(NA_real_, 5), beta = init_beta))
    if (!is.null(fs$tic_penalty) && is.finite(fs$tic_penalty)) {
      d <- tryCatch(suppressWarnings(TIC(fs, details = TRUE)),
                    error = function(e) rep(NA_real_, 5))
      return(list(res = as.numeric(d[c("loglik", "penalty", "p", "AIC", "TIC")]),
                  beta = fs$coefficients))
    }
    ff <- tryCatch(wnpmle_fit(formula, data = data, id = id, model = model,
                              rho = p_val, tau = tau, se = "fisher",
                              init_beta = fs$coefficients, ...),
                   error = function(e) NULL)
    if (is.null(ff)) return(list(res = rep(NA_real_, 5), beta = fs$coefficients))
    d <- tryCatch(suppressWarnings(TIC(fs, fisher = ff, details = TRUE)),
                  error = function(e) rep(NA_real_, 5))
    list(res = as.numeric(d[c("loglik", "penalty", "p", "AIC", "TIC")]),
         beta = fs$coefficients)
  }

  run_grid <- function(model, grid, label) {
    if (verbose) cat("Fitting", label, "grid (", length(grid), "models)...\n")
    out <- matrix(NA_real_, length(grid), 5,
                  dimnames = list(NULL, c("loglik", "penalty", "p", "AIC", "TIC")))
    init_beta <- NULL
    for (k in seq_along(grid)) {
      o <- one_tic(model, grid[k], init_beta)
      out[k, ]  <- o$res
      init_beta <- o$beta                     # warm start
      if (verbose && k %% 5 == 0) cat("  ", label, ":", k, "/", length(grid), "\n")
    }
    out
  }

  res_BC  <- run_grid("boxcox", rho_grid, "Box-Cox")
  res_log <- run_grid("log",    r_grid,   "Log")

  # join the families at 0 as in plot_loglik():
  # Box-Cox rho -> 0 is log r = 1, log r -> 0 is Box-Cox rho = 1
  i_r1_val   <- which.min(abs(r_grid   - 1))
  i_rho1_val <- which.min(abs(rho_grid - 1))
  # TIC-corrected log-likelihood: loglik - (penalty - p) = p - TIC/2
  corr <- function(m) m[, "loglik"] - (m[, "penalty"] - m[, "p"])
  cl_BC  <- corr(res_BC);  cl_log <- corr(res_log)
  tic_BC.new   <- c(cl_log[i_r1_val],  cl_BC)
  tic_log.new  <- c(cl_BC[i_rho1_val], cl_log)
  aic_BC.new   <- c(res_log[i_r1_val, "loglik"],  res_BC[,  "loglik"])
  aic_log.new  <- c(res_BC[i_rho1_val, "loglik"], res_log[, "loglik"])
  rho_grid.new <- c(0, rho_grid)
  r_grid.new   <- c(0, r_grid)

  # ---- plot ----
  if (!is.null(file)) pdf(file, width = width, height = height, useDingbats = FALSE)
  # change (and afterwards restore) only these settings; restoring all of
  # par() fails in a small RStudio plot pane
  oldpar <- par(mar = c(5, 4.5, 3, 3), mgp = c(2.5, 0.5, 0), tcl = -0.25)
  if (is.null(file)) on.exit(par(oldpar), add = TRUE)  # a pdf file is closed anyway

  yvals    <- c(tic_log.new, tic_BC.new, if (show_loglik) c(aic_log.new, aic_BC.new))
  ylim_all <- range(yvals, finite = TRUE)
  step     <- .axis_step(max(r_grid.new, rho_grid.new))
  max_r    <- ceiling(max(r_grid.new)   / step - 1e-8) * step
  max_rho  <- ceiling(max(rho_grid.new) / step - 1e-8) * step
  xlim_all <- c(-max_r, max_rho)
  plot(NA, xlim = xlim_all, ylim = ylim_all, xlab = "",
       ylab = "Log-likelihood", axes = FALSE)
  box()

  if (show_loglik) {
    lines(-r_grid.new,  aic_log.new, lwd = 1.5, lty = 2, col = "grey60")
    lines(rho_grid.new, aic_BC.new,  lwd = 1.5, col = "grey60")
  }
  lines(-r_grid.new,  tic_log.new, lwd = 2, lty = 2)
  lines(rho_grid.new, tic_BC.new,  lwd = 2)
  abline(v = 0, lty = 3, col = "grey60")

  ticks_left  <- round(seq(-max_r, 0,       by = step), 2)
  ticks_right <- round(seq(0,      max_rho, by = step), 2)
  axis(1, at = c(ticks_left, ticks_right[-1]),
          labels = c(abs(ticks_left), ticks_right[-1]))
  axis(2)
  mtext("Transformation parameter", side = 1, line = 3.5)
  mtext("r",             side = 1, at = -0.5 * max_r,   line = 2)
  mtext(expression(rho), side = 1, at =  0.5 * max_rho, line = 2)
  mtext("Logarithmic", side = 3, at = -0.5 * max_r,   cex = 0.9, line = 0.5)
  mtext("Box-Cox",     side = 3, at =  0.5 * max_rho, cex = 0.9, line = 0.5)

  if (mark_points) {
    i_r1   <- which.min(abs(r_grid.new   - 1))
    i_rho1 <- which.min(abs(rho_grid.new - 1))
    points(-r_grid.new[i_r1], tic_log.new[i_r1], pch = 16, cex = 1)
    text(-r_grid.new[i_r1], tic_log.new[i_r1], labels = "r = 1",
         pos = 4, offset = 0.7, xpd = NA)
    points(rho_grid.new[i_rho1], tic_BC.new[i_rho1], pch = 1, cex = 1.5)
    text(rho_grid.new[i_rho1], tic_BC.new[i_rho1], labels = expression(rho == 1),
         pos = 3, offset = 0.9, xpd = NA)
  }

  # smallest TIC in each family (= largest TIC-corrected log-likelihood)
  if (any(is.finite(cl_log))) {
    k <- which.max(cl_log); points(-r_grid[k], cl_log[k], pch = 17, cex = 1.1)
  }
  if (any(is.finite(cl_BC))) {
    k <- which.max(cl_BC);  points(rho_grid[k], cl_BC[k], pch = 17, cex = 1.1)
  }

  if (!is.null(legend_pos)) {
    if (show_loglik) {
      legend(legend_pos, inset = 0.02, bty = "n", cex = 0.8,
             legend = c("TIC (shown as p - TIC/2)", "Log-likelihood (AIC)", "Smallest TIC"),
             col = c("black", "grey60", "black"), lwd = c(2, 1.5, NA),
             pch = c(NA, NA, 17))
    } else {
      legend(legend_pos, inset = 0.02, bty = "n", cex = 0.8,
             legend = c("TIC (shown as p - TIC/2)", "Smallest TIC"),
             col = "black", lwd = c(2, NA), pch = c(NA, 17))
    }
  }

  if (!is.null(file)) {
    dev.off()
    cat("Plot saved to", file, "\n")
  }

  # ---- report optima (smallest TIC) ----
  out <- data.frame(
    model = c(rep("log", length(r_grid)), rep("boxcox", length(rho_grid))),
    param = c(r_grid, rho_grid),
    rbind(res_log, res_BC),
    row.names = NULL
  )
  best <- function(m) {
    s <- out[out$model == m & is.finite(out$TIC), ]
    s[which.min(s$TIC), ]
  }
  b_bc <- best("boxcox"); b_lg <- best("log")
  cat("\nTransformation parameters with the smallest TIC:\n")
  print(data.frame(
    Model     = .model_labels(list(...)$type),
    Parameter = c(paste("rho =", b_bc$param), paste("r =", b_lg$param)),
    TIC       = round(c(b_bc$TIC, b_lg$TIC), 3),
    AIC       = round(c(b_bc$AIC, b_lg$AIC), 3)
  ), row.names = FALSE)
  best_ll <- function(m) {
    s <- out[out$model == m & is.finite(out$loglik), ]
    s$param[which.max(s$loglik)]
  }
  cat(sprintf("For comparison, largest log-likelihood (smallest AIC): rho = %s, r = %s\n",
              best_ll("boxcox"), best_ll("log")))

  invisible(out)
}
