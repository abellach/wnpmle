# ============================================================================
# Internal drawing code for plot_loglik() and plot_tic().
#
# Two layouts:
#   "panels": two panels side by side, logarithmic (r) left and Box-Cox (rho)
#             right, each with its own x-axis and a common y-range, as in
#             Bellach, Kosorok, Rueschendorf and Fine (2019, Figure 2).
#             Default for type = "cmprsk".
#   "joint":  both families on one axis, r to the left and rho to the right of
#             zero, as in Bellach and Kosorok (2026). Default for recurrent events.
# In both layouts the curves are drawn as natural splines through the grid
# points, the limits at zero are added where they are known
# (rho -> 0 is log r = 1; r -> 0 is Box-Cox rho = 1), the optimum is marked
# with ONE filled triangle (best over both families) and the legend goes to the emptiest corner.
# ============================================================================

# natural spline through the finite grid points (straight lines if < 4 points)
.smooth_curve <- function(x, y, n = 200) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  o <- order(x); x <- x[o]; y <- y[o]
  if (length(x) >= 4 && !anyDuplicated(x))
    stats::spline(x, y, n = n, method = "natural")
  else list(x = x, y = y)
}

# add the limit at zero: value of the other family at parameter 1, if computed
.with_limit <- function(grid, y, other_grid, other_y) {
  k <- which(abs(other_grid - 1) < 1e-8)
  if (length(k) == 1 && is.finite(other_y[k]) && !any(abs(grid) < 1e-8))
    list(x = c(0, grid), y = c(other_y[k], y))
  else list(x = grid, y = y)
}

# corner of the plot region with the fewest curve points ("topleft", ...)
.free_corner <- function(x, y, xlim, ylim) {
  ok <- is.finite(x) & is.finite(y)
  u <- (x[ok] - xlim[1]) / diff(xlim)
  v <- (y[ok] - ylim[1]) / diff(ylim)
  cnt <- c(topleft     = sum(u < 0.5 & v > 0.6),
           topright    = sum(u > 0.5 & v > 0.6),
           bottomleft  = sum(u < 0.5 & v < 0.4),
           bottomright = sum(u > 0.5 & v < 0.4))
  names(cnt)[which.min(cnt)]
}

# x-value and y-value of the grid point with the largest y (NULL if none)
.grid_max <- function(x, y) {
  if (!any(is.finite(y))) return(NULL)
  k <- which.max(y)
  c(x[k], y[k])
}

.draw_profile <- function(r_grid, rho_grid, ll_log, ll_BC,
                          tic_log = NULL, tic_BC = NULL,
                          layout = c("panels", "joint"), type = NULL,
                          mark_points = TRUE, legend = TRUE) {
  layout  <- match.arg(layout)
  has_tic <- !is.null(tic_log)

  # main curve: TIC-corrected log-likelihood if available, else log-likelihood
  m_log <- if (has_tic) tic_log else ll_log
  m_BC  <- if (has_tic) tic_BC  else ll_BC
  main_log <- .with_limit(r_grid,   m_log, rho_grid, m_BC)
  main_BC  <- .with_limit(rho_grid, m_BC,  r_grid,   m_log)
  sec_log  <- if (has_tic) .with_limit(r_grid,   ll_log, rho_grid, ll_BC)
  sec_BC   <- if (has_tic) .with_limit(rho_grid, ll_BC,  r_grid,   ll_log)

  col_main <- "black"; col_sec <- "grey60"
  ylim <- range(c(main_log$y, main_BC$y, sec_log$y, sec_BC$y), finite = TRUE)
  ylim <- ylim + c(-0.04, 0.04) * diff(ylim)
  leg_txt <- c(if (has_tic) c("TIC", "Log-likelihood"), "Optimum")
  leg_col <- c(if (has_tic) c(col_main, col_sec), "black")
  leg_lwd <- c(if (has_tic) c(2, 1.5), NA)
  leg_pch <- c(if (has_tic) c(NA, NA), 17)
  leg_lty <- c(if (has_tic) c(1, 1), NA)
  i_r1   <- which(abs(r_grid   - 1) < 1e-8)
  i_rho1 <- which(abs(rho_grid - 1) < 1e-8)
  # one marker for the overall optimum over both families (grid points only)
  o_log <- .grid_max(r_grid, m_log); o_BC <- .grid_max(rho_grid, m_BC)
  best_fam <- if (!is.null(o_log) && (is.null(o_BC) || o_log[2] >= o_BC[2])) 1 else
              if (!is.null(o_BC)) 2 else 0

  if (layout == "panels") {
    oldpar <- par(mfrow = c(1, 2), mar = c(4, 4.2, 2.5, 0.8), mgp = c(2.4, 0.7, 0),
                  tcl = -0.3)
    on.exit(par(oldpar), add = TRUE)
    fam <- list(
      list(main = main_log, sec = sec_log, grid = r_grid, y = m_log,
           title = "Logarithmic transformation", xlab = "r",
           i1 = i_r1, pch1 = 16, lab1 = "r = 1"),
      list(main = main_BC, sec = sec_BC, grid = rho_grid, y = m_BC,
           title = "Box-Cox transformation", xlab = expression(rho),
           i1 = i_rho1, pch1 = 1, lab1 = expression(rho == 1)))
    # choose the legend position first: the emptiest corner of either panel
    for (j in 1:2) {
      f <- fam[[j]]
      fam[[j]]$xlim <- c(0, max(f$main$x, na.rm = TRUE))
      s1 <- .smooth_curve(f$main$x, f$main$y)
      s2 <- if (has_tic) .smooth_curve(f$sec$x, f$sec$y)
      xs <- c(s1$x, s2$x); ys <- c(s1$y, s2$y)
      fam[[j]]$corner <- .free_corner(xs, ys, fam[[j]]$xlim, ylim)
      u <- (xs - fam[[j]]$xlim[1]) / diff(fam[[j]]$xlim); v <- (ys - ylim[1]) / diff(ylim)
      fam[[j]]$crowd <- sum(switch(fam[[j]]$corner,
                                   topleft  = u < 0.5 & v > 0.6, topright = u > 0.5 & v > 0.6,
                                   bottomleft = u < 0.5 & v < 0.4, u > 0.5 & v < 0.4),
                            na.rm = TRUE)
    }
    j_leg <- if (fam[[2]]$crowd < fam[[1]]$crowd) 2 else 1
    for (j in 1:2) {
      f <- fam[[j]]
      plot(NA, xlim = f$xlim, ylim = ylim, xlab = f$xlab,
           ylab = if (j == 1) "Log-likelihood" else "", main = f$title,
           font.main = 1, cex.main = 1)
      if (has_tic) lines(.smooth_curve(f$sec$x, f$sec$y), col = col_sec, lwd = 1.5)
      lines(.smooth_curve(f$main$x, f$main$y), col = col_main, lwd = 2)
      if (mark_points && length(f$i1) == 1 && is.finite(f$y[f$i1])) {
        points(1, f$y[f$i1], pch = f$pch1, cex = if (f$pch1 == 1) 1.4 else 1)
        text(1, f$y[f$i1], labels = f$lab1, pos = 3, offset = 0.8, xpd = NA)
      }
      if (best_fam == j) {
        opt <- if (j == 1) o_log else o_BC
        points(opt[1], opt[2], pch = 17, cex = 1.2)
      }
      if (legend && j == j_leg)
        graphics::legend(f$corner, inset = 0.02, bty = "n", cex = 0.8,
                         legend = leg_txt, col = leg_col, lwd = leg_lwd,
                         lty = leg_lty, pch = leg_pch, seg.len = 2.5)
    }
    return(invisible(NULL))
  }

  # ---- joint layout ----
  oldpar <- par(mar = c(5, 4.5, 3, 3), mgp = c(2.5, 0.5, 0), tcl = -0.25)
  on.exit(par(oldpar), add = TRUE)
  step    <- .axis_step(max(c(main_log$x, main_BC$x), na.rm = TRUE))
  max_r   <- ceiling(max(main_log$x, na.rm = TRUE) / step - 1e-8) * step
  max_rho <- ceiling(max(main_BC$x,  na.rm = TRUE) / step - 1e-8) * step
  xlim    <- c(-max_r, max_rho)
  plot(NA, xlim = xlim, ylim = ylim, xlab = "", ylab = "Log-likelihood", axes = FALSE)
  box()
  sm <- function(cv, sgn) { s <- .smooth_curve(cv$x, cv$y); s$x <- sgn * s$x; s }
  if (has_tic) {
    lines(sm(sec_log, -1), col = col_sec, lwd = 1.5, lty = 2)
    lines(sm(sec_BC,   1), col = col_sec, lwd = 1.5, lty = 1)
  }
  lines(sm(main_log, -1), col = col_main, lwd = 2, lty = 2)
  lines(sm(main_BC,   1), col = col_main, lwd = 2, lty = 1)
  abline(v = 0, lty = 3, col = "grey60")
  ticks_left  <- round(seq(-max_r, 0,       by = step), 2)
  ticks_right <- round(seq(0,      max_rho, by = step), 2)
  axis(1, at = c(ticks_left, ticks_right[-1]), labels = c(abs(ticks_left), ticks_right[-1]))
  axis(2)
  mtext("Transformation parameter", side = 1, line = 3.5)
  mtext("r",             side = 1, at = -0.5 * max_r,   line = 2)
  mtext(expression(rho), side = 1, at =  0.5 * max_rho, line = 2)
  mtext("Logarithmic", side = 3, at = -0.5 * max_r,   cex = 0.9, line = 0.5)
  mtext("Box-Cox",     side = 3, at =  0.5 * max_rho, cex = 0.9, line = 0.5)
  if (mark_points) {
    if (length(i_r1) == 1 && is.finite(m_log[i_r1])) {
      points(-1, m_log[i_r1], pch = 16)
      text(-1, m_log[i_r1], labels = "r = 1", pos = 3, offset = 0.8, xpd = NA)
    }
    if (length(i_rho1) == 1 && is.finite(m_BC[i_rho1])) {
      points(1, m_BC[i_rho1], pch = 1, cex = 1.4)
      text(1, m_BC[i_rho1], labels = expression(rho == 1), pos = 3, offset = 0.8, xpd = NA)
    }
  }
  # one marker: overall optimum over both families
  if (best_fam == 1) points(-o_log[1], o_log[2], pch = 17, cex = 1.2)
  if (best_fam == 2) points(o_BC[1],   o_BC[2],  pch = 17, cex = 1.2)
  if (legend) {
    cvs <- c(list(sm(main_log, -1), sm(main_BC, 1)),
             if (has_tic) list(sm(sec_log, -1), sm(sec_BC, 1)))
    xs <- unlist(lapply(cvs, `[[`, "x")); ys <- unlist(lapply(cvs, `[[`, "y"))
    graphics::legend(.free_corner(xs, ys, xlim, ylim), inset = 0.02, bty = "n",
                     cex = 0.8, legend = leg_txt, col = leg_col, lwd = leg_lwd,
                     lty = leg_lty, pch = leg_pch, seg.len = 2.5)
  }
  invisible(NULL)
}
