#' Fit Weighted NPMLE for Survival Data with Recurrent or Competing Events
#'
#' Estimates the weighted nonparametric maximum likelihood estimator (wNPMLE)
#' for the marginal mean function of recurrent events in the presence of a
#' competing terminal event (\code{type = "recurrent"}), or for the
#' subdistribution of a competing risk (\code{type = "cmprsk"}). Two
#' transformation models are supported: the Box-Cox model and the logarithmic
#' model.
#'
#' @param formula A formula of the form \code{Surv(time, status) ~ covariates},
#'   where \code{status} takes value \code{1} for a recurrent event
#'   (\code{type = "cmprsk"}: the event of interest), \code{2} for the
#'   terminal event (\code{type = "cmprsk"}: the competing event), and
#'   \code{0} for censoring.
#' @param data A data frame containing the variables in \code{formula} and
#'   an \code{id} column identifying subjects.
#' @param id Name of the subject identifier column in \code{data}
#'   (default: \code{"id"}).
#' @param type Type of analysis: \code{"recurrent"} (default; recurrent
#'   events with a competing terminal event, one or more rows per subject) or
#'   \code{"cmprsk"} (competing risks, one row per subject). A future version
#'   will add \code{"cmprsk_ltrc"} (competing risks with left truncation and
#'   right censoring).
#' @param model Transformation model: \code{"boxcox"} (default) or
#'   \code{"log"}.
#' @param rho Box-Cox parameter rho for \code{model = "boxcox"} (default 1:
#'   the Ghosh-Lin model, or the Fine-Gray model for \code{type = "cmprsk"}).
#'   For \code{model = "log"}, use \code{r}; \code{rho} is still accepted
#'   there for backward compatibility.
#' @param r Parameter r of the logarithmic model,
#'   \code{G(x) = log(1 + r*x) / r}, for \code{model = "log"} (default 1:
#'   the proportional odds model). Not used for \code{model = "boxcox"}.
#' @param tau Follow-up truncation time. Kaplan-Meier censoring weights are
#'   truncated at \code{tau}. If \code{NULL} (default), uses the maximum
#'   observed time.
#' @param se Variance estimation method: \code{"sandwich_adj"} (default,
#'   sandwich with censoring correction), \code{"sandwich"} (plain sandwich),
#'   \code{"fisher"} (inverse Hessian), or \code{"none"}.
#' @param init_beta Initial values for regression coefficients (default: all
#'   zeros).
#' @param control A list of control parameters passed to \code{\link[stats]{nlminb}}.
#' @param silent Suppress TMB output (default: \code{TRUE}).
#'
#' @return An object of class \code{"wnpmle"} with components:
#'   \item{coefficients}{Estimated regression coefficients (beta).}
#'   \item{se}{Standard errors for the regression coefficients.}
#'   \item{Lambda}{Estimated cumulative baseline mean function, evaluated at
#'     the recurrent event times.}
#'   \item{lambda}{Estimated baseline increments.}
#'   \item{event_times}{Recurrent event times at which Lambda is estimated.}
#'   \item{loglik}{Log-likelihood at the optimum.}
#'   \item{vcov}{Full variance-covariance matrix for (beta, Lambda).}
#'   \item{model}{Transformation model used.}
#'   \item{rho}{Transformation parameter used.}
#'   \item{tau}{Truncation time used.}
#'   \item{n}{Number of subjects.}
#'   \item{n_events}{Named vector: recurrent events, terminal events, censored.}
#'   \item{convergence}{Convergence message from \code{nlminb}.}
#'   \item{call}{The matched call.}
#'
#' @details
#' **Analysis types:** \code{type = "recurrent"} models the marginal mean
#' \eqn{\mu(t \mid z) = G\{e^{\beta^T z}\Lambda(t)\}} of recurrent events with a
#' competing terminal event (Bellach and Kosorok, 2026).
#' \code{type = "cmprsk"} models the cumulative incidence of the event of
#' interest, \eqn{F_1(t \mid z) = 1 - \exp[-G\{e^{\beta^T z}\Lambda(t)\}]}
#' (Bellach, Kosorok, Rüschendorf and Fine, 2019); \eqn{\rho = 1} in the
#' Box-Cox model is the Fine-Gray model. For \code{type = "cmprsk"}, subjects
#' observed beyond \code{tau}, and the last subjects once the Kaplan-Meier
#' estimate of the censoring distribution drops below 0.05, are censored just
#' after \code{tau}; the result has class \code{c("wnpmle_cmprsk", "wnpmle")},
#' and \code{predict()} returns cumulative incidences.
#'
#' **Transformation models:** The two models differ in the link function \eqn{G}:
#' \itemize{
#'   \item **Box-Cox**: \eqn{G(x) = ((1 + x)^\rho - 1) / \rho}, with
#'     \eqn{G(x) \to \log(1+x)} as \eqn{\rho \to 0}.
#'   \item **Logarithmic**: \eqn{G(x) = \log(1 + r \cdot x) / r}, with
#'     \eqn{G(x) \to x} as \eqn{r \to 0}.
#' }
#' Both are estimated via automatic differentiation using TMB. The sandwich
#' variance estimator accounts for the estimation of the censoring weights.
#' The censoring-corrected sandwich adds an influence function correction
#' for the Kaplan-Meier censoring weight estimation.
#'
#' @references
#' Bellach, A. and Kosorok, M.R. (2026). Pseudo-likelihood regression for the
#' marginal rate of recurrent events with a competing terminal event.
#' \emph{arXiv preprint} arXiv:2605.25934. \doi{10.48550/arXiv.2605.25934}
#'
#' Bellach, A., Kosorok, M.R., Rüschendorf, L. and Fine, J.P. (2019). Weighted NPMLE for the
#' subdistribution of a competing risk. \emph{Journal of the American
#' Statistical Association}, 114(525), 259-270. \doi{10.1080/01621459.2017.1401540}
#'
#' @examples
#'  \donttest{
#'   library(survival)
#'   data("bladder2", package = "survival")
#'   bladder2_prepped <- bladder_prep()
#' 
#'   fit <- wnpmle_fit(Surv(time, status) ~ treat + num + size,
#'                     data = bladder2_prepped, id = "id",
#'                     model = "log", r = 1)
#'   summary(fit)
#'
#'   # competing risks: liver transplant (event of interest) versus
#'   # death or withdrawal from the waiting list (competing events)
#'   tp <- survival::transplant
#'   tp <- tp[tp$futime > 0 & complete.cases(tp), ]
#'   tp$status <- ifelse(tp$event == "ltx", 1,
#'                       ifelse(tp$event == "censored", 0, 2))
#'   fit_fg <- wnpmle_fit(Surv(futime, status) ~ age + sex + abo, data = tp,
#'                        type = "cmprsk", model = "boxcox", rho = 1)  # Fine-Gray
#'   summary(fit_fg)
#' }
#'
#' @export
wnpmle_fit <- function(formula,
                       data,
                       id      = "id",
                       type    = c("recurrent", "cmprsk",
                                   "cmprsk_ltrc"),
                       model   = c("boxcox", "log"),
                       rho     = 1,
                       r       = NULL,
                       tau     = NULL,
                       se      = c("sandwich_adj", "sandwich",
                                   "fisher", "none"),
                       init_beta = NULL,
                       control   = list(),
                       silent    = TRUE) {

  cl    <- match.call()
  type  <- match.arg(type)
  model <- match.arg(model)
  se    <- match.arg(se)

  if (!is.null(r)) {
    if (model == "boxcox")
      stop("'r' is the parameter of the logarithmic model (model = \"log\"); ",
           "use 'rho' for model = \"boxcox\".", call. = FALSE)
    if (!missing(rho))
      stop("give either 'r' or 'rho' for model = \"log\", not both.", call. = FALSE)
    rho <- r
  }
  # ---- transformation parameter: negative -> 0; 0 -> limiting model ----
  if (!is.numeric(rho) || length(rho) != 1 || is.na(rho))
    stop("the transformation parameter must be a single number.", call. = FALSE)
  pname <- if (model == "boxcox") "rho" else "r"
  if (rho < 0) {
    message(pname, " must be >= 0; ", pname, " = ", rho, " was set to 0.")
    rho <- 0
  }
  if (rho == 0) {
    if (model == "boxcox") {
      message("rho = 0 is the limiting case G(x) = log(1 + x); ",
              "computed as the log model with r = 1.")
      model <- "log"
    } else {
      message("r = 0 is the limiting case G(x) = x; ",
              "computed as the Box-Cox model with rho = 1.")
      model <- "boxcox"
    }
    rho <- 1
  }


  if (type == "cmprsk") {
    return(.wnpmle_fit_cmprsk(formula, data, id, model, rho, tau, se,
                              init_beta, control, silent, cl))
  }
  if (type == "cmprsk_ltrc") {
    stop("type = \"cmprsk_ltrc\" is not yet implemented.")
  }

  # ---- 1. Parse formula and data ----
  # Extract time and status variable names from the Surv() call in the formula
  resp <- as.character(formula[[2]])
  # resp is like c("Surv", "time", "status") or c("survival::Surv", "time", "status")
  if (!grepl("Surv", resp[1]) || length(resp) < 3)
    stop("Response must be a Surv object: Surv(time, status)")

  time_var   <- resp[2]
  status_var <- resp[3]

  if (!time_var %in% names(data))
    stop("Time variable '", time_var, "' not found in data.")
  if (!status_var %in% names(data))
    stop("Status variable '", status_var, "' not found in data.")

  time_col   <- data[[time_var]]
  status_col <- as.integer(data[[status_var]])

  # build covariate matrix from RHS of formula
  rhs_formula <- formula
  rhs_formula[[2]] <- NULL
  cov_mat <- model.matrix(rhs_formula, data)[, -1, drop = FALSE]
  # terms and factor levels, so that predict() can handle factor covariates
  rhs_terms <- stats::delete.response(stats::terms(rhs_formula, data = data))
  rhs_xlev  <- stats::.getXlevels(rhs_terms, stats::model.frame(rhs_terms, data))

  if (!id %in% names(data))
    stop("Column '", id, "' not found in data.")
  id_vec <- as.integer(factor(data[[id]]))

  if (!all(status_col %in% 0:2))
    stop("status must be 0 (censored), 1 (recurrent event), or 2 (terminal event).")

  # ---- 2. Build working data frame ----
  mydata <- data.frame(
    id     = id_vec,
    time   = time_col,
    status = status_col
  )
  mydata <- cbind(mydata, as.data.frame(cov_mat))
  covars <- colnames(cov_mat)

  mydata <- mydata[order(mydata$time), ]
  row.names(mydata) <- NULL
  mydata$ind <- seq_len(nrow(mydata))

  n    <- nrow(mydata)
  numi <- length(unique(mydata$id))

  mydata$status1 <- as.integer(mydata$status == 1)
  mydata$status2 <- as.integer(mydata$status == 2)
  mydata$status0 <- as.integer(mydata$status == 0)
  mydata$dimind  <- as.integer(mydata$status != 1)

  num1 <- sum(mydata$status1)
  num2 <- sum(mydata$status2)
  numc <- sum(mydata$status0)
  n02  <- num2 + numc

  if (num1 == 0) stop("No recurrent events (status == 1) found.")
  zeng_lin <- (num2 == 0)   # no terminal events: reduce to Zeng-Lin (plain NPMLE)
  if (zeng_lin && se != "none") {
    message("No terminal events found: fitting Zeng-Lin model (plain NPMLE). ",
            "Switching variance estimator to 'sandwich'.")
    se <- "sandwich"
  }

  # ---- 3. Truncation time ----
  if (is.null(tau)) tau <- max(mydata$time)

  # ---- 4. KM censoring weights ----
  # When num2==0 (Zeng-Lin): kmc=1 for all (weights are known, not estimated)
  if (zeng_lin) {
    mydata$kmc <- 1
  } else {
    risk      <- numi - cumsum(mydata$dimind[seq_len(n - 1)])
    kmc_start <- (1 - 1 / (numi - 1))^(mydata$status[1] == 0)
    mydata$kmc <- kmc_start *
      c(1, cumprod((1 - 1 / risk)^mydata$status0[seq(2, n)]))
    i_tau <- max(which(mydata$time <= tau), 0L)
    if (i_tau > 0L) mydata$kmc[i_tau:n] <- mydata$kmc[i_tau]
  }

  # ---- 5. Subsets ----
  M   <- mydata
  M1  <- M[M$status == 1, , drop = FALSE]
  M02 <- M[M$status != 1, , drop = FALSE];  M02$idM02 <- seq_len(nrow(M02))
  Mc  <- M02[M02$status == 0, , drop = FALSE]
  M2  <- M02[M02$status == 2, , drop = FALSE]

  cova   <- data.matrix(M[, covars, drop = FALSE])
  cov1   <- cova[M$status1 == 1, , drop = FALSE]
  cov2   <- cova[M$status2 == 1, , drop = FALSE]
  cov02  <- cova[M$status1 != 1, , drop = FALSE]
  covc   <- cova[M$status0 == 1, , drop = FALSE]
  numcov <- ncol(cova)

  # indicator matrices (outer product form, consistent with simulation code)
  M3 <- outer(M1$ind,  M1$ind,  FUN = ">=") * 1L
  M5 <- outer(Mc$ind,  M1$ind,  FUN = ">=") * 1L
  M6 <- outer(M2$ind,  M1$ind,  FUN = ">=") * 1L

  wnew <- matrix(0, nrow = num2, ncol = num1)
  for (i in seq_len(num2))
    wnew[i, ] <- (M1$ind > M2$ind[i]) * (M1$kmc / M2$kmc[i])

  # ---- 6. TMB index vectors ----
  ind1  <- M1$ind
  ind02 <- M02$ind
  ind2  <- M2$ind

  if (model == "boxcox") {
    # BC cpp: idx02 values -1..num1-1
    idx02 <- as.integer(findInterval(ind02, ind1)) - 1L
    idx2  <- as.integer(findInterval(ind2,  ind1)) - 1L
    stopifnot(min(idx02) >= -1L, max(idx02) <= num1 - 1L)
  } else {
    # log cpp: idx02 values 0..num1 (no -1L)
    idx02 <- as.integer(findInterval(ind02, ind1))
    idx2  <- as.integer(findInterval(ind2,  ind1)) - 1L
    stopifnot(min(idx02) >= 0L, max(idx02) <= num1)
  }
  if (length(idx2) > 0) stopifnot(min(idx2) >= -1L, max(idx2) <= num1 - 1L)

  kmc1_tmb <- as.numeric(M1$kmc)
  kmc2_tmb <- as.numeric(M2$kmc)

  # ---- 7. TMB data and parameters ----
  rho_val  <- as.numeric(rho)

  data_tmb <- list(
    model = .wnpmle_tmb_model(model, part = "fit"),
    cov1  = cov1,
    cov2  = cov2,
    cov02 = cov02,
    idx02 = idx02,
    idx2  = idx2,
    kmc1  = kmc1_tmb,
    kmc2  = kmc2_tmb
  )
  if (model == "boxcox") {
    data_tmb$rho <- rho_val
  } else {
    data_tmb$r <- rho_val
  }

  beta_init <- if (!is.null(init_beta)) init_beta else rep(0, numcov)
  parameters <- list(
    beta  = beta_init,
    alpha = rep(log(1 / num1), num1)
  )

  # ---- 8. Fit ----
  obj <- TMB::MakeADFun(data_tmb, parameters, DLL = "wnpmle", silent = silent)
  opt <- nlminb(obj$par, obj$fn, obj$gr, control = control)

  est        <- obj$env$parList(opt$par)
  beta_hat   <- est$beta
  lambda_hat <- exp(est$alpha)
  Lambda_hat <- cumsum(lambda_hat)
  names(beta_hat) <- covars

  loglik <- -opt$objective

  # time points for Lambda
  t4 <- sum(M1$time < tau / 4)
  t2 <- sum(M1$time < tau / 2)
  t1 <- sum(M1$time < tau + 0.1)

  # transformation for Lambda (from alpha to lambda parameterisation)
  J       <- diag(c(rep(1, numcov), lambda_hat))
  Mtrafo  <- rbind(
    cbind(diag(numcov),            matrix(0, numcov, num1)),
    cbind(matrix(0, num1, numcov), M3)
  )

  # ---- 9. Variance estimation ----
  vcov_mat <- NULL
  tic_pen <- NA_real_
  se_beta  <- rep(NA_real_, numcov)
  se_Lambda <- rep(NA_real_, num1)

  if (se != "none") {
    H_theta <- obj$he(opt$par)
    V_theta <- tryCatch(
      chol2inv(chol(H_theta)),
      error = function(e) {
        warning("Hessian is not positive definite; using pseudoinverse.")
        MASS::ginv(H_theta)
      }
    )
    breadi   <- J %*% V_theta %*% t(J)
    breadinv <- Mtrafo %*% breadi %*% t(Mtrafo)

    if (se == "fisher") {
      vcov_mat <- breadinv
    }

    if (se %in% c("sandwich", "sandwich_adj")) {
      # subject-wise scores (derivative of the negative log-likelihood,
      # i.e. -eta_i in the paper), computed with TMB
      gradi <- .compute_score_tmb(
        model, data_tmb, parameters, opt$par,
        numcov, num1, numi, lambda_hat, M1, M2, M02, silent = silent
      )

      if (se == "sandwich_adj" && !zeng_lin) {
        # censoring correction (kappa_i in the paper), computed with TMB.
        # gradi is on the negative log-likelihood scale, so the correction is
        # subtracted: -(eta_i + kappa_i) = gradi - psi_subj
        psi_subj <- .censoring_correction_tmb(
          model, data_tmb, parameters, opt$par,
          numi, M1, M2, M02, silent = silent
        )
        gradi_eff <- gradi - psi_subj
      } else {
        gradi_eff <- gradi
      }

      meat     <- crossprod(gradi_eff)    # sum over subjects of gradi_i gradi_i^T
      tic_pen <- sum(breadi * meat)
      sandw    <- Mtrafo %*% breadi %*% meat %*% t(breadi) %*% t(Mtrafo)
      vcov_mat <- sandw
    }

    se_all    <- sqrt(pmax(diag(vcov_mat), 0))
    se_beta   <- se_all[seq_len(numcov)]
    se_Lambda <- se_all[numcov + seq_len(num1)]
    names(se_beta) <- covars
  }

  structure(
    list(
      coefficients = beta_hat,
      se           = se_beta,
      Lambda       = Lambda_hat,
      se_Lambda    = se_Lambda,
      lambda       = lambda_hat,
      event_times  = M1$time,
      loglik       = loglik,
      vcov         = vcov_mat,
      tic_penalty = tic_pen,
      model        = model,
      type         = type,
      rho          = rho,
      tau          = tau,
      n            = numi,
      n_events     = c(recurrent = num1, terminal = num2, censored = numc),
      zeng_lin     = zeng_lin,
      t_grid       = c(tau4 = t4, tau2 = t2, tau = t1),
      convergence  = opt$message,
      call         = cl,
      # internal objects needed for predict/plot
      .M1          = M1,
      .M02         = M02,
      .covars      = covars,
      .terms       = rhs_terms,
      .xlevels     = rhs_xlev
    ),
    class = "wnpmle"
  )
}
