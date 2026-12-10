#%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Bifactor Population Fit ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Load packages
library(lavaan); library(compiler)

# Bifactor fit to a population correlation matrix
# One general factor (all variables) + one specific factor per block
# (using the TRUE block membership). All factors are orthogonal.
bifactor_fit <- function(R, membership, starts = 5)
{

  # Set variables
  R <- as.matrix(R)
  p <- ncol(R)
  blocks <- sort(unique(membership))
  K <- length(blocks)
  variables <- paste0("V", seq_len(p))
  dimnames(R) <- list(variables, variables)

  # Fill result with missing values (returned on failure)
  empty <- list(
    general = rep(NA_real_, p), specific = rep(NA_real_, p),
    uniqueness = rep(NA_real_, p), implied_R = NULL,
    fit = c(CFI = NA_real_, TLI = NA_real_, RMSEA = NA_real_, SRMR = NA_real_),
    ECV = NA_real_, omega_H = NA_real_, omega_S = rep(NA_real_, K),
    converged = FALSE, heywood = NA, model = "bifactor"
  )

  # A bifactor model is not identified with one block
  # (the specific factor is the general factor)
  if(K == 1){
    empty$model <- "unidimensional"
    model <- paste0("G =~ ", paste(variables, collapse = " + "))
  }else{
    model <- paste(c(
      paste0("G =~ ", paste(variables, collapse = " + ")),
      vapply(seq_len(K), function(k){
        paste0("S", k, " =~ ", paste(variables[membership == blocks[k]], collapse = " + "))
      }, character(1))
    ), collapse = "\n")
  }

  # Fit model (ML on a population matrix; sample size does not change the estimates)
  # Residual variances are bounded at zero (and loadings within [-1, 1]) to avoid
  # improper solutions; several random starts guard against local optima
  fit_once <- function(start_seed)
  {

    # Set random starting values (first start is lavaan's default)
    if(start_seed == 0){
      args <- list()
    }else{
      set.seed(start_seed)
      template <- lavaan(
        model, sample.cov = R, sample.nobs = 1e6, orthogonal = TRUE,
        auto.var = TRUE, std.lv = TRUE, do.fit = FALSE
      )
      table <- parTable(template)
      free <- table$op == "=~"
      table$start[free] <- runif(sum(free), 0.15, 0.55)
      args <- list(start = table)
    }

    # Fit
    return(try(suppressWarnings(do.call(lavaan, c(list(
      model = model, sample.cov = R, sample.nobs = 1e6, orthogonal = TRUE,
      auto.var = TRUE, std.lv = TRUE, estimator = "ML",
      bounds = "standard", control = list(iter.max = 10000)
    ), args))), silent = TRUE))

  }

  # Run starts and retain lowest discrepancy among converged fits
  fits <- lapply(0:starts, fit_once)
  ok <- vapply(fits, function(x){
    !is(x, "try-error") && lavInspect(x, "converged")
  }, logical(1))
  if(!any(ok)){
    return(empty)
  }
  fit <- fits[ok][[which.min(vapply(fits[ok], function(x){
    fitMeasures(x, "fmin")[[1]]
  }, numeric(1)))]]

  # Obtain loadings
  lambda <- lavInspect(fit, "est")$lambda
  general <- lambda[, "G"]
  specific <- rep(0, p)
  if(K > 1){
    for(k in seq_len(K)){
      specific[membership == blocks[k]] <- lambda[membership == blocks[k], paste0("S", k)]
    }
  }

  # Implied correlation matrix (unit diagonal)
  uniqueness <- diag(lavInspect(fit, "est")$theta)
  implied_R <- tcrossprod(general) + tcrossprod(lambda[, colnames(lambda) != "G", drop = FALSE])
  diag(implied_R) <- 1

  # Degrees of freedom
  df <- p * (p - 1) / 2 - ifelse(K == 1, p, 2 * p)

  # Population fit indices (same function used for the EFA fits)
  fit_indices <- try(latentFactoR::obtain_fit_indices(
    R_model = implied_R, R = R, sample_size = Inf, df = df
  ), silent = TRUE)
  if(is(fit_indices, "try-error")){
    fit_indices <- empty$fit
  }

  # Explained common variance and omega
  total <- sum(general)^2
  omega_S <- vapply(seq_len(K), function(k){
    if(K == 1) return(NA_real_)
    index <- membership == blocks[k]
    sum(specific[index])^2 / (sum(R[index, index]))
  }, numeric(1))

  # Return results
  return(list(
    general = general, specific = specific, uniqueness = uniqueness,
    implied_R = implied_R, fit = fit_indices,
    ECV = sum(general^2) / (sum(general^2) + sum(specific^2)),
    omega_H = total / sum(R),
    omega_S = omega_S,
    converged = TRUE,
    heywood = any(uniqueness < 1e-04) || any(abs(c(general, specific)) > 1),
    model = empty$model
  ))

}

# Compile function
bifactor_fit <- cmpfun(bifactor_fit)
