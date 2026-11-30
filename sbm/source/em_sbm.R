#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#### Two-part planted-partition block model: classification EM (commented) ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# ------------------------------------------------------------------------------
# WHAT THIS DOES
# ------------------------------------------------------------------------------
# Given a population network (a weighted, symmetric matrix) and the TRUE number
# of blocks K, it finds the partition of the nodes into K blocks that maximizes
# the likelihood of a two-part block model, then checks whether that partition
# equals the true one. This is the network analogue of "fit an EFA with the true
# number of factors to the population matrix and see whether it recovers the
# true factor membership".
#
# NOTATION
#   n          number of nodes
#   K          number of blocks (supplied, = true number of blocks)
#   A          n x n absolute weights, symmetric, zero diagonal
#   E          n x n logical; E[i, j] = TRUE if an edge exists (A[i, j] > tol)
#   W          n x n edge weights (= A; only used where E is TRUE)
#   z          length-n integer vector of block labels in 1..K
#
# THE MODEL (this is the generating model class of your simulation)
#   Block labels:   z_i ~ Categorical(pi)                 (pi = block proportions)
#   Edge existence: E_ij ~ Bernoulli(p_in)  if z_i == z_j (same block, "within")
#                   E_ij ~ Bernoulli(p_out) if z_i != z_j (different block, "between")
#   Edge weights:   |w_ij| given E_ij = 1 ~ Weibull(shape_in,  scale_in)  if within
#                                          Weibull(shape_out, scale_out) if between
#   This is exactly your generator's edge-existence structure (one WITHIN
#   density on the diagonal of the density matrix, one BETWEEN density
#   everywhere else). The weight part is an approximation, because `diffusion`
#   places the top-ranked weights within blocks, so within-block weights are
#   not exactly Weibull.
#
# THE OBJECTIVE (complete-data / classification log-likelihood)
#   l_c(z, theta) = sum over dyads i<j of
#                     E_ij       * [ log p_s + log f_s(W_ij) ]
#                   + (1 - E_ij) *   log(1 - p_s)
#                 + sum over nodes i of log pi_{z_i}
#   where s = "in" if z_i == z_j and "out" otherwise, and f_s is the Weibull
#   density for class s. Everything is maximized over BOTH the labels z and the
#   parameters theta = (p_in, p_out, shape/scale in and out, pi).
#
# WHY A "CLASSIFICATION" (HARD-ASSIGNMENT) EM
#   In a block model the labels are dependent given the edges (every dyad
#   involves two labels), so the exact posterior over labels, needed for a
#   standard E-step, is intractable. Instead each node is assigned to its single
#   best block (a hard assignment), which makes the algorithm coordinate ascent
#   on l_c: alternate (a) maximize over theta given z (M-step) and (b) maximize
#   over each z_i given theta and the other labels (classification step). Each
#   step can only keep l_c the same or increase it, so a run converges to a
#   local maximum. Different random starts can reach different local maxima,
#   which is why we use many starts.
#
# DEPENDENCIES
#   psychNetwoRk:::weibull_mle (your helper), igraph::compare (for the ARI)
# STATUS
#   Not yet run in R; the same algorithm was prototyped in Python.
# ------------------------------------------------------------------------------


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Weibull fit with a fallback ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Maximum likelihood Weibull for a vector of positive weights.
# A block of 4 nodes has only 6 within-block dyads, so some classes can have
# very few (or identical) weights. The Weibull MLE is unstable then, so fall
# back to an exponential (shape = 1, scale = mean), which is a Weibull special
# case and needs only the mean.
pp_weibull <- function(x)
{

  # Weibull is defined on positive values only
  x <- x[x > 0]

  # Too few (< 3) or all-identical values: fall back to the exponential
  if(length(x) < 3 || length(unique(x)) < 2){
    return(c(shape = 1, scale = if(length(x)) mean(x) else 0.1))
  }

  # Otherwise use the profile-likelihood MLE from your helpers
  return(psychNetwoRk:::weibull_mle(x))

}


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### M-step: parameters given labels (+ dyad LL) ####
#### Maximum likelihood estimates given z        ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Given the current labels z, compute:
#   - the ML parameters (p_in, p_out, Weibull in / out, pi)
#   - two n x n matrices, ll_in and ll_out: the log-likelihood of each dyad IF it
#     were a within-block dyad (ll_in) or a between-block dyad (ll_out), using the
#     parameters just estimated. The classification step only needs these two
#     matrices (see `pp_cem`).
pp_mstep <- function(z, E, W, K)
{

  # Number of nodes
  n <- length(z)

  # TRUE where two nodes currently share a block
  same <- outer(z, z, "==")

  # Use each dyad once: the lower triangle (the matrix is symmetric)
  lower <- lower.tri(E)

  # Dyads currently within a block / between blocks
  within <- lower & same
  between <- lower & !same

  # Keep probabilities away from 0 and 1 so log(p) and log(1 - p) stay finite
  clamp <- function(p){min(max(p, 1e-06), 1 - 1e-06)}

  # ML edge probabilities = proportion of dyads that have an edge, by class
  # (0.5 only if a class has no dyads at all, e.g. every block has one node)
  p_in  <- if(any(within))  clamp(mean(E[within]))  else 0.5
  p_out <- if(any(between)) clamp(mean(E[between])) else 0.5

  # ML Weibull parameters on the weights of EXISTING edges, by class
  wb_in  <- pp_weibull(W[within & E])
  wb_out <- pp_weibull(W[between & E])

  # Log-likelihood of every dyad under one class's parameters (p, wb):
  #   edge present: log(p) + log Weibull density of the weight
  #   edge absent:  log(1 - p)
  # `ifelse` evaluates both branches for every cell and then picks one. The
  # Weibull density at W = 0 (absent edges) can be Inf or -Inf, but it is never
  # picked, so it does not matter.
  dyad_ll <- function(p, wb){
    out <- ifelse(
      E,
      log(p) + dweibull(W, shape = wb[["shape"]], scale = wb[["scale"]], log = TRUE),
      log1p(-p)
    )

    # A node is not a dyad with itself: zero the diagonal so it never
    # contributes to any sum below
    diag(out) <- 0

    out
  }

  # Return parameters and the two dyad log-likelihood matrices
  return(
    list(
      ll_in = dyad_ll(p_in, wb_in),       # dyad log-likelihood if within
      ll_out = dyad_ll(p_out, wb_out),    # dyad log-likelihood if between
      pi = tabulate(z, nbins = K) / n,    # ML block proportions (counts / n)
      p = c(within = p_in, between = p_out),
      weibull = rbind(within = wb_in, between = wb_out)
    )
  )

}


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Complete-data log-likelihood of a labeling ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# l_c(z, theta_hat(z)): the objective evaluated at labels z, with the
# parameters set to their ML values for those labels. Used to (a) compare
# starts, and (b) compare the true partition with the fitted partition.
pp_loglik <- function(z, E, W, K)
{

  # ML parameters and dyad log-likelihoods for these labels
  par <- pp_mstep(z, E, W, K)

  # For each dyad use the "within" log-likelihood if the two labels match,
  # otherwise the "between" log-likelihood
  ll <- ifelse(outer(z, z, "=="), par$ll_in, par$ll_out)

  # Sum over the lower triangle (each dyad once) plus the label prior term
  return(sum(ll[lower.tri(ll)]) + sum(log(par$pi[z])))

}


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### One classification EM run from a given labeling `z` ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Each "sweep" is: M-step (estimate parameters from current labels), then visit
# every node once, in random order, and move it to its best block.
#
# THE KEY IDENTITY (why the update is cheap):
# Hold all other labels fixed. If node i were in block r, its edges to every
# other node j would be scored as within (ll_in) when z_j == r, and as
# between (ll_out) otherwise:
#
#   LL(i in r) = sum_{j != i} [ 1(z_j == r) * ll_in[i, j]
#                             + 1(z_j != r) * ll_out[i, j] ]
#              = sum_{j != i} ll_out[i, j]                 <- same for every r
#              + sum_{j: z_j == r} (ll_in[i, j] - ll_out[i, j])
#
# The first term does not depend on r, so it cannot change which block wins.
# With D = ll_in - ll_out, the score for block r is therefore
#
#   score(i, r) = sum_{j: z_j == r} D[i, j]  +  log(pi_r)
#
# and the best block is the one with the largest score. Writing the labels as an
# n x K indicator matrix Z (Z[j, r] = 1 if z_j == r), the vector of scores over
# all r is simply  D[i, ] %*% Z  (+ log pi). Because the diagonal of D is zero,
# node i's own current label never contributes.
pp_cem <- function(z, E, W, K, max_sweeps = 100L)
{

  # Number of nodes
  n <- length(z)

  for(sweep in seq_len(max_sweeps)){

    # M-step: parameters (and dyad log-likelihoods) from the current labels.
    # They are held FIXED for the rest of this sweep
    par <- pp_mstep(z, E, W, K)

    # Gain in log-likelihood of treating each dyad as within instead of between
    D <- par$ll_in - par$ll_out

    # Indicator matrix of current labels: Z[j, r] = 1 if node j is in block r
    Z <- matrix(0, nrow = n, ncol = K)
    Z[cbind(seq_len(n), z)] <- 1

    # Log block proportions (floored so an empty block cannot give -Inf)
    log_pi <- log(pmax(par$pi, 1e-12))

    # Block sizes, tracked so no block is ever emptied
    counts <- tabulate(z, nbins = K)

    # Did any label move in this sweep?
    changed <- FALSE

    # Visit nodes in random order, so results do not depend on node ordering
    for(i in sample.int(n)){

      # score(i, r) for every candidate block r (see the identity above)
      score <- drop(D[i, , drop = FALSE] %*% Z) + log_pi

      # Best block for node i, with all other labels held fixed
      best <- which.max(score)

      # Move only if (a) a different block is better and (b) the current block
      # would not be left empty (keeps exactly K non-empty blocks)
      if(best != z[i] && counts[z[i]] > 1){

        # Update the indicator matrix IMMEDIATELY so nodes visited later in this
        # sweep see node i's new label (sequential / coordinate-wise updates)
        Z[i, z[i]] <- 0
        Z[i, best] <- 1

        # Update block sizes
        counts[z[i]] <- counts[z[i]] - 1
        counts[best] <- counts[best] + 1

        # Update the label itself and note that something changed
        z[i] <- best
        changed <- TRUE

      }

    }

    # Converged: a full sweep without any move is a (local) fixed point.
    # Each node move cannot decrease l_c (given theta), and the M-step cannot
    # decrease it (given z), so the sequence of l_c values never goes down
    if(!changed){
      break
    }

  }

  # Final labels and their complete-data log-likelihood
  return(list(z = z, loglik = pp_loglik(z, E, W, K)))

}


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Iterated local search (optional) ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Local search around a fitted solution: randomly reassign a few nodes (a
# "kick"), re-optimize with classification EM, and keep the result only if the
# likelihood improves. Helps escape local maxima that a pure random start
# can get stuck in (typical failure: two true blocks merged, another split).
pp_ils <- function(fit, E, W, K, iterations, size)
{

  # Number of nodes
  n <- length(fit$z)

  for(iteration in seq_len(iterations)){

    # Start from the current best labels
    z <- fit$z

    # Kick: give `size` randomly chosen nodes random new labels
    z[sample.int(n, size)] <- sample.int(K, size, replace = TRUE)

    # Skip kicks that leave a block empty (we need exactly K blocks)
    if(length(unique(z)) < K){
      next
    }

    # Re-optimize from the kicked labels
    candidate <- pp_cem(z, E, W, K)

    # Accept only strict improvements in log-likelihood
    if(candidate$loglik > fit$loglik){
      fit <- candidate
    }

  }

  return(fit)

}


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Multi-start fit on a network and number of blocks ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# `A`              symmetric weight matrix (e.g., Omega_pseudo)
# `K`              number of blocks (the true number of blocks)
# `nstart`         number of random starts (like the random rotation starts in
#                  an EFA with geomin)
# `ils_iterations` local-search iterations on the best start (0 = skip)
# `perturb_size`   nodes reassigned per local-search kick
# `tol`            weights with |w| <= tol are treated as "no edge"
# `max_sweeps`     cap on sweeps per run
# Use set.seed() before calling for reproducible results (starts and node
# orders use R's random number generator).
fit_planted_partition <- function(
    A, K, nstart = 100L, ils_iterations = 50L, perturb_size = 4L,
    tol = 1e-08, max_sweeps = 100L
)
{

  # Absolute values (only weight size matters here), symmetrize, zero diagonal
  A <- abs((A + t(A)) / 2); diag(A) <- 0

  # Edge existence and weights. For the pseudo-true network the zeros are exact
  # (the known graph's zero pattern); `tol` guards against numerical zeros
  E <- A > tol
  W <- A

  # Number of nodes
  n <- nrow(A)

  # Multi-start: the likelihood surface has many local maxima, so run the
  # classification EM from many random labelings and keep the best
  best <- NULL
  start_logliks <- numeric(nstart)
  for(start in seq_len(nstart)){

    # Random balanced start: every block gets about n / K nodes, none empty.
    # (rep_len cycles 1..K to length n; `sample` shuffles them)
    fit <- pp_cem(sample(rep_len(seq_len(K), n)), E, W, K, max_sweeps)

    # Record this start's final log-likelihood (useful for seeing how many
    # starts reach the best solution)
    start_logliks[start] <- fit$loglik

    # Keep the highest-likelihood solution so far
    if(is.null(best) || fit$loglik > best$loglik){
      best <- fit
    }

  }

  # Polish the best solution with the local search (see pp_ils)
  if(ils_iterations > 0){
    best <- pp_ils(best, E, W, K, ils_iterations, min(perturb_size, n))
  }

  # Final parameter estimates at the best labeling (for inspection)
  par <- pp_mstep(best$z, E, W, K)

  return(
    list(
      membership = best$z,               # estimated partition (labels arbitrary)
      loglik = best$loglik,              # its complete-data log-likelihood
      start_logliks = start_logliks,     # log-likelihood reached by each start
      edge_probability = par$p,          # estimated p_in and p_out
      weibull = par$weibull              # estimated Weibull parameters
    )
  )

}