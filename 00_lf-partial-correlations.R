#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Partial Correlations Distribution ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Load packages
library(latentFactoR); library(parallel); library(tidyverse); library(ggplot2)

# Load source functions
source("./source/distributions.R")

# Set conditions
conditions <- expand.grid(
  NFAC = c(1, 3, 5, 7),
  NVAR = c(4, 8, 12),
  LOAD = c(0.50, 0.60, 0.70),
  CORF = c(0.30, 0.60)
)

# Remove extra unidimensional conditions
conditions <- conditions[
  !((conditions$NFAC == 1) & (conditions$CORF %in% c(0.60))),
]

# Set distributions
distributions <- c("beta", "exp", "gamma", "lnorm", "norm", "weibull")

# Set number of conditions
n_conditions <- nrow(conditions)

# Set replicates list
replicates <- vector("list", n_conditions)

# Loop over conditions
for(i in seq_len(n_conditions)){

  # Set condition
  condition <- conditions[i,]

  # Set up condition data frame
  condition_df <- do.call(rbind.data.frame, lapply(seq_len(6), function(x){condition}))

  # Loop over replicates
  replicates[[i]] <- do.call(
    rbind.data.frame, mclapply(
      seq_len(100), function(j){

        # Simulate structure
        structure <- simulate_factors(
          factors = condition$NFAC, variables = condition$NVAR,
          loadings = condition$LOAD, cross_loadings = 0.05,
          correlations = condition$CORF, sample_size = 1
        )

        # Obtain partial correlation matrix
        P <- EGAnet:::cor2pcor(structure$population_correlation)

        # Set lower triangle
        P_lower <- abs(P[lower.tri(P)])

        # Loop over distributions
        output <- lapply(
          distributions, function(distr){
            get_parameters(x = P_lower, distr = distr)
          })

        # Collapse into data frame
        output_df <- do.call(rbind.data.frame, output); row.names(output_df) <- NULL

        # Add replicate
        combined_df <- cbind.data.frame(condition_df, output_df)
        combined_df$REPLICATE <- j

        # Return data frame
        return(combined_df)

      }, mc.cores = 10, mc.preschedule = FALSE
    )
  )

  # Set condition number
  conditon_number <- EGAnet:::format_integer(i, 1)

  # Print progress
  cat(
    paste0(
      "\r Condition ", conditon_number,
      " of ", n_conditions, " completed."
    )
  )

}

# Compile lists
lf_distributions_df <- do.call(rbind.data.frame, replicates)

# Save data frame
save(lf_distributions_df, file = "lf_distributions_df.RData")

# Checkpoint ----

# Load data frame
load(file = "lf_distributions_df.RData")

# Set distributions
distributions <- c("beta", "exp", "gamma", "lnorm", "norm", "weibull")
n_distributions <- length(distributions)

# Check for maximum log-likelihood
output <- lf_distributions_df %>%
  group_by(NFAC, NVAR, LOAD, CORF, REPLICATE) %>%
  summarize(logLik = which.max(logLik))

# Check table
frequency <- tabulate(output$logLik)

# Print proportions
structure(
  round(frequency / sum(frequency), 3),
  names = distributions
)

# Compute minimal differences between likelihoods
differences <- matrix(
  0, nrow = n_distributions, ncol = n_distributions,
  dimnames = list(distributions, distributions)
)

# Loop over distributions
for(i in seq_len(n_distributions)){

  # Store value
  first <- lf_distributions_df$logLik[lf_distributions_df$distr == distributions[i]]

  # Compute differences with second value
  for(j in seq_len(n_distributions)){
    differences[i,j] <- round(mean((first - lf_distributions_df$logLik[lf_distributions_df$distr == distributions[j]]) > 2, na.rm = TRUE), 3)
  }

}

# Rename distributions
colnames(differences) <- row.names(differences) <- c(
  "Beta", "Exponential", "Gamma", "Log-Normal", "Normal", "Weibull"
)

# Construct heatmap
ll_heat <- EGAnet:::ggheatmap(differences, type = "full", color = "lightgrey") +
  scale_fill_gradient2(low = "white", high = "#5DC09A") +
  geom_text(aes(label = EGAnet:::format_decimal(Values, 3))) +
  labs(
    x = "Worse Fitting Distribution",
    y = expression("Better Fitting Distribution (" * Delta * "LL" > 2 * ")"),
    title = "Pairwise Log-Likelihood Comparison",
    fill = "Proportion"
  ) +
  theme(
    panel.background = element_blank(), axis.ticks = element_blank(),
    legend.title = element_text(hjust = 0.5),
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
  ) +
  guides(fill = guide_colorbar(ticks.colour = "darkgrey"))

# Print plot
ll_heat

# Check margins
margin_df <- data.frame(
  better_than = rowSums(differences),
  worse_than = colSums(differences),
  ratio = rowSums(differences) / colSums(differences)
)

# Print
print(margin_df, digits = 2)

# Summary of parameters
weibull_df <- lf_distributions_df[lf_distributions_df$distr == "weibull",]

# Shape
hist(weibull_df$param1, breaks = "FD")
weibull_df %>%
  group_by(NFAC, NVAR, LOAD) %>%
  reframe(tibble::as_tibble_row(as.list(summary(param1))))

# Scale
hist(weibull_df$param2, breaks = "FD")
weibull_df %>%
  group_by(NFAC, NVAR, LOAD) %>%
  reframe(tibble::as_tibble_row(as.list(summary(param2))))

## ---- Simulate -------------------------------------------------------------
n <- 10000

x1 <- psychNetwoRk:::weibull_xoshiro(n, shape = 5,    scale = 0.12)
x2 <- psychNetwoRk:::weibull_xoshiro(n, shape = 0.80, scale = 0.03)

df <- data.frame(
  x = c(x1, x2),
  distribution = factor(
    rep(c("Weibull(k = 5, \u03bb = 0.12)", "Weibull(k = 0.80, \u03bb = 0.03)"),
        each = n)
  )
)

## ---- Theoretical densities (for comparison) -------------------------------
grid <- seq(1e-4, max(df$x), length.out = 1000)
theo <- data.frame(
  x = rep(grid, 2),
  y = c(dweibull(grid, shape = 5,    scale = 0.12),
        dweibull(grid, shape = 0.80, scale = 0.03)),
  distribution = factor(rep(levels(df$distribution), each = length(grid)),
                        levels = levels(df$distribution))
)

## ---- Plot -----------------------------------------------------------------
p <- ggplot() +
  geom_density(
    data = df,
    aes(x = x, fill = distribution, colour = distribution),
    alpha = 0.35, linewidth = 0.8,
    bounds = c(0, Inf)            # reflection boundary correction at 0
  ) +
  geom_line(
    data = theo,
    aes(x = x, y = y, colour = distribution),
    linetype = "dashed", linewidth = 0.6
  ) +
  coord_cartesian(ylim = c(0, 15)) +   # density of k < 1 diverges at x = 0
  labs(
    x = "x",
    y = "Density",
    fill = NULL, colour = NULL,
    caption = "Solid: kernel density estimate (n = 10,000). Dashed: theoretical Weibull density."
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

print(p)

# Summary of parameters
lognormal_df <- lf_distributions_df[lf_distributions_df$distr == "lnorm",]

# Take a look at unidimensional
quantile(lognormal_df$param1[lognormal_df$NFAC == 1], probs = c(0.05, 0.95))
quantile(lognormal_df$param2[lognormal_df$NFAC == 1], probs = c(0.05, 0.95))
