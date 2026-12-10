#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Partial Correlations Distribution ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Load packages
library(psychNetwoRk); library(parallel); library(tidyverse); library(ggplot2)

# Load source functions
source("./source/distributions.R")

# Set conditions (same as 02_generate-conditions.R)
conditions <- expand.grid(
  BLOCKS = c(1, 3, 5, 7),
  NODES = c(4, 8, 12),
  WITHIN = c(0.85, 0.95),
  BETWEEN = c(0.10, 0.20),
  DIFFUSION = c(0.10, 0.20)
)

# Set for unidimensional conditions
## Remove WITHIN
conditions <- conditions[
  !((conditions$BLOCKS == 1) & (conditions$WITHIN == 0.85)),
]
## Remove BETWEEN
conditions <- conditions[
  !((conditions$BLOCKS == 1) & (conditions$BETWEEN == 0.20)),
]
## Remove DIFFUSION
conditions <- conditions[
  !((conditions$BLOCKS == 1) & (conditions$DIFFUSION == 0.20)),
]
## Set BETWEEN and DIFFUSION to zero
conditions$BETWEEN[conditions$BLOCKS == 1] <- 0
conditions$DIFFUSION[conditions$BLOCKS == 1] <- 0

# Remove row names
row.names(conditions) <- NULL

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
  condition_df <- do.call(rbind.data.frame, lapply(seq_along(distributions), function(x){condition}))

  # Set density matrix
  DM <- matrix(condition$BETWEEN, nrow = condition$BLOCKS, ncol = condition$BLOCKS)
  diag(DM) <- condition$WITHIN

  # Loop over replicates
  replicates[[i]] <- do.call(
    rbind.data.frame, mclapply(
      seq_len(100), function(j){

        # Simulate structure (regenerate on failure)
        while(TRUE){

          # Simulate structure
          structure <- try(simulate_sbm(
            nodes = condition$NODES, blocks = condition$BLOCKS,
            density_matrix = DM, diffusion = condition$DIFFUSION,
            sample_size = 1, negative_proportion = 0
          ), silent = TRUE)

          # Check for success
          if(!is(structure, "try-error")){
            break
          }

        }

        # Obtain partial correlation matrix
        P <- EGAnet:::cor2pcor(structure$population_correlation)

        # Set lower triangle
        P_lower <- abs(P[lower.tri(P)])

        # Keep only edges that are present in the network
        # (SBM networks are sparse; zeros are structural, not part
        # of the edge weight distribution and break most MLE fits)
        P_lower <- P_lower[P_lower > 1e-08]

        # Loop over distributions
        output <- lapply(
          distributions, function(distr){
            get_parameters(x = P_lower, distr = distr)
          })

        # Collapse into data frame
        output_df <- do.call(rbind.data.frame, output); row.names(output_df) <- NULL

        # Add replicate and number of edges
        combined_df <- cbind.data.frame(condition_df, output_df)
        combined_df$REPLICATE <- j
        combined_df$EDGES <- length(P_lower)

        # Return data frame
        return(combined_df)

      }, mc.cores = 10, mc.preschedule = FALSE
    )
  )

  # Set condition number
  condition_number <- EGAnet:::format_integer(i, 1)

  # Print progress
  cat(
    paste0(
      "\r Condition ", condition_number,
      " of ", n_conditions, " completed."
    )
  )

}

# Compile lists
sbm_distributions_df <- do.call(rbind.data.frame, replicates)

# Save data frame
save(sbm_distributions_df, file = "sbm_distributions_df.RData")

# Checkpoint ----

# Load data frame
load(file = "sbm_distributions_df.RData")

# Set distributions
distributions <- c("beta", "exp", "gamma", "lnorm", "norm", "weibull")
n_distributions <- length(distributions)

# Check for maximum log-likelihood
output <- sbm_distributions_df %>%
  group_by(BLOCKS, NODES, WITHIN, BETWEEN, DIFFUSION, REPLICATE) %>%
  summarize(logLik = ifelse(all(is.na(logLik)), NA_integer_, which.max(logLik)), .groups = "drop")

# Check table
frequency <- tabulate(output$logLik, nbins = n_distributions)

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
  first <- sbm_distributions_df$logLik[sbm_distributions_df$distr == distributions[i]]

  # Compute differences with second value
  for(j in seq_len(n_distributions)){
    differences[i,j] <- round(mean((first - sbm_distributions_df$logLik[sbm_distributions_df$distr == distributions[j]]) > 2, na.rm = TRUE), 3)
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
weibull_df <- sbm_distributions_df[sbm_distributions_df$distr == "weibull",]

# Remove extremes
weibull_df <- weibull_df[weibull_df$param1 < 10,]

# Shape
hist(weibull_df$param1, breaks = "FD")
weibull_df %>%
  group_by(BLOCKS, NODES) %>%
  reframe(tibble::as_tibble_row(as.list(summary(param1))))

# Scale
hist(weibull_df$param2, breaks = "FD")
weibull_df %>%
  group_by(BLOCKS, NODES) %>%
  reframe(tibble::as_tibble_row(as.list(summary(param2))))

# Take a look at unidimensional
weibull_df %>%
  filter(BLOCKS == 1) %>%
  dplyr::select(param1, param2) %>%
  summary()

# Multidimensional
weibull_df %>%
  filter(BLOCKS != 1) %>%
  dplyr::select(param1, param2) %>%
  summary()

# Summary of parameters
normal_df <- sbm_distributions_df[sbm_distributions_df$distr == "norm",]

# Take a look at unidimensional
normal_df %>%
  filter(BLOCKS == 1) %>%
  dplyr::select(param1, param2) %>%
  summary()
