#%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Obtain Results ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Optional overrides (set before sourcing this script):
#   run_ids   : condition numbers to (re)generate; default is all conditions
#   n_cores   : number of cores for mclapply; default is 50
#   skip_sudo : TRUE to skip the sudo cache dropping (no password needed)
if(!exists("skip_sudo")) skip_sudo <- FALSE
if(!exists("n_cores")) n_cores <- 50

# Provide password once, then keep sudo alive for as long as this R process lives
if(!skip_sudo){
  system("sudo -v")
  system(sprintf(
    "( while kill -0 %d 2>/dev/null; do sudo -n -v; sleep 60; done ) >/dev/null 2>&1 &",
    Sys.getpid()))
  system("sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches'")
}

# Make sure environment has single threaded applications
Sys.setenv(BLIS_NUM_THREADS = "1")
Sys.setenv(AOCL_NUM_THREADS = "1")
Sys.setenv(OMP_NUM_THREADS = "1")
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

# Create directory
dir.create("./results", showWarnings = FALSE)

# Load packages
library(psychNetwoRk); library(parallel); library(tidyverse)

# Load source functions
source("./source/methods.R")
source("./source/results.R")

# Set conditions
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

# Number of conditions
n_conditions <- nrow(conditions)
n_digits <- latentFactoR:::digits(n_conditions) - 1

# Number of methods (rows returned per dataset by `obtain_results`)
n_methods <- 10

# Conditions to run
# if(!exists("run_ids")) run_ids <- seq_len(n_conditions)

run_ids <- c(10, 24, 33, 50, 70)

# Loop over results
for(i in run_ids){

  # Obtain condition
  condition <- conditions[i,]

  # Set up condition data frame
  condition_df <- do.call(
    rbind.data.frame, lapply(seq_len(n_methods), function(x){condition})
  )

  # Set condition number
  condition_number <- latentFactoR:::format_integer(i, n_digits)

  # Load condition
  load(file = paste0("./conditions/condition_", condition_number, ".RData"))

  # Generate replicate results
  replicate_results <- mclapply(
    seq_along(replicate), function(j){

      # Obtain result (base and error)
      result <- do.call(
        rbind.data.frame, lapply(replicate[[j]], obtain_results, condition_df)
      )

      # Remove row names
      row.names(result) <- NULL

      # Return result
      return(result)

    }, mc.cores = n_cores, mc.preschedule = FALSE
  )

  # Check for failed replicates (try-error or NULL from killed workers)
  failed <- !vapply(replicate_results, is.data.frame, logical(1))
  if(any(failed)){
    warning(
      "Condition ", condition_number, ": failed replicates ",
      paste(which(failed), collapse = ", "), call. = FALSE
    )
  }

  # Save condition
  save(replicate_results, file = paste0("./results/condition_", condition_number, ".RData"))

  # Remove replicate
  rm(replicate, replicate_results)
  gc(verbose = FALSE)
  if(!skip_sudo){
    system("sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches'")
  }

  # Print update
  cat(paste0("\r Run ", condition_number, " of ", n_conditions, " completed."))

}

# Load results
FILES <- list.files("./results")
sbm_results <- do.call(rbind.data.frame, lapply(FILES, function(file){
  load(paste0("./results/", file))
  return(do.call(rbind.data.frame, replicate_results))
}))

# Save results
save(sbm_results, file = "sbm_results.RData")

# Summary of results
sbm_results %>%
  group_by(METHOD, BLOCKS, NODES, ERROR) %>%
  summarize(
    PC = mean(NDIM == BLOCKS, na.rm = TRUE),
    MAE = mean(abs(NDIM - BLOCKS), na.rm = TRUE),
    MBE = mean(NDIM - BLOCKS, na.rm = TRUE)
  ) %>% as.data.frame() %>% print(digits = 2)
