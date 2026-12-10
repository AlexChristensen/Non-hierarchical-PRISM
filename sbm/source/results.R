#%%%%%%%%%%%%%%%%%%%%%%#
#### Obtain Results ####
#%%%%%%%%%%%%%%%%%%%%%%#

# Load packages
library(psych); library(GPArotation); library(igraph); library(compiler)

# Obtain results
obtain_results <- function(samples, condition_df)
{

  # Set error flag
  error_flag <- "original_results" %in% names(samples)

  # Obtain dataset
  return(
    do.call(rbind.data.frame, lapply(samples$data, function(data){

      # Obtain sample size
      N <- dim(data)[1]

      # Obtain dimensionality
      result <- EGAnet:::silent_call(obtain_methods(data))

      # Obtain dimensions
      dimensions <- unlist(result[-c(1:3)])

      # Set up result
      combined_result <- data.frame(
        METHOD = names(result),
        N = N, ERROR = error_flag,
        NDIM = c(
          EGAnet:::nvapply(result[c(1:3)], EGAnet:::unique_length),
          dimensions
        )
      )

      # Attach condition data frame
      return(cbind.data.frame(condition_df, combined_result))

    }))
  )

}

# Compile function
obtain_results <- cmpfun(obtain_results)
