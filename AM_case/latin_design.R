
library(lhs)
library(dplyr)


set.seed(123)

# Define design parameters
n_samples <- 30  # Sample quantity
n_quantitative <- 4  # The number of quantitative factors
n_qualitative <- 1  # The number of qualitative factors
qualitative_levels <- 4  # The number of levels of qualitative factors

# Generate Latin hypercube sampling
lhs_design <- randomLHS(n_samples, n_quantitative + n_qualitative)

# Define the range of quantitative factors
quantitative_ranges <- matrix(
  c(200, 230,    
    0.1, 0.3,     
    10, 30,  
    60, 80),   
  nrow = n_quantitative, 
  ncol = 2, 
  byrow = TRUE
)

# Convert quantitative factors
for(i in 1:n_quantitative) {
  lhs_design[, i] <- qunif(lhs_design[, i], 
                           min = quantitative_ranges[i, 1], 
                           max = quantitative_ranges[i, 2])
}

# Convert qualitative factors
qualitative_col <- n_quantitative + 1
lhs_design[, qualitative_col] <- cut(lhs_design[, qualitative_col], 
                                     breaks = qualitative_levels, 
                                     labels = paste0("Level", 1:qualitative_levels))


df_design <- as.data.frame(lhs_design)
colnames(df_design) <- c(
  paste0("Quant", 1:n_quantitative),
  "QualFactor"
)

# Display the design results
print("Results of Latin hypercube design:")
print(df_design)


write.csv(df_design, "latin_hypercube_design.csv", row.names = FALSE)