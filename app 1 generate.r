
# function to generate tensors: 

gen_tensor <- function(n_clusters, # how many clusters 
                       n_slices,   # how many matrices 
                       n_cellwise, # how many cellwise outliers 
                       noise_sd,   # how 1 slice varies around center 
                       outlier_sd) # how far outliers are 
  
  { 
  # randomly assign a cluster to each slice 
  true_clusters <- sample(rep(seq(1:n_clusters), length.out = n_slices), replace = F)
  
  # sample cluster centers 
  true_centers <- sample(1:10, n_clusters, replace = F)
  
  # make all the matrices without outliers 
  all_matrices <- list()
  for (i in 1:n_slices) { 
    # cluster of slice i -> what is the cluster number -> what is its centre
    all_matrices[[i]] <- array(
      rnorm(25, 
            mean = true_centers[true_clusters[i]], 
            sd = noise_sd), 
      c(5, 5))
  }
  print(all_matrices)

  # randomly select cellwise outlier indices (WITH replacement)
  slice_index <- sample(1:n_slices, n_cellwise, replace = T)
  slice_row <- sample(1:5, n_cellwise, replace = T)
  slice_col <- sample(1:5, n_cellwise, replace = T)
  
  # add to each slice 
  for (i in 1:n_cellwise) {
    # add cellwise error
    all_matrices[[slice_index[i]]][slice_row[i], slice_col[i]] <- 
      all_matrices[[slice_index[i]]][slice_row[i], slice_col[i]] + 
      rnorm(1, sd = outlier_sd)
    
  }
  all_matrices <- simplify2array(all_matrices)
  mytensor <- as.tensor(all_matrices)
  
  return(mytensor)

}


