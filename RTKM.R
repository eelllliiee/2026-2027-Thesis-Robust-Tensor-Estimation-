set.seed(927)

# capped simplex projection function

# input: 
  # matproj: the matrix to project 
  # a: upper bound on sum of entries for each row 

capped_sim_proj <- function(matproj, a) {
  
}

# RTKM function 

# I changed 1 main thing from the Python version: 
# observations are along the rows and features along the columns, 
# as in standard practice for clustering algorithms in R. 
# The python code does it the other way around. 

# input: 
  # matdat - a data matrix; rows (obs) and columns (vars) 
  # k - how many clusters 
  # alpha - proportion of expected outliers to trim 
  # tol - for convergence, error tolerance 
  # max_iter - for convergence, max number of iterations 
  # init_centers - initial centers 
  # num_members - max num of clusters a data point may belong to 


RTKM <- function(k, alpha, tol, max_iter, init_centers, num_members) {
  
  # number of columns, ie number of data points 
  n <- nrow(matdat)
  # number of values we keep after trimming 
  h <- n - floor(alpha * n)
  
  print("n")
  print(n)
  print("h")
  print(h)
  
  # defining initial centroids guess 
  if (is.null(init_centers)) {centers <- centers[sample(1:n, k), ]}
  else {centers <- init_centers}
  
  # initialise outliers 
  outliers = rep(1, n)
  
  # initialise weights 
  weights = matrix(0, nrow = n, ncol = k) 
  
  # initialise centers 
  centers_old <- centers
  
  # initialise iterations counter 
  iter_count <- 0
  # initialise error
  error <- tol + 1 
  
  # params  
  lam = .5
  dk = 1.1
  ek = 1.1
 
  while (errortot >= tol && iter_count < max_iter) {
    
    # comb cluster w and outlier w 
    # dims: n x k krp 1 x n so you get 
    prod1 <-  weights * outliers
    print("prod1")
    print(prod1)
    
    # 1: update centers
    
    centers_new <- (
      t(prod1) %*% X + centers_old / lam
      ) / (
        colSums(prod1) + 1 / lam)
    print("centers_new")
    print(centers_new)
    
    # squared euclidean norm of each data row (each obs) 
    data_norm = rowSums(mtdat^2, na.rm = TRUE)
    print("data_norm")
    print(data_norm)
    
    # same for new centers 
    centers_norm = rowSums(centers_new^2, na.rm = TRUE)
    print("centers_norm")
    print(centers_norm)
    
    # 2: update weights 
    
    # squared distances between obs and centers 
    # outer product 
    D1 <- outer(data_norm, centers_norm, "+")
    D2 <- D1 - 2 * matdat %*% t(centers_new)
    D <- pmax(D2, 0) # squared distances 
    print("D")
    print(D)
    # this in the python code is: 
    # outliers[:, np.newaxis] * (data_norm[:, np.newaxis] 
    #   - 2 * self.data.T @ centers_new + centers_norm[np.newaxis, :]), num_members)
    
    # gradient (weights)
    # in python code is the first part in the if/else 
    weights_new_gr <- weights - (
      (outliers / dk) * D
    )
    
    # project onto correct simplex depending on if weights sum to 1 
    
    if (num_members == 1){
      print("sum to 1")
      weights_new <- 0
    } 
    else {
      print("don't sum to 1 yet")
      weights_new <- 0 
    }
    
    # 3: update outliers
    
    # reconstruct data 
    data_approx <- weights_new %*% centers_new
    # residuals 
    resids <- datmat - data_approx
    # squared reconstruction error 
    resids_normsq <- rowSums(resids^2) 
    
    # gradient (outliers)
    outliers_new_gr <- outliers - (1 / ek) * resids_normsq
    
    # projection onto simplex 
    # since we have constraint that they sum to h 
    outliers_new <- 0 
    
    # final: check convergence
    
    centers_error <- sqrt(sum((centers_new - centers)^2))
    weights_error <- sqrt(sum((weights_new - weights)^2))
    outliers_error <- sqrt(sum((outliers_new - outliers)^2))
    
    # overall error 
    errortot <- weights_error * dk + outliers_error * ek + centers_error 
    
    # update iteration counter 
    iter_count <- iter_count + 1 
    if (iter_count < max_iter) {print("Iter count:"); print(iter_count)}
    
    # update values for next round 
    centers_old <- centers
    centers <- centers_new
    weights <- weights_new
    outliers <- outliers_new
    
  }
  
  rtkm_clusters <- list(centers = centers, 
                        weights = weights, 
                        outliers = outliers, 
                        iteration_num = iter_count, 
                        did_it_converge = (errortot < tol), 
                        conv_error = errortot)
  return(rtkm_clusters)
}