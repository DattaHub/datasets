rgendir <- function(size,num_cat,shape1, shape2)
{
  p <- matrix(0, size, num_cat)

  for(i in 1:size){
    Z <- sapply(1:num_cat, function(i) rbeta(1, shape1[i], shape2[i]))
    p[i,1] <- Z[1]
    p[i,2:num_cat] <- sapply(2:num_cat, function(i) Z[i] * prod(1 - Z[1:(i-1)]))
  }
  return(p)
}
