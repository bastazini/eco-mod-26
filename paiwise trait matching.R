trait_matching <- function(i, j, delta_i, delta_j){
  if (abs(i - j) < 0.5 * (delta_i + delta_j)) {
    return("match")
  } else {
    return("mismatch")
  }
}



trait_matching(1, 2, 0.7, 0.9)



interactions <- data.frame(
  mean_i = c(1,2,3,4,5), 
  mean_j = c(3,1,3,6,7),
  delta_i = abs(rnorm(5, 0.5, 0.2)),
  delta_j = abs(rnorm(5, 0.5, 0.2))
)

interactions$Iij <- mapply(
  trait_matching,
  interactions$mean_i,
  interactions$mean_j,
  interactions$delta_i,
  interactions$delta_j
)
interactions
