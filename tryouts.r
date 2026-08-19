
#set.seed(123)

data <- create_data(n_sim=50000, tau=40, log_rr=log(2.5))

cuts <- seq(0, 1000, 100)
d_cens <- apply_interval_censoring(data, tau=40, cens_width=100,
                                   cuts=cuts)

# keep only those individuals where the event does not overlap with exposure
d_cens[, .any_overlap := any(A & Y), by=.id]
d_test <- subset(d_cens, .any_overlap == FALSE)

# calculate needed time durations
d_test[, dur_Y := fifelse(Y==TRUE, dur, 0)]
d_test <- d_test[, .(c_ik = sum(dur_Y), d_ik = sum(dur)), by=c(".id", ".cut")]

# transform into needed matrices
c_mat <- as.matrix(dcast(d_test, .id ~ .cut, value.var="c_ik", fill=0)[, -".id"])
d_mat <- as.matrix(dcast(d_test, .id ~ .cut, value.var="d_ik", fill=0)[, -".id"])

loglik_baseline <- function(log_lambda, c_mat, d_mat) {
  
  lambda <- exp(log_lambda)
  
  numerator <- c_mat %*% lambda
  denominator <- d_mat %*% lambda
  
  sum(
    log(numerator) -
      log(denominator)
  )
}

fit <- optim(
  par = rep(0, length(cuts)-2),
  fn = function(par) {
    
    log_lambda <- c(0, par)
    
    -loglik_baseline(
      log_lambda,
      c_mat,
      d_mat
    )
  },
  method = "BFGS"
)

lambda_hat <- exp(c(0, fit$par))

lambda_hat



