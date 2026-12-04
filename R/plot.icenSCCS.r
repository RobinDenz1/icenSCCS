
## S3 plot method for icenSCCS objects
#' @importFrom data.table data.table
#' @importFrom data.table :=
#' @importFrom rlang .data
#' @importFrom ggplot2 ggplot
#' @importFrom ggplot2 aes
#' @importFrom ggplot2 geom_hline
#' @importFrom ggplot2 geom_step
#' @importFrom ggplot2 theme_minimal
#' @importFrom ggplot2 labs
#' @importFrom ggplot2 theme
#' @importFrom ggplot2 geom_histogram
#' @importFrom ggplot2 geom_density
#' @importFrom ggplot2 geom_line
#' @importFrom ggplot2 element_text
#' @importFrom ggplot2 after_stat
#' @export
plot.icenSCCS <- function(x, time_grid=NULL, ...) {
  
  requireNamespace("ggplot2", quietly=TRUE)
  
  y <- time <- .time <- density <- NULL
  
  # relative baseline hazard plot
  if (x$inputs$basehaz=="piecewise") {
    
    # create plotdata and normalize estimates
    scale <- stats::median(x$lambda)
    
    plotdata <- data.table(time=x$inputs$cuts,
                           y=c(x$lambda, x$lambda[length(x$lambda)]))
    plotdata[, y := y / scale]
    
    # plot it
    p1 <- ggplot(plotdata, aes(x=time, y=y)) +
      geom_hline(yintercept=1, linetype="dashed") +
      geom_step() +
      theme_minimal() +
      labs(x=NULL, y="Relative baseline hazard",
           title="Estimated relative baseline hazard") +
      theme(plot.title=element_text(hjust=0.5))
    
  } else if (x$inputs$basehaz=="smooth") {
    
    if (is.null(time_grid)) {
      time_grid <- c(x$inputs$min_t,
                     sort(unique(x$inputs$exposures[[x$inputs$time]])),
                     x$inputs$max_t)
    }
    
    # get the spline, as previously
    M <- splines2::mSpline(
      x = time_grid,
      knots = x$inputs$knots,
      degree = x$inputs$degree,
      Boundary.knots = c(x$inputs$min_t, x$inputs$max_t),
      intercept = TRUE
    )
    
    # fill with fitted values and normalize
    lambda_t <- drop(M %*% x$gamma)
    lambda_t <- lambda_t / mean(lambda_t)
    plotdata <- data.table(time=time_grid, y=lambda_t)
    
    p1 <- ggplot(plotdata, aes(x=time, y=y)) +
      geom_hline(yintercept=1, linetype="dashed") +
      geom_line() +
      theme_minimal() +
      labs(x=NULL, y="Relative baseline hazard",
           title="Estimated relative baseline hazard") +
      theme(plot.title=element_text(hjust=0.5))
  }
  
  # exposure density plot
  p2 <- ggplot(x$inputs$exposures, aes(x=.data[[x$inputs$time]])) +
    geom_histogram(aes(y=after_stat(density)), bins=30, fill="skyblue",
                   color="white", alpha=0.7) +
    geom_density(color="red", linewidth=1.2) +
    labs(x="Time",y="Density", title="Exposure Density") +
    theme_minimal() +
    theme(plot.title=element_text(hjust=0.5))
  
  # put together
  if (x$inputs$basehaz=="constant") {
    out <- p2
  } else {
    requireNamespace("cowplot", quietly=TRUE)
    out <- cowplot::plot_grid(p1, p2, ncol=1)
  }
  
  return(out)
}
