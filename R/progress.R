#' Create a throttled console progress display
#'
#' @param total Number of progress stages in the complete fit.
#' @return Function of completed stages and stage label that writes to the standard error stream.
#' @noRd
.fit_progress <- function(total) {
  previous_width <- 0L
  previous_stage <- ""
  last_update <- -Inf
  function(done, stage) {
    now <- proc.time()[["elapsed"]]
    if (stage == previous_stage && now - last_update < 0.1) return(invisible(NULL))
    fraction <- done / total
    filled <- floor(24 * fraction)
    line <- sprintf("[%s%s] %3d%%  %s", strrep("=", filled), strrep(" ", 24 - filled),
                    floor(100 * fraction), stage)
    width <- nchar(line, type = "width")
    cat("\r", line, strrep(" ", max(0L, previous_width - width)), sep = "", file = stderr())
    flush(stderr())
    previous_width <<- width
    previous_stage <<- stage
    last_update <<- now
    invisible(NULL)
  }
}
