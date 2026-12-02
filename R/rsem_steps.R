#' What was done to a table
#'
#' The functions of this package add a line to the table they return (the attribute `"steps"`),
#' so that a table at the end of a pipe tells how it was made.
#'
#' @param x A table made by [rsem_read()] or one of the functions that take and return a table.
#' @param format `"text"` for the original character vector or `"records"`
#'   for a data frame with step order, operation, description and parameters.
#' @return A character vector with one element per step, oldest first; `character(0)` for a table
#'   that was not made by this package.
#' @examples
#' x <- data.frame(S1 = c(5, 0), S2 = c(7, 1), row.names = c("g1", "g2"))
#' rsem_steps(x)
#' @export
rsem_steps <- function(x, format = "text") {
  format <- .choice(format, c("text", "records"), "format")
  st <- attr(x, "steps", exact = TRUE)
  if (is.null(st)) st <- character(0)
  if (format == "text") return(st)
  params <- rep(list(NULL), length(st))
  detail <- attr(x, "step_details", exact = TRUE)
  if (length(detail)) params[seq_along(detail)] <- detail
  out <- data.frame(step = seq_along(st), operation = sub("[: ].*$", "", st), description = st)
  out$parameters <- I(params)
  out
}

.record_step_params <- function(x, params) {
  details <- attr(x, "step_details", exact = TRUE)
  details[length(rsem_steps(x))] <- list(params)
  attr(x, "step_details") <- details
  x
}
