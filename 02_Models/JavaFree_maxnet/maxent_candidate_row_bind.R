# Bind one-row candidate AICc results from ENMeval or recovered maxnet fits.
# ENMeval and the numeric-recovery fallback may return different optional
# columns. Preserve every diagnostic column, padding unavailable fields
# with NA, instead of throwing on base::rbind(data.frame, data.frame).
maxent_bind_candidate_aicc_rows <- function(rows) {
  if (!length(rows) || any(vapply(rows, is.null, logical(1))))
    stop("Candidate AICc rows are incomplete")
  rows <- lapply(rows, function(x) {
    if (!is.data.frame(x))
      x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (nrow(x) != 1L)
      stop("Expected exactly one AICc row per candidate")
    x
  })
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  normalized <- lapply(rows, function(x) {
    for (col in setdiff(columns, names(x)))
      x[[col]] <- NA
    x[, columns, drop = FALSE]
  })
  do.call(rbind, normalized)
}
