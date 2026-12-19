# Categorical background representation for maxnet with raster-wide AICc.
# Inspect file-backed rasters in blocks; never load the full landscape.
# Deliberately selected rare-category background cells are recorded separately
# from the KDE/uniform sample. No category is relabeled or extrapolated.
maxnet_ensure_categorical_coverage <- function(
    env, categorical_variables, selected_cells, occ_cells,
    valid_values, inside_area, get_values, results_directory,
    random_seed, minimum_background_per_class = 20,
    sampling_method = "kde", chunk_cells = 100000) {
  if (!length(categorical_variables)) return(as.numeric(selected_cells))
  if (!all(categorical_variables %in% names(env)))
    stop("Unknown categorical predictors in background coverage check")
  if (!is.finite(minimum_background_per_class) ||
      minimum_background_per_class < 2)
    stop("categorical_background_min_per_class must be at least 2")
  minimum_background_per_class <- as.integer(minimum_background_per_class)
  if (minimum_background_per_class > 1000)
    stop("Categorical coverage quota above 1000 is not supported")
  if (identical(sampling_method, "fixed")) {
    stop("Categorical background coverage cannot change FIXED background points. ",
         "Use KDE/uniform sampling or ensure the fixed background points ",
         "include all raster categorical levels.")
  }
  ncol_env <- terra::ncol(env)
  nrows <- terra::nrow(env)
  row_step <- max(1, floor(chunk_cells / ncol_env))
  originals <- unique(as.numeric(selected_cells))
  excluded <- c(unique(as.numeric(occ_cells)), originals)
  before <- get_values(originals)
  if (!all(valid_values(before))) stop("Existing background has invalid predictors")
  coverage <- new.env(hash = TRUE, parent = emptyenv())
  # Cache the count of sampled background records by categorical code.
  for (v in categorical_variables) {
    tab <- table(as.character(before[[v]]))
    for (lev in names(tab)) {
      key <- paste(v, lev, sep = "__CATLEVEL__")
      assign(key, list(variable = v, level = lev,
                       before = as.integer(tab[[lev]]),
                       eligible = 0, cells = numeric(0), priorities = numeric(0)),
             envir = coverage)
    }
  }
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(random_seed) + 51812)
  terra::readStart(env)
  on.exit(terra::readStop(env), add = TRUE)
  message("Checking all valid raster categories in disk-backed blocks ...")
  for (r in seq.int(1, nrows, by = row_step)) {
    nr <- min(row_step, nrows - r + 1)
    dat <- terra::readValues(env, row = r, nrows = nr, dataframe = TRUE)
    names(dat) <- names(env)
    eligible <- which(valid_values(dat))
    if (!length(eligible)) next
    cells <- (as.double(r) - 1) * ncol_env + eligible
    keep <- !(cells %in% excluded)
    cells <- cells[keep]
    eligible <- eligible[keep]
    if (!length(cells)) next
    area_ok <- inside_area(terra::xyFromCell(env[[1]], cells))
    if (!all(area_ok)) {
      cells <- cells[area_ok]
      eligible <- eligible[area_ok]
    }
    if (!length(cells)) next
    for (v in categorical_variables) {
      values <- as.character(dat[[v]][eligible])
      for (level in unique(values)) {
        if (is.na(level) || !nzchar(level)) next
        key <- paste(v, level, sep = "__CATLEVEL__")
        item <- if (exists(key, envir = coverage, inherits = FALSE))
          get(key, envir = coverage) else
          list(variable = v, level = level, before = 0,
               eligible = 0, cells = numeric(0), priorities = numeric(0))
        id <- which(values == level)
        item$eligible <- item$eligible + length(id)
        # Uniform random priorities give a reproducible representative sample
        # across every raster block, not just the first block visited.
        ps <- stats::runif(length(id))
        want <- min(minimum_background_per_class, length(id))
        ix <- order(ps)[seq_len(want)]
        cand_cells <- c(item$cells, cells[id[ix]])
        cand_ps <- c(item$priorities, ps[ix])
        keep_n <- min(minimum_background_per_class, length(cand_cells))
        order_ix <- order(cand_ps)[seq_len(keep_n)]
        item$cells <- cand_cells[order_ix]
        item$priorities <- cand_ps[order_ix]
        assign(key, item, envir = coverage)
      }
    }
  }
  keys <- ls(coverage, all.names = TRUE)
  if (!length(keys)) stop("No eligible categorical raster cells were found")
  additions <- numeric(0)
  for (key in sort(keys)) {
    item <- get(key, envir = coverage)
    count_now <- item$before
    if (length(additions)) {
      added_data <- get_values(additions)
      count_now <- count_now + sum(as.character(added_data[[item$variable]]) == item$level)
    }
    needed <- max(0, minimum_background_per_class - count_now)
    if (!needed) next
    candidates <- item$cells[!(item$cells %in% c(excluded, additions))]
    if (length(candidates)) {
      additions <- c(additions, head(candidates, needed))
    }
  }
  final <- c(originals, additions)
  after <- get_values(final)
  diagnostics <- lapply(sort(keys), function(key) {
    z <- get(key, envir = coverage)
    data.frame(predictor = z$variable, category = z$level,
               background_before = z$before,
               background_after = sum(as.character(after[[z$variable]]) == z$level),
               candidate_cells_available = z$eligible,
               required_background = minimum_background_per_class,
               stringsAsFactors = FALSE)
  })
  report <- do.call(rbind, diagnostics)
  write.csv(report,
            file.path(results_directory, "categorical_background_coverage.csv"),
            row.names = FALSE)
  if (length(additions)) {
    write.csv(data.frame(raster_cell = additions),
              file.path(results_directory, "categorical_background_added_cells.csv"),
              row.names = FALSE)
    message("Added ", length(additions),
            " deliberately sampled categorical-coverage background cells; see ",
            "categorical_background_coverage.csv")
  }
  too_few <- report$background_after < 2
  if (any(too_few)) {
    bad <- report[too_few, , drop = FALSE]
    stop("Insufficient eligible training background cells for categorical values: ",
         paste(paste0(bad$predictor, "=", bad$category), collapse = ", "),
         ". Review categorical_background_coverage.csv and consider merging ",
         "rare categories using a documented, ecologically justified rule.")
  }
  below_quota <- report$background_after < minimum_background_per_class
  if (any(below_quota)) {
    warning("Some raster classes have fewer than the requested ",
            minimum_background_per_class, " background points. ",
            "A CV training split may still omit a rare category; see ",
            "categorical_background_coverage.csv", call. = FALSE)
  }
  final
}

# Inventory only; NEVER adds or moves background points. Used when categorical
# supplementation is off so omitted model support is explicitly documented.
maxnet_inventory_categories <- function(env, categorical_variables,
                                        results_directory, chunk_cells = 100000L) {
  if (!length(categorical_variables)) return(invisible(NULL))
  counts <- new.env(hash = TRUE, parent = emptyenv())
  row_step <- max(1L, as.integer(floor(chunk_cells / terra::ncol(env))))
  terra::readStart(env)
  on.exit(terra::readStop(env), add = TRUE)
  for (first in seq.int(1L, terra::nrow(env), by = row_step)) {
    dat <- terra::readValues(env, row=first,
      nrows=min(row_step, terra::nrow(env)-first+1L), dataframe=TRUE)
    names(dat) <- names(env)
    dat <- dat[stats::complete.cases(dat), , drop=FALSE]
    if (!nrow(dat)) next
    for (v in categorical_variables) {
      tab <- table(as.character(dat[[v]]), useNA="no")
      for (cat in names(tab)) {
        key <- paste(v, cat, sep="\r")
        before <- if (exists(key, envir=counts, inherits=FALSE)) get(key, envir=counts) else 0
        assign(key, before + as.numeric(tab[[cat]]), envir=counts)
      }
    }
  }
  keys <- ls(counts, all.names=TRUE)
  parts <- strsplit(keys, "\r", fixed=TRUE)
  output <- data.frame(predictor=vapply(parts, `[`, "",1),
    category=vapply(parts, `[`, "",2),
    environmentally_valid_raster_cells=vapply(keys, function(k) get(k,envir=counts), numeric(1)),
    stringsAsFactors=FALSE)
  output <- output[order(output$predictor, output$category),,drop=FALSE]
  write.csv(output, file.path(results_directory,"categorical_raster_inventory.csv"),row.names=FALSE)
  invisible(output)
}

maxnet_report_training_category_support <- function(inventory, occ_swd, bg_swd,
                                                    categorical_variables,
                                                    destination, fold = "full_data") {
  if (is.null(inventory) || !length(categorical_variables)) return(invisible(NULL))
  in_training <- lapply(categorical_variables, function(v)
    sort(unique(c(as.character(occ_swd[[v]]),as.character(bg_swd[[v]])))))
  names(in_training) <- categorical_variables
  out <- lapply(seq_len(nrow(inventory)), function(i) {
    v <- inventory$predictor[i]
    cat <- as.character(inventory$category[i])
    np <- sum(as.character(occ_swd[[v]]) == cat, na.rm=TRUE)
    nb <- sum(as.character(bg_swd[[v]]) == cat, na.rm=TRUE)
    data.frame(fold=fold, predictor=v, category=cat,
      valid_raster_cells=inventory$environmentally_valid_raster_cells[i],
      training_occurrences=np,training_background=nb,
      response_estimable=(np+nb>0L && length(in_training[[v]]) >= 2L),
      status=if (np+nb == 0) "unrepresented_NO_PREDICTION" else
         if (length(in_training[[v]]) < 2L) "predictor_omitted_only_one_training_class" else
         if (np+nb < 20) "low_representation_no_augmentation" else "represented",
      stringsAsFactors=FALSE)
  })
  tab <- do.call(rbind,out)
  write.csv(tab, destination,row.names=FALSE)
  absent <- tab[!tab$response_estimable,,drop=FALSE]
  if (nrow(absent)) warning("No training records for categorical predictor levels: ",
    paste(paste0(absent$predictor,"=",absent$category),collapse=", "),
    ". Their suitability will be NoData (NA), not zero. See ",
    basename(destination), call.=FALSE)
  invisible(tab)
}
