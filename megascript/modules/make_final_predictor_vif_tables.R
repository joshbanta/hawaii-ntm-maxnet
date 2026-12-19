# =============================================================================
# HAWAI'I NTM: FRESH VIF TABLES FOR PREDICTORS ACTUALLY FITTED
# =============================================================================
# Called by run_hawaii_megascript.R in paper_outputs/final_predictor_vif/
# Reports VIF for CURRENT fitted model predictors ONLY. No previous VIF files
# or Pearson/VIF screening diagnostics are read. No model is refitted.
# Source: each model's saved background_swd.csv at its actual fitted predictors.
# VIF = 1/(1-R^2) from regression of each predictor on the other predictors.
# This is a diagnostic for the final fitted set at the sampled background points;
# it is NOT a retrospective stepwise selection analysis of candidate rasters.
# =============================================================================
options(stringsAsFactors = FALSE)

stage_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
mega_dir <- normalizePath(file.path(stage_dir, "..", ".."), winslash = "/", mustWork = TRUE)
out_dir <- file.path(stage_dir, "publication_tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

manifest_path <- file.path(mega_dir, "paper_outputs", "model_run_directory_manifest.csv")
reference_path <- file.path(mega_dir, "reference_data", "Table_S1_predictor_description_reference.csv")
if (!file.exists(manifest_path) || !file.exists(reference_path))
  stop("Required model manifest or Table S1 reference is missing; run the main megascript first.")
manifest <- utils::read.csv(manifest_path, check.names = FALSE, stringsAsFactors = FALSE)
dictionary <- utils::read.csv(reference_path, check.names = FALSE, stringsAsFactors = FALSE,
                              fileEncoding = "UTF-8")
required_manifest <- c("species", "scenario", "results_dir")
required_dict <- c("Group", "Predictor code", "Predictor", "Final model status")
if (!all(required_manifest %in% names(manifest)) || !all(required_dict %in% names(dictionary)))
  stop("Model manifest or Table S1 reference has unexpected columns.")

species_order <- c("abscessus", "chelonae", "chimaera", "gordonae")
model_order <- as.vector(outer(species_order, c("climate", "all"), paste, sep="|"))
manifest$species <- tolower(trimws(as.character(manifest$species)))
manifest$scenario <- tolower(trimws(as.character(manifest$scenario)))
manifest$model <- paste(manifest$species, manifest$scenario, sep="|")
if (nrow(manifest) != 8L || anyDuplicated(manifest$model) ||
    !setequal(manifest$model, model_order))
  stop("Expected exactly eight distinct climate-only / climate + SPECTRE models.")
manifest <- manifest[match(model_order, manifest$model), , drop=FALSE]

model_id <- function(group, code) {
  if (group == "WorldClim") return(tolower(code))
  if (group == "SPECTRE") return(paste0("spectre_layer_", sub("^S", "", code), "_matched"))
  stop("Unexpected Table S1 predictor group: ", group)
}
dictionary$id <- mapply(model_id, dictionary$Group, dictionary$`Predictor code`,
                        USE.NAMES=FALSE)
if (anyDuplicated(tolower(dictionary$id))) stop("Duplicate identifiers in predictor dictionary.")
used_reference <- dictionary[dictionary$`Final model status` == "Retained", , drop=FALSE]
climate_ids <- used_reference$id[used_reference$Group == "WorldClim"]
spectre_ids <- used_reference$id[used_reference$Group == "SPECTRE"]
if (length(climate_ids) != 5L || length(spectre_ids) != 10L)
  stop("Final predictor dictionary must contain five climate and ten SPECTRE retained variables.")
forbidden <- c("spectre_layer_7_matched", "spectre_layer_15_matched")
if (any(forbidden %in% used_reference$id)) stop("An excluded categorical layer was marked retained.")

# This inventory is read independently from fitted occurrence/background columns;
# no VIF results are imported from archived screening runs.
ignored <- c("longitude", "latitude", "lon", "lat", "x", "y", "presence",
             "occurrence", "species", "id", "fold", "occurrence_id",
             "sample_id", "case", "class", "response", "pa")
headers <- function(path) {
  if (!file.exists(path)) stop("Missing saved model input: ", path)
  x <- names(utils::read.csv(path, nrows=0, check.names=FALSE))
  x[!tolower(x) %in% ignored]
}

calc_vif <- function(X, model_name) {
  if (!is.data.frame(X)) stop("VIF input should be a data frame.")
  p <- ncol(X)
  n <- nrow(X)
  if (p < 2L || n <= p+1L) stop("Insufficient predictors/observations for ", model_name)
  if (any(vapply(X, function(v) !is.numeric(v) || is.factor(v), logical(1))))
    stop("A model predictor is not numeric; check continuous-predictor data: ", model_name)
  if (any(vapply(X, function(v) any(!is.finite(v)), logical(1))))
    stop("Nonfinite values remained after filtering: ", model_name)
  if (any(vapply(X, function(v) stats::sd(v) <= 0, logical(1))))
    stop("Constant predictor among saved backgrounds: ", model_name)
  mat <- as.matrix(X)
  ans <- numeric(p)
  for (j in seq_len(p)) {
    y <- mat[, j]
    design <- cbind(Intercept=1, mat[, -j, drop=FALSE])
    regression <- stats::lm.fit(x=design, y=y, tol=1e-10)
    sst <- sum((y - mean(y))^2)
    r2 <- 1 - sum(regression$residuals^2)/sst
    if (!is.finite(r2)) stop("Nonfinite R-squared: ", model_name, " / ", colnames(mat)[j])
    if (r2 >= 1 - 1e-12) stop("Perfect/near-perfect collinearity in ", model_name,
                               "; VIF is unbounded for ", colnames(mat)[j],
                               ". Inspect the model inputs; no value is fabricated.")
    ans[j] <- 1 / (1 - max(0, r2))
  }
  names(ans) <- colnames(mat)
  ans
}

results <- vector("list", nrow(manifest))
audit <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  entry <- manifest[i, , drop=FALSE]
  model <- entry$model[1]
  sc <- entry$scenario[1]
  expected_ids <- if (sc == "climate") climate_ids else c(climate_ids, spectre_ids)
  occ_path <- file.path(entry$results_dir[1], "occurrence_swd.csv")
  bg_path <- file.path(entry$results_dir[1], "background_swd.csv")
  occ_names <- headers(occ_path)
  bg_names <- headers(bg_path)
  if (anyDuplicated(tolower(occ_names)) || anyDuplicated(tolower(bg_names)))
    stop("Duplicate case-insensitive fitted predictor headers in ", model)
  if (!setequal(tolower(bg_names), tolower(occ_names)) ||
      !setequal(tolower(bg_names), tolower(expected_ids)))
    stop("Fitted predictor inventory differs from intended retained variables for ", model,
         ". Model files may be stale or the revised Table S1 selection needs updating.")
  if (any(tolower(bg_names) %in% forbidden))
    stop("Categorical predictor unexpectedly present in saved fitted model: ", model)
  bg <- utils::read.csv(bg_path, check.names=FALSE, stringsAsFactors=FALSE,
                        na.strings=c("NA", "NaN", ""))
  idx <- match(tolower(expected_ids), tolower(names(bg)))
  if (anyNA(idx)) stop("Fitted background predictors missing: ", model)
  X <- bg[, idx, drop=FALSE]
  names(X) <- expected_ids
  if (any(vapply(X, function(v) !is.numeric(v) || is.factor(v), logical(1))))
    stop("Non-numeric background predictor detected for ", model,
         "; categorical columns cannot be used for this VIF table.")
  keep <- stats::complete.cases(X)
  finite_rows <- if (any(keep)) apply(is.finite(as.matrix(X[keep, , drop=FALSE])),1L, all) else logical(0)
  good <- which(keep)[finite_rows]
  X_used <- X[good, , drop=FALSE]
  if (nrow(X_used) <= ncol(X_used) + 1L)
    stop("Insufficient complete background rows to compute VIF for ", model)
  vif <- calc_vif(X_used, model)
  lookup <- match(names(vif), used_reference$id)
  if (anyNA(lookup)) stop("Unmapped predictor in ", model)
  results[[i]] <- data.frame(species=entry$species[1], scenario=entry$scenario[1],
    model=model, predictor_id=names(vif),
    predictor_name=used_reference$Predictor[lookup],
    group=used_reference$Group[lookup],
    VIF=as.numeric(vif),
    n_background_total=nrow(bg), n_background_complete=nrow(X_used),
    stringsAsFactors=FALSE)
  audit[[i]] <- data.frame(model=model,
    source_background=normalizePath(bg_path,winslash="/",mustWork=TRUE),
    source_occurrence=normalizePath(occ_path,winslash="/",mustWork=TRUE),
    background_md5=as.character(tools::md5sum(bg_path)),
    n_background_total=nrow(bg), n_background_complete=nrow(X_used),
    n_variables=ncol(X_used),
    max_VIF=max(vif),
    above_VIF_10=sum(vif > 10),
    stringsAsFactors=FALSE)
  message("Computed fresh VIF: ", model, " (", ncol(X_used), " fitted predictors, ",
          nrow(X_used), " complete background points)")
}
all_values <- do.call(rbind, results)
source_audit <- do.call(rbind, audit)
if (nrow(all_values)!=80L || nrow(source_audit)!=8L ||
    any(!is.finite(all_values$VIF)) || any(all_values$predictor_id %in% forbidden))
  stop("Fresh VIF output failed the row count / validity audit.")

# Compare across species using the SAME current predictor identifiers in each
# scenario, but independently calculated from each model's background SWD.
make_wide <- function(scenario, ids) {
  rows <- used_reference[match(ids, used_reference$id), , drop=FALSE]
  table <- data.frame(Predictor_ID=rows$`Predictor code`,
                      Predictor=rows$Predictor, stringsAsFactors=FALSE)
  for (spec in species_order) {
    current <- all_values[all_values$species==spec & all_values$scenario==scenario,,drop=FALSE]
    at <- match(ids, current$predictor_id)
    if (anyNA(at)) stop("Missing VIF for ", spec, " / ", scenario)
    table[[paste0("M_",spec)]] <- round(current$VIF[at],4)
  }
  table$Max_VIF <- apply(table[,paste0("M_",species_order),drop=FALSE],1L,max)
  table
}
a <- make_wide("climate", climate_ids)
b <- make_wide("all", c(climate_ids,spectre_ids))

utils::write.csv(a, file.path(out_dir,"Table_S9A_Climate_only_final_VIF.csv"), row.names=FALSE)
utils::write.csv(b, file.path(out_dir,"Table_S9B_Climate_SPECTRE_final_VIF.csv"), row.names=FALSE)
utils::write.csv(all_values,file.path(out_dir,"Table_S9_final_VIF_by_model_numeric.csv"),row.names=FALSE)
utils::write.csv(source_audit,file.path(out_dir,"Table_S9_VIF_source_and_sample_audit.csv"),row.names=FALSE)

# Publication-quality vector PDF and optional PNG with base R grid graphics;
# no external R libraries, LaTeX or hard-coded statistical results required.
render <- function(table, file_stem, heading, note) {
  make_page <- function() {
    grid::grid.newpage()
    n <- nrow(table); nc <- ncol(table)
    headers <- c("Variable", "Predictor", "M. abscessus", "M. chelonae",
                 "M. chimaera", "M. gordonae", "Max VIF")
    widths <- c(.09,.285,.105,.105,.105,.105,.11)
    widths <- widths / sum(widths)
    x0 <- .035
    available <- .93
    left <- x0 + c(0,cumsum(widths))[seq_len(nc)]*available
    centers <- left + widths*available/2
    rowh <- min(.041, .64/(n+1))
    top <- .85
    grid::grid.text(heading,x=grid::unit(.035,"npc"),y=grid::unit(.965,"npc"),
      just="left",gp=grid::gpar(fontface="bold",fontsize=14))
    grid::grid.text(note,x=grid::unit(.035,"npc"),y=grid::unit(.92,"npc"),
      just="left",gp=grid::gpar(fontsize=9))
    grid::grid.lines(x=grid::unit(c(.035,.965),"npc"),
      y=grid::unit(c(top+.026,top+.026),"npc"),gp=grid::gpar(lwd=1.1))
    for (j in seq_len(nc))
      grid::grid.text(headers[j],x=grid::unit(if(j<=2) left[j]+.003 else centers[j],"npc"),
        y=grid::unit(top,"npc"),just=if(j<=2) "left" else "centre",
        gp=grid::gpar(fontface="bold",fontsize=if(j>2) 8.5 else 9))
    for (i in seq_len(n)) {
      y <- top - i*rowh
      row <- table[i,,drop=FALSE]
      vals <- c(as.character(row$Predictor_ID),as.character(row$Predictor),
        sprintf("%.4f",as.numeric(row$M_abscessus)),
        sprintf("%.4f",as.numeric(row$M_chelonae)),
        sprintf("%.4f",as.numeric(row$M_chimaera)),
        sprintf("%.4f",as.numeric(row$M_gordonae)),
        sprintf("%.4f",as.numeric(row$Max_VIF)))
      if (i %% 2L == 0L)
        grid::grid.rect(x=.5,y=y,width=.93,height=rowh,
          gp=grid::gpar(fill="#F5F5F5",col=NA))
      for (j in seq_len(nc))
        grid::grid.text(vals[j],x=grid::unit(if(j<=2) left[j]+.003 else centers[j],"npc"),
          y=grid::unit(y,"npc"),just=if(j<=2) "left" else "centre",
          gp=grid::gpar(fontsize=if(j==2) 8.2 else 8.7))
    }
    yend <- top - (n+.5)*rowh
    grid::grid.lines(x=grid::unit(c(.035,.965),"npc"),
      y=grid::unit(c(yend,yend),"npc"),gp=grid::gpar(lwd=1.0))
    grid::grid.text("VIF values are calculated from each fitted model's saved background points using only that model's fitted predictors.",
      x=grid::unit(.035,"npc"), y=grid::unit(.095,"npc"),just="left",
      gp=grid::gpar(fontsize=8))
    grid::grid.text("They describe multicollinearity in the fitted predictor set, not a fresh stepwise candidate-screening analysis.",
      x=grid::unit(.035,"npc"), y=grid::unit(.07,"npc"),just="left",
      gp=grid::gpar(fontsize=8))
  }
  pdf_path <- file.path(out_dir,paste0(file_stem,".pdf"))
  grDevices::pdf(pdf_path,width=16,height=9,useDingbats=FALSE)
  tryCatch(make_page(),finally=grDevices::dev.off())
  png_path <- file.path(out_dir,paste0(file_stem,".png"))
  tryCatch({
    grDevices::png(png_path,width=3840,height=2160,res=240)
    tryCatch(make_page(),finally=grDevices::dev.off())
  },error=function(e) {
    warning("PNG not available on this R installation; vector PDF and CSV were written: ",
            conditionMessage(e),call.=FALSE)
  })
}
render(a,"Table_S9A_Climate_only_final_VIF",
       "Supplementary Table S9A. VIFs of fitted climate-only predictors",
       "Four species; independent calculations from the saved background samples.")
render(b,"Table_S9B_Climate_SPECTRE_final_VIF",
       "Supplementary Table S9B. VIFs of fitted climate + SPECTRE predictors",
       "Four species; no unselected or categorical predictors are included.")

threshold_note <- if (any(source_audit$above_VIF_10 > 0L)) {
  paste0("WARNING: ",sum(source_audit$above_VIF_10),
         " fitted-predictor VIF values exceeded 10; see Table S9 source audit.")
} else "All computed final-predictor VIF values were <= 10."
writeLines(c(
  "HAWAI'I NTM FINAL-PREDICTOR VIF TABLES",
  "===================================",
  "Source: background_swd.csv from each of the eight fitted JavaFree_maxnet results folders.",
  "Only numeric predictors used by each final model are included.",
  "Method: VIF = 1/(1 - R-squared); R-squared from least-squares regression",
  "of each retained predictor on all the other retained predictors, with intercept.",
  "Missing/nonfinite predictor rows are omitted consistently within each model.",
  "This is not a re-execution of the historical pairwise correlation/stepwise VIF candidate screens.",
  "The original fitted models and screening files are not modified.",
  "",threshold_note,
  "", "Outputs:",
  "  Table_S9A_Climate_only_final_VIF.csv / .pdf / optional .png",
  "  Table_S9B_Climate_SPECTRE_final_VIF.csv / .pdf / optional .png",
  "  Table_S9_final_VIF_by_model_numeric.csv (unrounded, 80 rows)",
  "  Table_S9_VIF_source_and_sample_audit.csv (input paths, checksums, sample counts)",
  "",
  "If you need to document which candidate predictors were excluded during VIF",
  "screening, rerun candidate screening separately on the revised candidate pool.",
  "Those excluded candidate variables deliberately do not appear in these fitted-model VIF tables."
), file.path(out_dir,"README_FINAL_FITTED_VIF_TABLES.txt"))
message("Fresh Table S9 final-predictor VIF outputs: ",out_dir)
message(threshold_note)
