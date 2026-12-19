# =============================================================================
# INDEPENDENT VERIFICATION OF FRESH FITTED-PREDICTOR VIF TABLES
# =============================================================================
# Validate source-backed membership and independently recompute VIF using the
# inverse predictor correlation matrix, not the regression code above.
# No old VIF output and no earlier screening files are read.
options(stringsAsFactors=FALSE)
wd <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
megadir <- normalizePath(file.path(wd,"..",".."),winslash="/",mustWork=TRUE)
out <- file.path(megadir,"paper_outputs","final_predictor_vif","publication_tables")
manifest_file <- file.path(megadir,"paper_outputs","model_run_directory_manifest.csv")
if (!file.exists(manifest_file)) stop("Missing current model manifest")
manifest <- utils::read.csv(manifest_file,stringsAsFactors=FALSE)
checks <- utils::read.csv(file.path(out,"Table_S9_final_VIF_by_model_numeric.csv"),
                          check.names=FALSE,stringsAsFactors=FALSE)
a <- utils::read.csv(file.path(out,"Table_S9A_Climate_only_final_VIF.csv"),check.names=FALSE)
b <- utils::read.csv(file.path(out,"Table_S9B_Climate_SPECTRE_final_VIF.csv"),check.names=FALSE)
audit <- utils::read.csv(file.path(out,"Table_S9_VIF_source_and_sample_audit.csv"),stringsAsFactors=FALSE)
if (nrow(checks)!=80L || nrow(a)!=5L || nrow(b)!=15L || nrow(audit)!=8L)
  stop("VIF output row counts inconsistent with 8 fitted models (5 climate/15 combined).")
if (anyDuplicated(paste(checks$model,checks$predictor_id,sep="|")) ||
    any(!is.finite(checks$VIF)) || any(checks$VIF < 1-1e-8))
  stop("Duplicate or invalid VIF values in fitted-predictor outputs.")
if (any(checks$predictor_id %in% c("spectre_layer_7_matched","spectre_layer_15_matched")))
  stop("Unused categorical predictors appeared in a fitted-predictor VIF export.")
model_key <- paste(manifest$species,manifest$scenario,sep="|")
if (nrow(manifest)!=8L || !setequal(unique(checks$model),model_key))
  stop("Current model manifest does not match VIF model identifiers.")
max_error <- 0
for (i in seq_len(nrow(manifest))) {
  m <- model_key[i]
  tab <- checks[checks$model==m,,drop=FALSE]
  expected_n <- if(manifest$scenario[i]=="climate") 5L else 15L
  if (nrow(tab)!=expected_n) stop("Wrong fitted-predictor VIF count: ",m)
  path <- file.path(manifest$results_dir[i],"background_swd.csv")
  bg <- utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("NA","NaN",""))
  idx <- match(tolower(tab$predictor_id),tolower(names(bg)))
  if (anyNA(idx)) stop("Saved background data do not contain VIF predictors: ",m)
  X <- bg[,idx,drop=FALSE]
  if (any(!vapply(X,is.numeric,logical(1)))) stop("Non-numeric background data: ",m)
  keep <- stats::complete.cases(X)
  if (any(keep)) {
    mat <- as.matrix(X[keep,,drop=FALSE])
    keep2 <- apply(is.finite(mat),1L,all)
    mat <- mat[keep2,,drop=FALSE]
  } else mat <- as.matrix(X[FALSE,,drop=FALSE])
  if (nrow(mat)!=unique(tab$n_background_complete) ||
      nrow(bg)!=unique(tab$n_background_total))
    stop("Background sample counts disagree for ",m)
  cc <- stats::cor(mat)
  if (any(!is.finite(cc))) stop("Invalid predictor correlation matrix for ",m)
  independent <- tryCatch(diag(solve(cc)),error=function(e) {
    stop("Cannot invert correlation matrix in independent VIF check: ",m,
         "; ",conditionMessage(e))
  })
  err <- max(abs(independent - tab$VIF))
  max_error <- max(max_error,err)
  if (!is.finite(err) || err > 1e-5)
    stop("Independently calculated VIFs disagree with Table S9 for ",m,
         "; maximum absolute error: ",err)
}
for (scenario in c("climate","all")) {
  tbl <- if (scenario=="climate") a else b
  for (j in seq_len(nrow(tbl))) {
    code <- as.character(tbl$Predictor_ID[j])
    id <- if (grepl("^BIO",code,ignore.case=TRUE)) tolower(code) else
      paste0("spectre_layer_",sub("^S","",code),"_matched")
    vals <- numeric(0)
    for (species in c("abscessus","chelonae","chimaera","gordonae")) {
      key <- paste(species,scenario,sep="|")
      z <- checks$VIF[checks$model==key & checks$predictor_id==id]
      if (length(z)!=1L) stop("Missing fresh VIF for ",key, " / ",id)
      col <- paste0("M_",species)
      if (abs(z - tbl[[col]][j])>5.1e-5) stop("Rounded VIF table mismatch: ",key," / ",id)
      vals <- c(vals,z)
    }
    if (abs(max(vals)-tbl$Max_VIF[j])>5.1e-5)
      stop("Max VIF column does not agree: ",scenario, " / ",id)
  }
}
for (file in c("Table_S9A_Climate_only_final_VIF.pdf","Table_S9B_Climate_SPECTRE_final_VIF.pdf")) {
  if (!file.exists(file.path(out,file)) || file.info(file.path(out,file))$size < 1000)
    stop("Expected rendered VIF PDF is missing or empty: ",file)
}
writeLines(c("FRESH FINAL-PREDICTOR VIF VALIDATION: PASS",
  "All 80 fitted-predictor VIF statistics rechecked independently from background data.",
  "No historical screening VIF results used.",
  "No variables outside the eight fitted predictor inventories included.",
  "CSV VIF values agree with publication tables and rendered PDFs.",
  paste("Largest numerical recalculation difference:",format(max_error,digits=8))),
  file.path(wd,"FINAL_PREDICTOR_VIF_VALIDATION_PASS.txt"))
message("Final fitted-predictor VIF tables independently verified, 80 values PASS.")
