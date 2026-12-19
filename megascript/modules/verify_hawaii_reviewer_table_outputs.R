# HAWAI'I NTM MODEL TABLE OUTPUT VERIFICATION - BASE R ONLY
# Run from paper_outputs/reviewer_tables_validation/ as a megascript stage.
# Verifies independently recalculated TSS is used consistently in all tables.
options(stringsAsFactors=FALSE)
mega_dir <- dirname(dirname(getwd()))
out <- file.path(mega_dir,"paper_outputs","reviewer_required_tables","publication_tables")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
read_required <- function(name) {
  path <- file.path(out,name)
  if (!file.exists(path)) stop("Missing verified reviewer output: ",path)
  utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
}
record <- data.frame(test=character(),ok=logical(),detail=character(),stringsAsFactors=FALSE)
check <- function(label, ok, detail="") {
  good <- isTRUE(ok)
  record[nrow(record)+1L,] <<- list(label,good,detail)
  if(!good) message("VERIFICATION FAILED: ",label," ",detail)
  invisible(good)
}
close_enough <- function(a,b,tol=1e-8) {
  is.finite(a) & is.finite(b) & abs(a-b)<=tol
}
key_for <- function(sp,sc) {
  paste(tolower(sub("^M\\.[[:space:]]*","",trimws(sp))),
     ifelse(trimws(sc)=="Climate only","climate","all"),sep="|")
}
fold <- read_required("TSS_forensic_sources_by_fold.csv")
model <- read_required("TSS_corrected_model_means_and_SD.csv")
main <- read_required("Table_1_main_metrics_TSS_verified.csv")
s5 <- read_required("Table_S5_spatial_validation_mean_sd.csv")
long <- read_required("spatial_metrics_by_fold_numeric.csv")
summary <- read_required("spatial_metrics_mean_sd_numeric.csv")
s6raw <- read_required("Table_S6_original_raster_identifiers_audit.csv")
s6pub <- read_required("Table_S6_final_predictors_by_model.csv")
check("expected_folds",nrow(fold)==32L && !anyDuplicated(paste(fold$model,fold$fold_id)),
      paste("observed",nrow(fold)))
check("eight_models",nrow(model)==8L && length(unique(model$model))==8L)
check("all_fold_TSS_verified", nrow(fold)==32L &&
  all(is.finite(fold$independently_recalculated_TSS)) &&
  all(fold$status %in% c("VERIFIED","RECALCULATED_SOURCE_MISMATCH")) &&
  all(fold$counts_consistent) && all(fold$thresholds_consistent) &&
  all(fold$parent_sensitivity_specificity_match) &&
  all(fold$parent_Kappa_matches) && all(fold$parent_COR_matches),
  "All held-out prediction counts, thresholds and diagnostics must agree")
check("TSS_definition", nrow(fold)==32L &&
   all(close_enough(fold$independently_recalculated_TSS,
     fold$recalculated_sensitivity+fold$recalculated_specificity-1)),
   "Recomputed TSS equals sensitivity + specificity - 1")
TSS <- long[long$metric=="TSS",,drop=FALSE]
TSS$key <- key_for(TSS$species,TSS$scenario)
matched <- match(paste(TSS$key,TSS$fold),paste(fold$model,fold$fold_id))
check("numeric_fold_export",nrow(TSS)==32L && !anyNA(matched) &&
    all(close_enough(TSS$value,fold$independently_recalculated_TSS[matched])),
    "Per-fold numerical TSS export must equal independent TSS")
correct_s5 <- correct_summary <- correct_main <- TRUE
for(i in seq_len(nrow(model))) {
 key <- model$model[i]
 f <- fold[fold$model==key,]
 m <- mean(f$independently_recalculated_TSS)
 sdval <- stats::sd(f$independently_recalculated_TSS)
 correct_summary <- correct_summary && nrow(f)==4L &&
      isTRUE(close_enough(model$TSS_mean[i],m)) &&
      isTRUE(close_enough(model$TSS_SD[i],sdval))
 ix <- which(key_for(s5$species,s5$scenario)==key)
 if(length(ix)!=1L) {correct_s5 <- FALSE} else {
  printed <- strsplit(as.character(s5$TSS[ix])," +/- ",fixed=TRUE)[[1L]]
  printed <- suppressWarnings(as.numeric(printed))
  correct_s5 <- correct_s5 && length(printed)==2L &&
     all(close_enough(printed,c(m,sdval),tol=0.000051))
 }
 q <- which(key_for(main$Species,main$Scenario)==key)
 correct_main <- correct_main && length(q)==1L &&
    isTRUE(close_enough(main$TSS[q],m))
}
check("model_mean_and_sd",correct_summary,"Eight sets of independent fold mean/SD")
check("S5_TSS_is_verified",correct_s5,"8 rows mean +/- SD match independent TSS to rounding")
check("main_Table1_TSS_is_verified",correct_main,"8 main Table 1 means match independently verified TSS")
check("metric_numerical_summary", all(vapply(seq_len(nrow(model)),function(i){
  key <- model$model[i]
  ss <- summary[summary$metric=="TSS" & key_for(summary$species,summary$scenario)==key,,drop=FALSE]
  nrow(ss)==1L && ss$n_valid_folds==4L &&
    isTRUE(close_enough(ss$mean,model$TSS_mean[i])) &&
    isTRUE(close_enough(ss$sd,model$TSS_SD[i]))
},logical(1))),"TSS mean/SD numeric export matches corrected source")
# Confirm predictor comparability, including deliberate BIO7 exclusion.
expected_climate <- c("bio1","bio3","bio4","bio12","bio15")
check("predictor_inventories", nrow(s6raw)==8L && all(vapply(seq_len(nrow(s6raw)),function(i) {
  ids <- tolower(trimws(strsplit(s6raw$predictors[i],",",fixed=TRUE)[[1L]]))
  is_combined <- s6raw$scenario[i]=="Climate + SPECTRE"
  bio <- sub("^bio_([0-9]+)$","bio\\1",ids[grepl("^bio_?[0-9]+$",ids)])
  setequal(bio,expected_climate) && length(bio)==5L &&
  length(ids)==(if(is_combined)15L else 5L) &&
  !"bio7" %in% ids &&
  !any(ids %in% c("spectre_layer_7_matched","spectre_layer_15_matched"))
},logical(1))),"Every scenario has identical BIO1/3/4/12/15 climate set; 10 extra predictors in combined")
check("S6_publication_summary", nrow(s6pub)==2L &&
   setequal(as.numeric(s6pub[[3L]]),c(5,15)),"Final predictor table has five climate and 15 combined predictors")
# No assertion that the erroneous original TSS columns are correct. Original
# discrepancies are intentionally preserved in the audit, not overwritten.
write.csv(record,file.path(out,"TABLE_OUTPUT_VALIDATION.csv"),row.names=FALSE)
writeLines(c("HAWAI'I VERIFIED REPORTING TABLES",paste("Tests passed:",sum(record$ok),"of",nrow(record)),
  "Source model files remain unchanged.",
  "Saved TSS/COR discrepancies remain in TSS_forensic_sources_by_fold.csv.",
  if(all(record$ok)) "STATUS: PASS" else "STATUS: FAIL"),
  file.path(out,"TABLE_OUTPUT_VALIDATION.txt"))
if(!all(record$ok)) stop("Corrected tables failed verification. See ",
  file.path(out,"TABLE_OUTPUT_VALIDATION.csv"))
message("Verified all reviewer output tables, fold TSS, main Table 1 and predictor parity: PASS")
