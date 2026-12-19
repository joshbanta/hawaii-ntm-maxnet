# =============================================================================
# READ-ONLY CHECK: NEW HAWAI'I MODEL PREDICTOR SETS
# =============================================================================
# Prevent old model outputs from being inadvertently reused after predictor
# exclusions. The reference CSV specifies the intended variable membership;
# saved occurrence/background SWD headers establish what the fitted models used.
# No models are fitted, no data are changed, and no statistics are hard-coded.
check_hawaii_predictor_inventory <- function(manifest, mega_dir) {
  if (!all(c("species", "scenario", "results_dir") %in% names(manifest)))
    stop("Predictor preflight requires species/scenario/results_dir in the manifest")
  ref_file <- file.path(mega_dir,"reference_data",
                        "Table_S1_predictor_description_reference.csv")
  if (!file.exists(ref_file)) stop("Missing revised predictor reference: ",ref_file)
  dict <- utils::read.csv(ref_file,check.names=FALSE,stringsAsFactors=FALSE,
                          fileEncoding="UTF-8")
  needed <- c("Group","Predictor code","Final model status")
  if (!all(needed %in% names(dict))) stop("Invalid Table S1 predictor reference")
  if (nrow(dict)!=33L || sum(dict$Group=="WorldClim")!=19L ||
      sum(dict$Group=="SPECTRE")!=14L)
    stop("Unexpected Table S1 candidate inventory; expected 19 WorldClim + 14 SPECTRE candidates")
  forbidden <- c("S7","S15","S9","S16","S19")
  if (any(dict$`Predictor code` %in% forbidden))
    stop("Revised Table S1 dictionary contains an excluded candidate")
  model_id <- function(group,code) {
    if (group=="WorldClim") return(tolower(code))
    paste0("spectre_layer_",sub("^S","",code),"_matched")
  }
  ids <- mapply(model_id,dict$Group,dict$`Predictor code`,USE.NAMES=FALSE)
  climate_expected <- ids[dict$Group=="WorldClim" & dict$`Final model status`=="Retained"]
  extra_expected <- ids[dict$Group=="SPECTRE" & dict$`Final model status`=="Retained"]
  if (length(climate_expected)!=5L || length(extra_expected)!=10L)
    stop("Unexpected intended model selection in Table S1; expected 5 climate + 10 SPECTRE retained predictors")
  if (nrow(manifest)!=8L || anyDuplicated(paste(manifest$species,manifest$scenario)))
    stop("Predictor preflight requires eight unique model runs")
  ignored <- c("longitude","latitude","lon","lat","x","y","presence",
               "occurrence","species","id","fold","occurrence_id",
               "sample_id","case","class","response","pa")
  vars_of <- function(path) {
    if (!file.exists(path)) stop("Missing fitted SWD: ",path)
    columns <- names(utils::read.csv(path,nrows=0,check.names=FALSE,
                                      stringsAsFactors=FALSE))
    columns[!tolower(columns) %in% ignored]
  }
  audits <- vector("list",nrow(manifest))
  for (i in seq_len(nrow(manifest))) {
    rd <- as.character(manifest$results_dir[i])
    occ <- tolower(vars_of(file.path(rd,"occurrence_swd.csv")))
    bg <- tolower(vars_of(file.path(rd,"background_swd.csv")))
    model <- paste(manifest$species[i],manifest$scenario[i],sep="|")
    if (!setequal(occ,bg))
      stop("Fitted occurrence and background predictors disagree for ",model)
    expected <- if (manifest$scenario[i]=="climate") climate_expected else
       if (manifest$scenario[i]=="all") c(climate_expected,extra_expected) else
         stop("Unexpected model scenario: ",manifest$scenario[i])
    missing <- setdiff(expected,occ)
    unexpected <- setdiff(occ,expected)
    if (length(missing) || length(unexpected)) {
      stop("MODEL PREDICTOR PREFLIGHT FAILED for ",model,". ",
        "Saved results are not the intended reruns, OR the new predictor ",
        "screening changed the chosen variables. Missing: ",
        if(length(missing)) paste(missing,collapse=", ") else "none",
        "; unexpected: ",
        if(length(unexpected)) paste(unexpected,collapse=", ") else "none",
        ". Refit the intended model(s); if rerun screening changed retention, ",
        "review/update Table S1 before producing manuscript tables.")
    }
    audits[[i]] <- data.frame(model=model,n_predictors=length(occ),
      predictors=paste(sort(occ),collapse=", "),stringsAsFactors=FALSE)
  }
  result <- do.call(rbind,audits)
  message("Predictor preflight PASS: ",nrow(result),
          " saved models match the revised 5 climate + 10 SPECTRE specification")
  result
}
