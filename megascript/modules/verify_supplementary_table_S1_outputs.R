# Independent post-generation Table S1 audit against reviewer Table S6.
# Does not modify model input, models, S1 metadata or generated tables.
options(stringsAsFactors=FALSE)
stage_dir <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
mega <- normalizePath(file.path(stage_dir,"..",".."),winslash="/",mustWork=TRUE)
s1_dir <- file.path(mega,"paper_outputs","supplementary_table_S1","publication_tables")
s6_path <- file.path(mega,"paper_outputs","reviewer_required_tables",
                     "publication_tables","Table_S6_original_raster_identifiers_audit.csv")
s1_path <- file.path(s1_dir,"Table_S1_full_source_and_retention_audit.csv")
if (!file.exists(s1_path) || !file.exists(s6_path))
  stop("Need generated Table S1 and reviewer Table S6 for independent crosscheck: ",
       "S1=",s1_path,"; S6=",s6_path)
s1 <- read.csv(s1_path,check.names=FALSE,stringsAsFactors=FALSE)
s6 <- read.csv(s6_path,check.names=FALSE,stringsAsFactors=FALSE)
for (nm in c("model_predictor_id","Group","Predictor code",
             "climate_only_status","climate_plus_SPECTRE_status"))
  if (!nm %in% names(s1)) stop("Missing S1 audit column: ",nm)
for (nm in c("species","scenario","predictors"))
  if (!nm %in% names(s6)) stop("Missing S6 column: ",nm)
rows <- list()
for (i in seq_len(nrow(s6))) {
  spec <- tolower(sub("^M[.] *","",as.character(s6$species[i])))
  scen <- if (grepl("SPECTRE",s6$scenario[i],ignore.case=TRUE)) "all" else "climate"
  col <- paste0("used_",spec,"|",scen)
  if (!col %in% names(s1)) stop("Missing saved-model flag in S1: ",col)
  vars <- trimws(strsplit(as.character(s6$predictors[i]),",",fixed=TRUE)[[1L]])
  for (j in seq_len(nrow(s1))) {
    observed <- as.logical(s1[[col]][j])
    expected <- s1$model_predictor_id[j] %in% vars
    rows[[length(rows)+1L]] <- data.frame(model=paste(spec,scen,sep="|"),
      predictor=s1$`Predictor code`[j],
      S1_retained=observed,S6_retained=expected,
      agrees=isTRUE(identical(observed,expected)),stringsAsFactors=FALSE)
  }
}
check <- do.call(rbind,rows)
# Ensure the reviewer inventory contains only the current fitted layers.
for (model_vars in as.character(s6$predictors)) {
  ids <- tolower(trimws(strsplit(model_vars,",",fixed=TRUE)[[1L]]))
  if (any(ids %in% c("spectre_layer_7_matched","spectre_layer_15_matched")))
    stop("Saved fitted predictor inventory contains a variable excluded before screening. Rerun the Maxent models and reviewer tables.")
}
write.csv(check,file.path(stage_dir,"Table_S1_independent_S6_crosscheck.csv"),
          row.names=FALSE,na="")
if (nrow(s6)!=8L || nrow(s1)!=33L || nrow(check)!=264L ||
    !all(check$agrees)) {
  stop("S1 independent S6 comparison FAILED; see ",
       file.path(stage_dir,"Table_S1_independent_S6_crosscheck.csv"))
}
required_files <- c("Table_S1A_WorldClim.csv","Table_S1B_SPECTRE.csv",
                    "Table_S1A_WorldClim.pdf","Table_S1B_SPECTRE.pdf",
                    "Table_S1_full_source_and_retention_audit.csv")
missing <- required_files[!file.exists(file.path(s1_dir,required_files))]
if (length(missing)) stop("Table S1 publication files missing: ",
                         paste(missing,collapse=", "))
a <- read.csv(file.path(s1_dir,"Table_S1A_WorldClim.csv"),check.names=FALSE)
b <- read.csv(file.path(s1_dir,"Table_S1B_SPECTRE.csv"),check.names=FALSE)
if (nrow(a)!=19L || nrow(b)!=14L)
  stop("Published S1 sections must contain 19 WorldClim and 14 considered SPECTRE variables")
if (any(b$ID %in% c("S9","S16","S19","S7","S15")) ||
    any(s1$`Predictor code` %in% c("S9","S16","S19","S7","S15")))
  stop("Variables outside the revised continuous-predictor candidate set must not appear in Table S1")
# Status is the leading label only; reject a duplicate in the note itself.
if (any(grepl("^(Retained|Removed)[[:space:]]*--[[:space:]]*\\1\\b",
              b$`Model decision and screening rationale`,
              ignore.case=TRUE,perl=TRUE)))
  stop("S1B repeats the model decision: e.g. Retained -- Retained ...")
text_to_check <- c(unlist(a,use.names=FALSE),unlist(b,use.names=FALSE))
# Reject unpublished editorial reminders in both rendered-table source CSVs.
editorial_note_pattern <- paste0(
  "(?i)(?:re[- ]?check|double[- ]?check|verify|confirm|review)",
  "[[:space:]]+(?:this|the|these|selection|screening)[[:space:]]+",
  "(?:rationale|screening|results|values|table|analysis)|",
  "\\b(?:TODO|TBD|PLACEHOLDER)\\b|",
  "\\bneeds?[[:space:]]+(?:to[[:space:]]+be[[:space:]]+)?",
  "(?:checked|verified|confirmed|reviewed|updated)\\b")
if (any(grepl(editorial_note_pattern,text_to_check,perl=TRUE)))
  stop("Publication Table S1 contains an editorial reminder; correct the reference CSV")
if (any(grepl("forest[[:space:]]+trend|human[[:space:]]+impact",
              text_to_check,ignore.case=TRUE)))
  stop("Table S1 publication text includes a predictor excluded before screening")
if (any(grepl("no direct mechanism is established|specific exclusion step was not documented",
              text_to_check, ignore.case=TRUE)))
  stop("Table S1 still contains prohibited generic wording")
has_nested_parentheses <- function(z) {
  depth <- 0L
  for (char in strsplit(as.character(z),"",fixed=TRUE)[[1L]]) {
    if (char=="(") {depth <- depth+1L; if (depth>1L) return(TRUE)}
    if (char==")") depth <- max(0L,depth-1L)
  }
  FALSE
}
if (any(vapply(text_to_check,has_nested_parentheses,logical(1L))))
  stop("Table S1 contains nested parentheses")
if (!all(a$`Final use` == s1$climate_only_status[s1$Group=="WorldClim"]) ||
    !all(startsWith(b$`Model decision and screening rationale`,
                    s1$climate_plus_SPECTRE_status[s1$Group=="SPECTRE"])))
  stop("Published S1 statuses disagree with the audited model statuses")
writeLines(c("SUPPLEMENTARY TABLE S1 INDEPENDENT VERIFICATION: PASS",
             paste("Saved model / candidate comparisons:",nrow(check)),
             "All 33 considered Table S1 predictor statuses match reviewer Table S6.",
             "Table S1A has 19 WorldClim records; S1B has 14 considered SPECTRE records.",
             "The SPECTRE section omits all variables excluded before screening.",
             "No nested parentheses or prohibited generic wording.",
             "Both vector PDF exports exist.",
             "Original fitted models and scripts are unchanged."),
           file.path(stage_dir,"TABLE_S1_VALIDATION_PASS.txt"))
message("Supplementary Table S1 independently verified: ",nrow(check),
        " saved-model/candidate membership comparisons PASS")
