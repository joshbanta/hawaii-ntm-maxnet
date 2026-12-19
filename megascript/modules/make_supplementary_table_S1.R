# =============================================================================
# HAWAI'I NTM -- SUPPLEMENTARY TABLE S1 (ENRICHED WORLDCLIM AND SPECTRE)
# Reporting ONLY. No Maxent refit, data screening or replacement of model files.
#
# Editorial definitions and rationales are stored in reference_data/ as a
# versioned, editable source dictionary. Retention status is NEVER taken from
# this dictionary: it is determined from all eight original fitted SWD headers
# (occurrence_swd.csv and background_swd.csv) every time this stage runs.
# Fail if the reference table is inconsistent with the saved model predictors.
# All figure rendering uses base R + recommended grid, no external R packages.
# =============================================================================
options(stringsAsFactors = FALSE)
s1_png_dpi <- 300L       # Raise to 600L for very large, press-quality PNGs.

stage_dir <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
mega_dir <- normalizePath(file.path(stage_dir,"..",".."),winslash="/",mustWork=TRUE)
ref_path <- file.path(mega_dir,"reference_data","Table_S1_predictor_description_reference.csv")
manifest_path <- file.path(mega_dir,"paper_outputs","model_run_directory_manifest.csv")
out_dir <- file.path(stage_dir,"publication_tables")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)

if (!file.exists(ref_path)) stop("Missing editorial reference CSV: ",ref_path)
if (!file.exists(manifest_path))
  stop("Missing model manifest: ",manifest_path,
       ". Run run_hawaii_megascript.R to discover the eight model folders first.")
ref <- read.csv(ref_path,check.names=FALSE,stringsAsFactors=FALSE,
                fileEncoding="UTF-8")
required <- c("Group","Predictor code","Predictor","Units",
              "Final model status","Selection note","Definition / derivation",
              "Original source")
if (!all(required %in% names(ref)))
  stop("Reference description CSV is missing: ",
       paste(setdiff(required,names(ref)),collapse=", "))
# Only variables actually entered into the screening workflow belong in S1.
# S9, S16 and S19 had no documented screening/exclusion step: they were not
# considered, and must not appear as if Pearson/VIF removed them.
# These source layers were not considered in the revised continuous-predictor
# candidate set. They must not occur anywhere in published Table S1.
not_considered <- c("S9", "S16", "S19", "S7", "S15")
if (any(ref$`Predictor code` %in% not_considered))
  stop("Table S1 lists variables not considered in the screening workflow: ",
       paste(intersect(ref$`Predictor code`,not_considered),collapse=", "),
       ". Remove those rows from the reference data.")
if (nrow(ref)!=33L || sum(ref$Group=="WorldClim")!=19L ||
    sum(ref$Group=="SPECTRE")!=14L)
  stop("Table S1 must contain 19 WorldClim variables and 14 SPECTRE ",
       "variables actually considered; got ",nrow(ref)," rows.")
if (anyNA(ref$`Predictor code`) || anyDuplicated(ref$`Predictor code`))
  stop("Missing or duplicated candidate IDs in Table S1 reference")
if (!identical(ref$`Predictor code`[ref$Group=="WorldClim"],
               paste0("BIO",seq_len(19L))))
  stop("WorldClim candidates in the reference must be BIO1 to BIO19 in order")
if (any(!nzchar(trimws(ref$`Selection note`))))
  stop("Every considered predictor must have a documented selection note")
# Reject draft/editorial reminders before they can reach a publication table.
# This intentionally checks prose rather than pre-fitted model results.
publication_editorial_pattern <- paste0(
  "(?i)(?:re[- ]?check|double[- ]?check|verify|confirm|review)",
  "[[:space:]]+(?:this|the|these|selection|screening)[[:space:]]+",
  "(?:rationale|screening|results|values|table|analysis)|",
  "\\b(?:TODO|TBD|PLACEHOLDER)\\b|",
  "\\bneeds?[[:space:]]+(?:to[[:space:]]+be[[:space:]]+)?",
  "(?:checked|verified|confirmed|reviewed|updated)\\b")
check_publication_language <- function(x, context) {
  x <- as.character(x)
  bad <- !is.na(x) & grepl(publication_editorial_pattern,x,perl=TRUE)
  if (any(bad))
    stop("Publication-facing editorial reminder in ",context,": ",
         paste(unique(x[bad]),collapse="; "))
  invisible(TRUE)
}
check_publication_language(
  c(ref$`Selection note`,ref$`Definition / derivation`,ref$`Original source`),
  "Table S1 reference dictionary")
if (any(grepl("no direct mechanism is established|specific exclusion step was not documented|not included in final saved models",
              ref$`Selection note`,ignore.case=TRUE)))
  stop("S1 selection notes contain prohibited generic wording or an unsupported exclusion rationale")
if (any(ref$`Final model status`=="Removed" &
        !grepl("Pearson|correlation screen|stepwise VIF|harmoniz|to match",
               ref$`Selection note`,ignore.case=TRUE)))
  stop("S1 contains an excluded candidate without a documented Pearson/VIF/harmonization step")
if (any(!nzchar(trimws(ref$`Definition / derivation`[ref$Group=="SPECTRE"]))) ||
    any(!nzchar(trimws(ref$`Original source`[ref$Group=="SPECTRE"]))))
  stop("Every SPECTRE predictor needs a derivation and original source")

id_to_model <- function(group,code) {
  if (identical(group,"WorldClim")) return(tolower(code))
  if (identical(group,"SPECTRE") && grepl("^S[0-9]+$",code))
    return(paste0("spectre_layer_",sub("^S","",code),"_matched"))
  stop("Unsupported candidate code: ",group," ",code)
}
ref$model_predictor_id <- mapply(id_to_model,ref$Group,ref$`Predictor code`,
                                 USE.NAMES=FALSE)
if (anyDuplicated(ref$model_predictor_id)) stop("Non-unique model IDs in reference")

manifest <- read.csv(manifest_path,check.names=FALSE,stringsAsFactors=FALSE)
if (!all(c("species","scenario","results_dir") %in% names(manifest)))
  stop("Model manifest is missing required species/scenario/results_dir columns")
manifest$species <- tolower(trimws(manifest$species))
manifest$scenario <- tolower(trimws(manifest$scenario))
manifest$key <- paste(manifest$species,manifest$scenario,sep="|")
expected <- as.vector(outer(c("abscessus","chelonae","chimaera","gordonae"),
                            c("climate","all"),paste,sep="|"))
if (nrow(manifest)!=8L || anyDuplicated(manifest$key) ||
    !setequal(manifest$key,expected))
  stop("Exactly eight distinct saved species/scenario runs are required: ",
       paste(manifest$key,collapse=", "))
manifest <- manifest[match(expected,manifest$key),,drop=FALSE]

# Read HEADER ONLY from each model's original SWD files. This does not
# depend on an already-generated S6 table and does not read enormous datasets.
extract_predictor_names <- function(path) {
  if (!file.exists(path)) stop("Missing saved original model SWD: ",path)
  h <- names(read.csv(path, nrows=0L,check.names=FALSE,stringsAsFactors=FALSE))
  ignore <- c("longitude","latitude","lon","lat","x","y","presence",
              "occurrence","species","id","fold","occurrence_id",
              "sample_id","case","class","response","pa")
  h <- h[!(tolower(h) %in% ignore)]
  if (anyNA(h) || anyDuplicated(h)) stop("Duplicate predictor names in ",path)
  h
}
model_sets <- vector("list",nrow(manifest))
audit_runs <- vector("list",nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  rd <- manifest$results_dir[i]
  occ_path <- file.path(rd,"occurrence_swd.csv")
  bg_path <- file.path(rd,"background_swd.csv")
  occ <- extract_predictor_names(occ_path)
  bg <- extract_predictor_names(bg_path)
  if (!setequal(occ,bg))
    stop("Occurrence and background SWD predictors disagree: ",manifest$key[i],
         "; only occurrence: ",paste(setdiff(occ,bg),collapse=","),
         "; only background: ",paste(setdiff(bg,occ),collapse=","))
  unknown <- setdiff(occ,ref$model_predictor_id)
  if (length(unknown)) stop("Unlisted fitted predictors in ",manifest$key[i],
                            ": ",paste(unknown,collapse=", "),
                            ". Update the reference dictionary with their definitions.")
  model_sets[[i]] <- occ
  audit_runs[[i]] <- data.frame(model=manifest$key[i],
      occurrence_swd=occ_path,background_swd=bg_path,
      n_predictors=length(occ),predictors=paste(sort(occ),collapse=", "),
      stringsAsFactors=FALSE)
}
model_audit <- do.call(rbind,audit_runs)
write.csv(model_audit,file.path(out_dir,"Table_S1_source_model_predictors.csv"),
          row.names=FALSE,na="")

# Derive CURRENT retention separately for each model, then calculate the
# published scenario-specific use. This contains no hard-coded TSS/model data.
for (i in seq_len(nrow(manifest)))
  ref[[paste0("used_",manifest$key[i])]] <- ref$model_predictor_id %in% model_sets[[i]]
climate_keys <- which(manifest$scenario=="climate")
combined_keys <- which(manifest$scenario=="all")
status_matrix <- sapply(seq_len(nrow(manifest)),function(i)
  ref$model_predictor_id %in% model_sets[[i]])
climate_count <- rowSums(status_matrix[,climate_keys,drop=FALSE])
combined_count <- rowSums(status_matrix[,combined_keys,drop=FALSE])
ref$climate_models_retained <- climate_count
ref$combined_models_retained <- combined_count
ref$climate_only_status <- ifelse(climate_count==4L,"Retained",
                            ifelse(climate_count==0L,"Removed","Varies by species"))
ref$climate_plus_SPECTRE_status <- ifelse(combined_count==4L,"Retained",
                                    ifelse(combined_count==0L,"Removed","Varies by species"))
ref$actual_final_status <- ifelse(ref$Group=="WorldClim",
                                  ref$climate_only_status,ref$climate_plus_SPECTRE_status)
ref$reference_status_matches <- ref$actual_final_status == ref$`Final model status`
ref$scenario_parity <- ifelse(ref$Group=="WorldClim",
                           ref$climate_only_status==ref$climate_plus_SPECTRE_status,
                           climate_count==0L)
ref$complete_across_species <- (climate_count %in% c(0L,4L)) &
                               (combined_count %in% c(0L,4L))

# S1-specific checks prevent historical reporting errors:
# -- BIO7: combined-scenario VIF exclusion, climate-only harmonization.
# -- S17: retained HANPP percentage, distinct from the excluded NPP carbon layer.
# Check the new screen rather than reusing an old numeric VIF value.
bio7 <- ref[ref$`Predictor code`=="BIO7",,drop=FALSE]
s17 <- ref[ref$`Predictor code`=="S17",,drop=FALSE]
if (nrow(bio7)!=1L || nrow(s17)!=1L) stop("Reference is missing BIO7 or S17")
if (bio7$actual_final_status != "Removed" ||
    bio7$climate_plus_SPECTRE_status != "Removed" ||
    !grepl("vif",bio7$`Selection note`,ignore.case=TRUE) ||
    !grepl("climate-only",bio7$`Selection note`,ignore.case=TRUE) ||
    !grepl("match",bio7$`Selection note`,ignore.case=TRUE))
  stop("BIO7 cannot be reported as a climate-only VIF exclusion; verify the ",
       "separate combined-scenario VIF and climate-only harmonization rationales")
if (s17$climate_plus_SPECTRE_status != "Retained" ||
    !grepl("HANPP",s17$`Definition / derivation`,ignore.case=TRUE))
  stop("S17 NPP carbon percentage must agree with saved combined models and HANPP definition")

write.csv(ref,file.path(out_dir,"Table_S1_full_source_and_retention_audit.csv"),
          row.names=FALSE,na="")
problems <- ref[!ref$reference_status_matches | !ref$scenario_parity |
                  !ref$complete_across_species,
                c("Predictor code","Predictor","Final model status",
                  "climate_only_status","climate_plus_SPECTRE_status",
                  "reference_status_matches","scenario_parity",
                  "complete_across_species"),drop=FALSE]
write.csv(problems,file.path(out_dir,"Table_S1_reference_conflicts.csv"),
          row.names=FALSE,na="")
if (nrow(problems)) stop("Table S1 reference does not agree with the saved models for ",
                          paste(problems$`Predictor code`,collapse=", "),
                          ". See Table_S1_reference_conflicts.csv; no publication table created.")

# Publisher-facing tables. Derivations and references are descriptive metadata,
# while statuses are *derived* from original saved model predictor membership.
# A status is displayed ONCE. Editorial source notes may begin with phrases
# such as "Retained as a ..." or "Removed during correlation screening; ...".
# Remove only those redundant leading words in the publication-facing output;
# preserve the original notes verbatim in the separate source/audit CSV.
selection_note_for_display <- function(status, note) {
  status <- as.character(status)
  note <- trimws(as.character(note))
  if (length(status)!=1L || length(note)!=1L || is.na(note) || !nzchar(note))
    stop("Empty or invalid Table S1 selection note")
  if (identical(status,"Retained")) {
    note <- sub("^Retained[[:space:]]+as[[:space:]]+", "", note,
                ignore.case=TRUE, perl=TRUE)
    note <- sub("^Retained[[:space:]]+", "", note,
                ignore.case=TRUE, perl=TRUE)
  } else if (identical(status,"Removed")) {
    note <- sub(paste0("^Removed[[:space:]]+during[[:space:]]+",
                       "correlation[[:space:]]+screening[[:space:]]*;[[:space:]]*"),
                "Correlation screening: ", note, ignore.case=TRUE, perl=TRUE)
    note <- sub("^Removed[[:space:]]+", "", note,
                ignore.case=TRUE, perl=TRUE)
  } else stop("Unexpected Table S1 model status: ",status)
  note <- trimws(note)
  if (!nzchar(note)) stop("Table S1 selection note contains only a status label")
  paste0(toupper(substr(note,1L,1L)),substring(note,2L))
}

a <- ref[ref$Group=="WorldClim",,drop=FALSE]
b <- ref[ref$Group=="SPECTRE",,drop=FALSE]
A <- data.frame(ID=a$`Predictor code`,Predictor=a$Predictor,Units=a$Units,
                `Final use`=a$actual_final_status,
                `Basis for retention or removal`=mapply(
                  selection_note_for_display,a$actual_final_status,
                  a$`Selection note`,USE.NAMES=FALSE),
                check.names=FALSE,stringsAsFactors=FALSE)
# Cite source datasets as a distinct sentence instead of putting a citation
# with its own publication-year parentheses INSIDE another pair of parentheses.
# Example: '... Source: Schiavina et al. (2019).' (no nesting).
source_line <- paste0(
  sub("[.[:space:]]+$", "", b$`Definition / derivation`),
  ". Source: ",
  sub("[.[:space:]]+$", "", b$`Original source`), ".")
B <- data.frame(ID=b$`Predictor code`,Variable=b$Predictor,
                `Derivation and original data source`=source_line,
                `Units / period`=b$Units,
                `Model decision and screening rationale`=paste0(
                     b$actual_final_status," -- ",mapply(
                       selection_note_for_display,b$actual_final_status,
                       b$`Selection note`,USE.NAMES=FALSE)),
                check.names=FALSE,stringsAsFactors=FALSE)
# Check the published text itself, not only its source fields: no prohibited
# wording, and no parentheses inside parentheses in any cell or heading.
contains_nested_parentheses <- function(x) {
  any(vapply(as.character(x), function(z) {
    depth <- 0L
    for (char in strsplit(z, "", fixed=TRUE)[[1L]]) {
      if (char=="(") {depth <- depth+1L; if(depth>1L) return(TRUE)}
      if (char==")") depth <- max(0L,depth-1L)
    }
    FALSE
  }, logical(1L)))
}
for (section in list(A=A,B=B)) {
  cells <- c(names(section),unlist(section,use.names=FALSE))
  check_publication_language(cells, "Table S1A/S1B published cells")
  if (any(grepl("forest[[:space:]]+trend|human[[:space:]]+impact",cells,
                ignore.case=TRUE)))
    stop("S1 publication table contains a variable excluded before screening")
  if (any(grepl("no direct mechanism is established|specific exclusion step was not documented",
                cells, ignore.case=TRUE)))
    stop("Prohibited generic Table S1 wording still present")
  if (contains_nested_parentheses(cells))
    stop("Table S1 contains nested parentheses; rewrite the relevant note or source")
}
# Prevent recurrence of e.g. "Retained -- Retained as..." and
# "Removed -- Removed during..." at generation time.
if (any(grepl("^(Retained|Removed)[[:space:]]*--[[:space:]]*\\1\\b",
              B$`Model decision and screening rationale`,
              ignore.case=TRUE,perl=TRUE)))
  stop("Table S1 has a duplicated model-status label")
write.csv(A,file.path(out_dir,"Table_S1A_WorldClim.csv"),row.names=FALSE,na="")
write.csv(B,file.path(out_dir,"Table_S1B_SPECTRE.csv"),row.names=FALSE,na="")

# Base grid rendering produces a vector PDF and matching PNG for each section.
# Page height expands to fit every line: no clipping or shrinking to unreadable
# font sizes. S1B is intentionally taller than S1A because its descriptions
# are significantly more detailed.
if (!requireNamespace("grid",quietly=TRUE))
  stop("The recommended R package 'grid' is required for rendering Table S1")

render_table <- function(dat,stem,title,col_inches,footnote,
                         font_pt=10.0,header_pt=10.8) {
  if (ncol(dat)!=length(col_inches)) stop("S1 column-width mismatch: ",stem)
  page_w <- sum(col_inches)+0.62
  left <- 0.31
  pad <- 0.095
  wrap_one <- function(txt,w,pt) {
    txt <- if (is.na(txt)) "" else as.character(txt)
    txt <- gsub("[[:space:]]+"," ",txt)
    # Deliberately conservative estimate to avoid grid text overflows.
    char_max <- max(9L, floor((w-2*pad)*72/(pt*0.59)))
    paste(strwrap(txt,width=char_max),collapse="\n")
  }
  wrapped <- matrix("",nrow=nrow(dat),ncol=ncol(dat))
  nlines <- matrix(1L,nrow=nrow(dat),ncol=ncol(dat))
  for (i in seq_len(nrow(dat))) for (j in seq_len(ncol(dat))) {
    wrapped[i,j] <- wrap_one(dat[[j]][i],col_inches[j],font_pt)
    nlines[i,j] <- length(strsplit(wrapped[i,j],"\n",fixed=TRUE)[[1L]])
  }
  row_heights <- pmax(0.33,apply(nlines,1L,max)*font_pt/72*1.30 + 0.17)
  header_h <- 0.50
  title_h <- 0.57
  footer_text <- wrap_one(footnote,page_w-0.62,9.5)
  footer_lines <- length(strsplit(footer_text,"\n",fixed=TRUE)[[1L]])
  foot_h <- footer_lines*9.5/72*1.38+0.25
  page_h <- 0.20+title_h+header_h+sum(row_heights)+foot_h+0.30

  paint <- function() {
    grid::grid.newpage()
    tx <- function(txt,x,y,pt=font_pt,bold=FALSE,col="#202020")
      grid::grid.text(txt,x=grid::unit(x,"inches"),y=grid::unit(y,"inches"),
        just=c("left","top"),gp=grid::gpar(fontsize=pt,
                                  fontface=if (bold) "bold" else "plain",col=col,
                                  lineheight=1.3))
    rect <- function(x,y,w,h,fill) grid::grid.rect(
      x=grid::unit(x,"inches"),y=grid::unit(y,"inches"),
      width=grid::unit(w,"inches"),height=grid::unit(h,"inches"),
      just=c("left","top"),gp=grid::gpar(col=NA,fill=fill))
    line <- function(y) grid::grid.lines(
      x=grid::unit(c(left,page_w-left),"inches"),
      y=grid::unit(c(y,y),"inches"),gp=grid::gpar(col="#444444",lwd=0.6))
    top <- page_h - 0.20
    tx(title,left,top,pt=16.2,bold=TRUE)
    htop <- top-title_h
    line(htop+0.07)
    for (j in seq_len(ncol(dat))) {
      x <- left+sum(col_inches[seq_len(j-1L)])
      tx(wrap_one(names(dat)[j],col_inches[j],header_pt),x+pad,htop-0.02,
         pt=header_pt,bold=TRUE)
    }
    hbot <- htop-header_h
    line(hbot+0.045)
    yy <- hbot
    for (i in seq_len(nrow(dat))) {
      hh <- row_heights[i]
      if (i %% 2L == 0L) rect(left,yy,page_w-2*left,hh,"#F2F3F4")
      for (j in seq_len(ncol(dat))) {
        xx <- left+sum(col_inches[seq_len(j-1L)])
        if (identical(stem,"Table_S1A_WorldClim") && j==4L &&
            identical(as.character(dat[[j]][i]),"Retained"))
          rect(xx,yy,col_inches[j],hh,"#EAF4EC")
        if (identical(stem,"Table_S1B_SPECTRE") && j==5L &&
            startsWith(as.character(dat[[j]][i]),"Retained"))
          rect(xx,yy,col_inches[j],hh,"#ECF5EE")
        tx(wrapped[i,j],xx+pad,yy-0.07,pt=font_pt)
      }
      yy <- yy-hh
      grid::grid.lines(x=grid::unit(c(left,page_w-left),"inches"),
        y=grid::unit(c(yy,yy),"inches"),
        gp=grid::gpar(col="#D6DADD",lwd=0.35))
    }
    line(yy-0.045)
    tx(footer_text,left,yy-0.14,pt=9.5,col="#444444")
  }
  pdf_file <- file.path(out_dir,paste0(stem,".pdf"))
  png_file <- file.path(out_dir,paste0(stem,".png"))
  # Cairo preserves Unicode symbols such as °, ², en dashes and negative signs
  # when the local R installation supports it. Otherwise use base PDF.
  if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_pdf(pdf_file,width=page_w,height=page_h,family="sans")
  } else {
    grDevices::pdf(pdf_file,width=page_w,height=page_h,
                   family="Helvetica",onefile=TRUE,useDingbats=FALSE)
  }
  tryCatch(paint(),finally=grDevices::dev.off())
  # PNGs are optional if the local graphics device cannot render them.
  tryCatch({
    grDevices::png(png_file,width=page_w,height=page_h,units="in",
                   res=s1_png_dpi,bg="white")
    tryCatch(paint(),finally=grDevices::dev.off())
  },error=function(e) warning("S1 PDF created; PNG export failed for ",stem,
                               ": ",conditionMessage(e),call.=FALSE))
  message(stem,": ",nrow(dat)," rows; ",round(page_w,2)," x ",
          round(page_h,2)," inches. PDF / PNG outputs: ",out_dir)
  invisible(TRUE)
}

# Captions deliberately contain only publication content: no selection-review
# reminders. The detailed BIO7 rationale appears once, in the BIO7 row.
s1a_title <- "A. WorldClim variables (19 candidates)"
s1a_footnote <- paste0("Final climate predictors retained in both scenarios: ",
 paste(a$`Predictor code`[a$actual_final_status=="Retained"],collapse=", "), ".")
s1b_title <- "B. SPECTRE continuous predictors: derivation and model status"
s1b_footnote <- paste0("Definitions follow the original 24-layer SPECTRE release ",
 "(Branco et al., 2023; Zenodo DOI: 10.5281/zenodo.10256191), its original-source ",
 "metadata, and Branco et al. (2025). The release does not report a native ",
 "unit for the temperature slope. The HANPP source raster is much coarser ",
 "than the approximately 1-km model grid.")
check_publication_language(c(s1a_title,s1a_footnote,s1b_title,s1b_footnote),
                           "Table S1 title/caption")
render_table(A,"Table_S1A_WorldClim",s1a_title,
 col_inches=c(0.70,2.62,1.12,1.06,7.1),
 footnote=s1a_footnote,font_pt=10.7)
render_table(B,"Table_S1B_SPECTRE",s1b_title,
 col_inches=c(0.63,1.92,5.22,1.73,5.90),
 footnote=s1b_footnote,font_pt=9.8)

writeLines(c(
  "HAWAI'I TABLE S1 SOURCE AND VERIFICATION REPORT",
  paste("Source dictionary:",ref_path),
  paste("Model manifest:",manifest_path),
  "WorldClim variables considered: 19", "SPECTRE variables considered: 14", 
  "The SPECTRE section includes only continuous predictors considered for modeling.",
  paste("Final climate-only predictors:",
        paste(sort(a$model_predictor_id[a$actual_final_status=="Retained"]),collapse=", ")),
  paste("Retained SPECTRE predictors:",
        paste(sort(b$model_predictor_id[b$actual_final_status=="Retained"]),collapse=", ")),
  paste("Saved model inventories verified:",nrow(manifest)),
  paste("Reference/membership conflicts:",nrow(problems)),
  "BIO7: combined VIF screening; climate-only harmonization, not separate VIF.",
  "S17: HANPP percentage; retained in all combined models.",
  "Source definitions and original citations are editorial documentation, NOT calculated model results.",
  "No model outputs are altered; there are no hard-coded numerical model results.",
  "Tables written as CSV, vector PDF and PNG (PNG requires working R graphics device)."
),file.path(out_dir,"Table_S1_README_AND_QC.txt"))
message("Verified Supplementary Table S1 completed: ",out_dir)
