# =============================================================================
# FULL-DATA JACKKNIFE TRAINING GAIN — SUPPLEMENTARY TABLES ONLY
# Uses existing maxnet_jackknife_results.csv from each final fitted model.
# Does NOT recalculate models or substitute cross-validation test gain.
# =============================================================================

output_dir <- file.path(getwd(), "full_data_training_gain_tables")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)

locate_runs <- function(start=getwd()) {
  here <- normalizePath(start, winslash="/", mustWork=TRUE)
  while (TRUE) {
    candidate <- file.path(here, "maxent models", "hawaii to hawaii", "with replication")
    if (dir.exists(candidate)) return(candidate)
    if (identical(dirname(here), here)) break
    here <- dirname(here)
  }
  stop("Cannot locate sibling maxent models/hawaii to hawaii/with replication from ", start)
}

root <- locate_runs()
dirs <- list.dirs(root, recursive=FALSE, full.names=TRUE)
dirs <- dirs[grepl("^running maxent using r ", basename(dirs), ignore.case=TRUE)]
raw <- sub("^running maxent using r ", "", basename(dirs), ignore.case=TRUE)
scenario <- ifelse(grepl(" climate only$", raw, ignore.case=TRUE), "climate", "all")
sp <- tolower(trimws(sub(" climate only$", "", raw, ignore.case=TRUE)))
sp[sp=="cheloneae"] <- "chelonae"
sp[sp=="gordoneae"] <- "gordonae"
index <- data.frame(species=sp, scenario=scenario, root=dirs, stringsAsFactors=FALSE)
index <- index[index$species %in% c("abscessus","chelonae","chimaera","gordonae"),,drop=FALSE]
index$key <- paste(index$species,index$scenario,sep="|")
expected <- as.vector(outer(c("abscessus","chelonae","chimaera","gordonae"),
                            c("climate","all"),paste,sep="|"))
if (anyDuplicated(index$key) || !setequal(index$key,expected))
  stop("Expected eight unique models for supplementary jackknife table")
index <- index[match(expected,index$key),,drop=FALSE]
index$input <- file.path(index$root, "JavaFree_maxnet", "results",
                         "maxent_final_model", "maxnet_jackknife_results.csv")
if (any(!file.exists(index$input))) stop("Missing FINAL-MODEL training jackknife CSV(s):\n",
  paste(index$input[!file.exists(index$input)],collapse="\n"),
  "\nThe original model must have been run with maxnet_make_jackknife=TRUE.")
write.csv(index, file.path(output_dir,"input_sources.csv"),row.names=FALSE)

records <- lapply(seq_len(nrow(index)),function(i) {
  src <- read.csv(index$input[i], stringsAsFactors=FALSE, check.names=FALSE)
  required <- c("variant","variable","training_gain")
  if (!all(required %in% names(src))) stop("Invalid full-data jackknife columns in ",index$input[i])
  src <- src[src$variant %in% c("all","only"),,drop=FALSE]
  if (!nrow(src) || sum(src$variant=="all")!=1L ||
      anyDuplicated(paste(src$variant,src$variable)))
    stop("Invalid/missing all-model jackknife row or duplicate predictor fits: ",index$input[i])
  if (any(!is.finite(src$training_gain)))
    stop("Full-data training gain missing/nonfinite for ",index$key[i],
         "; cannot write an incomplete supplementary table")
  data.frame(species=paste0("M. ",index$species[i]), scenario=index$scenario[i],
             predictor=ifelse(src$variant=="all","(All predictors)",src$variable),
             training_gain=src$training_gain,
             interpretation="training_gain_not_independent_test_gain",
             source_file=index$input[i], stringsAsFactors=FALSE)
})
long <- do.call(rbind,records)
write.csv(long, file.path(output_dir,"full_data_training_gain_long.csv"), row.names=FALSE)

# One table for each predictor set. Never confuse these with CV test-gain tables.
species_names <- c("M. abscessus","M. chelonae","M. chimaera","M. gordonae")
tex_escape <- function(x) {
  slash <- intToUtf8(92L)
  vapply(as.character(x), function(item) {
    chars <- strsplit(item, '', fixed=TRUE)[[1L]]
    paste0(ifelse(chars %in% c('_','%','&','#'), paste0(slash,chars), chars),
           collapse='')
  }, character(1), USE.NAMES=FALSE)
}
for (sc in c("climate","all")) {
  dat <- long[long$scenario==sc,,drop=FALSE]
  vars <- sort(setdiff(unique(dat$predictor),"(All predictors)"))
  predictors <- c("(All predictors)", vars)
  table <- data.frame(Predictor=predictors, stringsAsFactors=FALSE,check.names=FALSE)
  for (species in species_names) {
    d <- dat[dat$species==species,,drop=FALSE]
    v <- d$training_gain[match(predictors,d$predictor)]
    table[[species]] <- v
  }
  stem <- file.path(output_dir,paste0("full_data_training_gain_",sc))
  write.csv(table,paste0(stem,".csv"),row.names=FALSE, na="")
  # LaTeX is optional to compile; no installation requirement to extract the CSV.
  head <- paste(c("Predictor",species_names),collapse=" & ")
  body <- vapply(seq_len(nrow(table)),function(j) {
    vals <- vapply(table[-1L],function(x) {
      z <- x[j]
      if (!is.finite(z)) "--" else sprintf("%.4f",z)
    },character(1))
    paste0(paste(c(tex_escape(table$Predictor[j]),vals),collapse=" & ")," \\\\")
  },character(1))
  slash <- intToUtf8(92L)
  line_end <- paste0(slash,slash)
  command <- function(z) paste0(slash,z)
  tex <- c(command('documentclass[10pt]{article}'),
           command('usepackage[margin=0.8in]{geometry}'),
           command('usepackage{longtable}'),command('begin{document}'),
           paste0(command('section*{Full-data training gain: '),
                  if (sc=='all') 'Climate + SPECTRE' else 'Climate', '}'),
           'Training gain is descriptive; it is NOT cross-validated test gain.',
           command('begin{longtable}{lrrrr}'), paste0(head,' ',line_end),
           command('hline'),
           body,command('end{longtable}'),command('end{document}'))
  writeLines(tex,paste0(stem,".tex"))
}
message("Wrote descriptive full-data TRAINING jackknife supplementary CSV/TeX tables to: ", output_dir)
