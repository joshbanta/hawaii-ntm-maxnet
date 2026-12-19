# Call from the repository root. Both arguments refer to private locations.
# The analysis contracts (row counts, taxa and fields) refer to this study only.
prepare_project <- function(master, work) {
  repo <- normalizePath(".", mustWork=TRUE)
  stopifnot(file.exists(master),file.exists("Predictors.md"),dir.exists("02_Models"))
  work <- file.path(normalizePath(dirname(work),mustWork=TRUE),basename(work))
  if(file.exists(work) || startsWith(work,paste0(repo,"/")))
    stop("Choose a new working folder outside the repository.")
  raw <- read.csv(master, colClasses="character", check.names=FALSE,
                  na.strings=c("NA",""), strip.white=TRUE)
  fields <- paste0("NTM_TAXA_",1:6)
  stopifnot(all(c("category","Longitude","Latitude",fields) %in% names(raw)))
  lon <- as.numeric(raw$Longitude)
  lat <- as.numeric(raw$Latitude)
  use <- which(raw$category=="Environmental" & is.finite(lon) & is.finite(lat))
  xy <- data.frame(lon=lon[use],lat=lat[use])
  key <- function(x) sprintf("%.15g|%.15g",x[[1]],x[[2]])
  if(length(use)!=2748L || length(unique(key(xy)))!=1099L)
    stop("Expected 2,748 georeferenced environmental records at 1,099 sites. Check master file.")
  taxa <- as.matrix(raw[use,fields])
  taxa[] <- tolower(trimws(taxa))
  taxa[is.na(taxa)] <- ""
  # One spelling variant in field 2. No fuzzy matching or substring matching.
  typo <- taxa=="mycobacterium-absessus"
  if(sum(typo)!=1L) stop("Unexpected spelling-variant count. Check master file.")
  taxa[typo] <- "mycobacterium-abscessus"
  sp <- c("abscessus","chelonae","chimaera","gordonae")
  wanted <- paste0("mycobacterium-",sp)
  # Include each sample once per species, even if a name repeats within its row.
  # Keep repeated samples at a location. The modeling driver handles cell duplicates.
  inputs <- lapply(wanted,function(s) xy[rowSums(taxa==s)>0,,drop=FALSE])
  n <- vapply(inputs,nrow,integer(1))
  sites <- vapply(inputs,function(x) length(unique(key(x))),integer(1))
  print(data.frame(species=sp,records=n,unique_locations=sites),row.names=FALSE)
  if(any(n!=c(110,109,100,37)) || any(sites!=c(99,102,86,35)) ||
     length(unique(unlist(lapply(inputs,key))))!=262L)
    stop("Source totals differ from the audited master. No files written.")
  reference <- grep("^\\|", readLines("Predictors.md",encoding="UTF-8"),value=TRUE)[-2]
  ref <- read.table(text=reference,header=TRUE,sep="|",quote="",comment.char="",
                    colClasses="character",check.names=FALSE,strip.white=TRUE)[,2:9]
  names(ref) <- trimws(names(ref))
  ref[] <- lapply(ref,trimws)
  stopifnot(nrow(ref)==33, sum(ref[["Final model status"]]=="Retained")==15)
  if(!dir.create(work)) stop("Cannot create working folder")
  copy_tree <- function(src,dest) {
    if(!all(file.copy(src,dest,recursive=TRUE,overwrite=FALSE))) stop("Copy failed: ",src)
  }
  copy_tree("megascript",work)
  refdir <- file.path(work,"megascript","reference_data")
  dir.create(refdir,showWarnings=FALSE)
  write.csv(ref,file.path(refdir,"Table_S1_predictor_description_reference.csv"),
            fileEncoding="UTF-8",row.names=FALSE)
  base <- file.path(work,"maxent models","hawaii to hawaii","with replication")
  stage <- function(name,data,engine) {
    folder <- file.path(base,name)
    stopifnot(dir.create(folder,recursive=TRUE))
    copy_tree(file.path(engine,"JavaFree_maxnet"),folder)
    out <- file.path(folder,"occ.csv")
    write.csv(data,out,row.names=FALSE,quote=FALSE)
    stopifnot(identical(key(read.csv(out)),key(data)))
  }
  stage("all species",unique(xy),"01_Background")
  for(i in seq_along(sp)) for(suffix in c(""," climate only"))
    stage(paste0("running maxent using r ",sp[i],suffix),inputs[[i]],"02_Models")
  message("Private inputs and scripts prepared. See README for the raster inputs.")
  invisible(base)
}
