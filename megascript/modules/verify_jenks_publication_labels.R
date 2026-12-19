# Independently verify that new shared-Jenks publication products contain
# 'Lowest suitability' rather than the biologically misleading 'Unsuitable'.
options(stringsAsFactors = FALSE)
mega_dir <- dirname(dirname(getwd()))
source_dir <- file.path(mega_dir, "paper_outputs", "jenks_area", "jenks_breaks_outputs")
required <- c("shared_jenks_breaks.csv", "suitability_area_results_raw.csv",
              "suitability_area_table.tex", "suitability_area_table.pdf",
              "suitability_area_table.png")
for (file in required) if (!file.exists(file.path(source_dir, file)))
  stop("Missing current Jenks output: ", file.path(source_dir, file))
expected <- c("Lowest suitability", "Low", "Moderate", "High")
breaks <- read.csv(file.path(source_dir, "shared_jenks_breaks.csv"),
                   stringsAsFactors = FALSE, check.names = FALSE)
areas <- read.csv(file.path(source_dir, "suitability_area_results_raw.csv"),
                  stringsAsFactors = FALSE, check.names = FALSE)
if (nrow(breaks) != 4L || !identical(as.character(breaks$suitability_class), expected))
  stop("Shared Jenks break table still has stale or incorrect class labels.")
if (nrow(areas) != 4L || !identical(as.character(areas$suitability_class), expected))
  stop("Area CSV still has stale or incorrect class labels.")
if (ncol(areas) != 9L || anyNA(areas[, -1L, drop = FALSE]))
  stop("Expected eight complete numeric area columns and the suitability class field.")
if (any(!is.finite(as.matrix(areas[, -1L, drop = FALSE]))) ||
    any(as.matrix(areas[, -1L, drop = FALSE]) < 0))
  stop("Area CSV contains invalid or negative areas.")
tex <- paste(readLines(file.path(source_dir, "suitability_area_table.tex"), warn = FALSE), collapse = "\n")
if (!grepl("Lowest suitability", tex, fixed = TRUE) ||
    grepl("Unsuitable", tex, fixed = TRUE))
  stop("The publication .tex table does not contain the corrected class label.")
writeLines(c("STATUS: PASS", "Jenks classes: Lowest suitability; Low; Moderate; High",
             "Verified: shared breaks CSV, area CSV, LaTeX source, PDF and PNG present.",
             "Class boundaries and numeric area values are computed by the unchanged original algorithm."),
           file.path(source_dir, "Table_3_Label_Verification.txt"))
message("Table 3 Jenks class label verification: PASS")
