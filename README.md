# Built Environments Reshape Predicted Habitat Suitability for Nontuberculous Mycobacteria in Hawaiʻi

Analysis code and aggregate results for four species and two predictor sets. The eight species models use the R implementation of Maxent (`maxnet`) and four geographic validation blocks. Java is not required.

| File | Contents |
| --- | --- |
| [Model results](Model_results.md) | Occurrence counts, selected settings, discrimination, test gains and area estimates |
| [Diagnostics](Diagnostics.md) | Fold allocation, metrics by fold, means, sample standard deviations and final variance inflation factors |
| [Predictors](Predictors.md) | Definitions, source information and selection decisions for the 33 candidate predictors |
| [Pearson correlation matrix](Hawaii_NTM_Pearson_Correlations.xlsx) | Pairwise correlations for all 33 candidate predictors in Supplementary Table S1 (Excel) |
| [Study methods](Methods.md) | Occurrence extraction, background sampling, validation and manuscript table numbering |
| [Reproduction guide](Reproduction.md) | Inputs, dependencies, working directories and execution order |

## Scope and data access

The tables summarize the December 18, 2026 analysis. No original sample records, point coordinates, fitted objects, maps of sampling locations or CSV files are distributed. The aggregate tables can be read directly on GitHub. Reproducing the fits requires the original study inputs. Contact the corresponding author regarding access.

The environmental sampling campaign is described by [Wilsey et al. (2026)](https://doi.org/10.1128/aem.00269-26). The earlier climate analysis is described by [Koch et al. (2025)](https://doi.org/10.1093/ofid/ofaf232). See [WorldClim](https://www.worldclim.org/data/worldclim21.html) and the predictor inventory for environmental data sources.

## Code organization

- [prepare_project.R](prepare_project.R) checks the input table, creates the pooled and species files, and stages the code in a separate working directory.
- [01_Background](01_Background/) contains the pooled sampling workflow.
- [02_Models](02_Models/) contains the shared Java-free code used for each of the eight species models.
- [megascript](megascript/) compiles tables, maps and response curves from the completed fits.
- [Supporting scripts](Supporting_scripts/) contains environmental preparation and screening utilities and the two supplementary figure scripts.

Use a private working directory outside this repository. Local runs create files containing locations and computer-specific paths. The included ignore rules are a precaution. Inspect all staged files before committing.
