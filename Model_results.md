# Hawaiʻi model results

Climate denotes the five WorldClim predictors. Combined adds ten SPECTRE predictors. Results come from the December 18, 2026 analysis.

## Occurrence filtering for both scenarios

| Species | Input records | Unique sites | Repeated cells | Other exclusions | Retained cells |
| --- | --- | --- | --- | --- | --- |
| M. abscessus | 110 | 99 | 19 | 3 | 88 |
| M. chelonae | 109 | 102 | 18 | 6 | 85 |
| M. chimaera | 100 | 86 | 22 | 6 | 72 |
| M. gordonae | 37 | 35 | 4 | 1 | 32 |

## Selected model settings

| Species | Predictors | Features | Multiplier | Mean training ΔAICc |
| --- | --- | --- | --- | --- |
| M. abscessus | Climate | LQH | 3 | 6.7641 |
| M. chelonae | Climate | LQ | 5 | 8.0896 |
| M. chimaera | Climate | LQHP | 1 | 6.4988 |
| M. gordonae | Climate | L | 3 | 2.4765 |
| M. abscessus | Combined | LQH | 3 | 4.8078 |
| M. chelonae | Combined | H | 2 | 1.8017 |
| M. chimaera | Combined | LQHP | 4 | 14.6050 |
| M. gordonae | Combined | H | 5 | 2.0211 |

## Spatial validation across four blocks (mean ± SD)

| Species | Predictors | Test AUC | Kappa | TSS |
| --- | --- | --- | --- | --- |
| M. abscessus | Climate | 0.8146 ± 0.1584 | 0.0083 ± 0.0068 | 0.5142 ± 0.3779 |
| M. chelonae | Climate | 0.7425 ± 0.1868 | 0.0039 ± 0.0055 | 0.3240 ± 0.3786 |
| M. chimaera | Climate | 0.8532 ± 0.1367 | 0.0132 ± 0.0077 | 0.5175 ± 0.3594 |
| M. gordonae | Climate | 0.8085 ± 0.1287 | 0.0026 ± 0.0020 | 0.4683 ± 0.3534 |
| M. abscessus | Combined | 0.8638 ± 0.1276 | 0.0155 ± 0.0092 | 0.5436 ± 0.3351 |
| M. chelonae | Combined | 0.8737 ± 0.0641 | 0.0148 ± 0.0054 | 0.5421 ± 0.1493 |
| M. chimaera | Combined | 0.9546 ± 0.0368 | 0.0161 ± 0.0068 | 0.6978 ± 0.1397 |
| M. gordonae | Combined | 0.9035 ± 0.0627 | 0.0041 ± 0.0012 | 0.4790 ± 0.3196 |

## Full-data area above the 10th-percentile training-presence threshold

| Species | Climate (km²) | Combined (km²) | Decrease |
| --- | --- | --- | --- |
| M. abscessus | 7,272.3 | 2,176.9 | 70.1% |
| M. chelonae | 10,639.2 | 2,536.2 | 76.2% |
| M. chimaera | 5,061.8 | 2,278.5 | 55.0% |
| M. gordonae | 7,928.7 | 3,582.4 | 54.8% |

## Single-predictor test gains

Means use evaluable folds. Some combined-model single-predictor means used fewer folds than the corresponding full model. The summary export does not identify the affected rows. Numerical zero is a reported gain.

### Climate only

| Model or predictor | M. abscessus | M. chelonae | M. chimaera | M. gordonae |
| --- | --- | --- | --- | --- |
| Full Model | 0.3237 | 0.2093 | 0.7111 | 0.5534 |
| Only Annual Mean Temp. | 0.5524 | 0.3175 | 0.7103 | 0.5797 |
| Only Isothermality | 0.275 | 0.1269 | 0.3949 | 0.0967 |
| Only Temp. Seasonality | 0.0475 | -0.0169 | 0.1383 | -7e-04 |
| Only Annual Precip. | 0.0544 | -0.0287 | -0.0443 | -0.0365 |
| Only Precip. Seasonality | 0.0493 | 0.0049 | 0.0879 | -0.0199 |

### Climate + SPECTRE

| Model or predictor | M. abscessus | M. chelonae | M. chimaera | M. gordonae |
| --- | --- | --- | --- | --- |
| Full Model | 0.9414 | 1.0997 | 2.0299 | 1.1365 |
| Only Annual Mean Temp. | 0.5524 | 0.4187 | 0.6616 | 0.5587 |
| Only Isothermality | 0.275 | -0.1081 | 0.6922 | 0.004 |
| Only Temp. Seasonality | 0.0475 | -0.0981 | 0.2114 | 0 |
| Only Annual Precip. | 0.0544 | -0.0577 | 0.0271 | -0.047 |
| Only Precip. Seasonality | 0.0493 | 0.0021 | 0.0911 | 0 |
| Only Hazard Potential | -0.0567 | -0.0942 | 0.0131 | 0 |
| Only Built Area | 1.1753 | 1.194 | 1.517 | 0.917 |
| Only Road Density | 0.7211 | 0.6751 | 1.2586 | 0.6764 |
| Only Human Footprint | 0.8171 | 0.8044 | 1.1481 | 1.046 |
| Only Fire Occurrence | 0.0118 | 0.0032 | -0.0126 | 0 |
| Only Crop Percentage | 0.0787 | 0.0372 | 0.0072 | 0 |
| Only Livestock Biomass | 0.0451 | 0.0083 | 0.0668 | -0.0048 |
| Only Forest Loss | 0.0501 | -0.028 | -0.0194 | 0 |
| Only NPP Carbon Percentage | -0.1021 | -0.0113 | -0.0471 | -0.0195 |
| Only Temperature Trend | -0.1021 | 0.1016 | 0.589 | 0.0079 |

## Shared Jenks breaks

| class | suitability_class | lower_break | upper_break |
| --- | --- | --- | --- |
| 1 | Lowest suitability | 0 | 0.144189104437828 |
| 2 | Low | 0.144189104437828 | 0.385219812393188 |
| 3 | Moderate | 0.385219812393188 | 0.65872722864151 |
| 4 | High | 0.65872722864151 | 1 |

## Area by Jenks class (km²)

| Model | Lowest suitability | Low | Moderate | High |
| --- | --- | --- | --- | --- |
| M. abscessus  ·  climate | 7972.09 | 3213.27 | 2691.52 | 2867.27 |
| M. abscessus · Combined | 12417.23 | 2550.44 | 904.79 | 855.14 |
| M. chelonae  ·  climate | 4146.43 | 4428.59 | 4243.38 | 3925.75 |
| M. chelonae · Combined | 12688.35 | 2317.94 | 831.49 | 889.82 |
| M. chimaera  ·  climate | 11078.96 | 2558.32 | 1666.93 | 1439.94 |
| M. chimaera · Combined | 13847.72 | 1572.35 | 649.43 | 658.10 |
| M. gordonae  ·  climate | 6636.97 | 3245.58 | 3378.78 | 3482.82 |
| M. gordonae · Combined | 10434.26 | 3157.31 | 965.48 | 2170.55 |

[Fold-level performance and VIFs](Diagnostics.md)
