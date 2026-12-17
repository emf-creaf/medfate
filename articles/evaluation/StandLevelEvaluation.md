# Model evaluation in experimental plots

## Introduction

This document presents **medfate** (**ver. 5.3.0**) model evaluation
results at stand-level, using data from a set of **7 experimental forest
plots**. The main source of observed data are SAPFLUXNET database
([Poyatos et
al. 2021](https://essd.copernicus.org/articles/13/2607/2021/)) and
FLUXNET 2015 dataset ([Pastorello et
al. 2020](https://doi.org/10.1038/s41597-020-0534-3)).

### List of sites

The table below lists the experimental forest plots used in the report
and the data sources available.

| Country | Plot | Stand | SAPFLUXNET | FLUXNET/ICOS |
|:---|:---|:---|:---|:---|
| Australia | Wombat | Mixed eucalyptus forest | AUS_WOM | AU-Wom |
| France | Puéchabon | Dense evergreen forest dominated by Q. ilex | FRA_PUE | FR-Pue |
| France | Hesse | Naturally regenerated, managed beech forest | FRA_HES_HE2_NON | FR-Hes |
| France | Font-Blanche | Mixed forest with P. halepensis and Q. ilex |  | FR-Fbn |
| Israel | Yatir | Pinus halepensis managed plantation | ISR_YAT_YAT | IL-Yat |
| Portugal | Mitra II | Evergreen forest dominated by Quercus ilex subsp. rotundifolia | PRT_MIT | PT-Mi1 |
| Spain | Prades (Tillar valley) | Mixed forest with P. sylvestris (overstory) Q. ilex (midstory) | ESP_TIL_MIX |  |

### Parametrization and simulations

Forest water balance simulations (i.e. function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)) have
been conducted using the three transpiration modes (i.e. `Granier`,
`Sperry` or `Sureau`).

The set of control parameters modified from defaults in simulations are
the following:

| transpirationMode | soilDomains | rhizosphereOverlap | stemCavitationRecovery | leafCavitationRecovery | subdailyResults | verbose | segmentedXylemVulnerability |
|:---|:---|:---|:---|:---|:---|:---|:---|
| Granier | dual | partial | rate | total | FALSE | FALSE | NA |
| Sperry | dual | partial | rate | total | FALSE | FALSE | TRUE |
| Sureau | dual | partial | rate | rate | FALSE | FALSE | FALSE |

Soil characteristics have been tuned to modulate total available water
and fit observed saturation and residual moisture values, but
calibration exercises have not been conducted. When available, however,
local leaf area to sapwood area ratios have been used. Thus, the
evaluation exercise is meant to be more or less representative of
simulations with default species-level trait data.

### Evaluation variables

The table below lists the set of predicted variables that are evaluated
and the data sources used:

| Variable | Level | Observation source | Units |
|----|----|----|----|
| Sensible heat turbulent flux | Stand | FLUXNET / ICOS | MJ/m2 |
| Latent heat turbulent flux | Stand | FLUXNET / ICOS | MJ/m2 |
| Gross primary productivity | Stand | FLUXNET / ICOS | gC/m2 |
| Soil moisture content (topsoil) | Stand | SAPFLUXNET / FLUXNET / ICOS | % vol. |
| Transpiration per leaf area | Plant | SAPFLUXNET | l/m2 |
| Predawn/midday leaf water potential | Plant | SAPFLUXNET (addition) | MPa |

### Structure of site reports

The following contains as many sections as forest stands included in the
evaluation. The following sub-sections are reported for each stand:

1.  **General information**: General information about the site,
    topography, soil and climate, as well as data sources used.
2.  **Model inputs**: Description of model inputs (vegetation, soil,
    custom species parameters and parameterization remarks).
3.  **Climate**: Graphical description of climate inputs and predicted
    soil/canopy temperatures (under Sperry).
4.  **Evaluation results**: Evaluation results are presented for
    variables with available measurements.

## Wombat

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Wombat |
| Country | Australia |
| SAPFLUXNET code | AUS_WOM |
| SAPFLUXNET contributor (affiliation) | Anne Griebel (U. of Melbourne) |
| FLUXNET/ICOS code | AU-Wom |
| FLUXNET/ICOS contributor (affiliation) | Stefan Arndt (U. of Melbourne) |
| Latitude (º) | -37.4222 |
| Longitude (º) | 144.0944 |
| Elevation (m) | 705 |
| Slope (º) | 0 |
| Aspect (º) | 0 |
| Parent material |  |
| Soil texture | Loam |
| MAT (ºC) | 10.9 |
| MAP (mm) | 1024 |
| Forest stand | Mixed eucalyptus forest |
| Stand LAI | 2.2 |
| Stand description DOI | 10.1016/j.foreco.2016.12.017 |
| Species simulated | Eucalyptus obliqua, E. radiata, E. rubida |
| Species parameter table | SpParamsAU |
| Simulation period | 2013-2015 |
| Evaluation period | 2013-2015 |

### Model inputs

#### Vegetation

| Species            | DBH | Height |      N | Z50 |  Z95 |   LAI |
|:-------------------|----:|-------:|-------:|----:|-----:|------:|
| Eucalyptus obliqua |  23 |   2200 | 712.60 | 300 | 1000 | 1.540 |
| Eucalyptus rubida  |  23 |   2200 | 213.78 | 300 | 1000 | 0.462 |
| Eucalyptus radiata |  23 |   2200 |  91.62 | 300 | 1000 | 0.198 |

#### Soil

| widths |  clay |     sand |    om |        bd |   rfc |
|-------:|------:|---------:|------:|----------:|------:|
|    100 | 24.30 | 55.13333 | 8.340 | 0.9866667 | 13.60 |
|    200 | 25.00 | 50.00000 | 6.000 | 1.1000000 | 14.00 |
|    700 | 35.25 | 44.60000 | 4.465 | 1.2100000 | 14.35 |
|   1000 | 33.10 | 45.90000 | 4.160 | 1.2800000 | 50.00 |
|   2000 | 33.10 | 45.90000 | 0.000 | 1.3500000 | 90.00 |

#### Custom traits

| Species            |    Al2As |
|:-------------------|---------:|
| Eucalyptus obliqua | 4838.652 |
| Eucalyptus rubida  | 4838.652 |
| Eucalyptus radiata | 4838.652 |

#### Custom control

||
||
||

#### Remarks

| Title           | Remark                                         |
|:----------------|:-----------------------------------------------|
| Soil            | Taken from SoilGrids                           |
| Vegetation      | No understory or secondary species considered. |
| Weather         |                                                |
| Sapflow         | Species-level Huber value used for scaling     |
| Eddy covariance | Variables taken: LE_CORR and GPP_NT_VUT_REF    |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-16-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-17-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-18-1.png)

### Evaluation results

#### Sensible heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| WOMBAT | sperry | 730 | -1.431456 | -41.42357 | 3.940473 | 114.0297 | 0.5211400 | -0.0944364 | 0.0375437 |
| WOMBAT | sureau | 730 | -1.175192 | -34.00779 | 3.866884 | 111.9002 | 0.5267745 | -0.0690259 | 0.0555178 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-38-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-39-1.png)

#### Latent heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| WOMBAT | sperry | 730 | -2.544260 | -44.13066 | 2.773065 | 48.09933 | 0.7280392 | -0.1787859 | -0.1066182 |
| WOMBAT | sureau | 730 | -2.881064 | -49.97258 | 3.090111 | 53.59854 | 0.6993976 | -0.3862066 | -0.2331384 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-45-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-46-1.png)

#### Gross primary productivity

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| WOMBAT | granier | 730 | -2.3748524 | -43.06430 | 2.457119 | 44.55607 | 0.7457413 | -0.3613175 | -0.1745626 |
| WOMBAT | sperry | 730 | -0.7168228 | -12.99848 | 1.410580 | 25.57870 | 0.7392506 | 0.4537672 | 0.3257085 |
| WOMBAT | sureau | 730 | -0.9037318 | -16.38779 | 1.468438 | 26.62787 | 0.7562533 | 0.4225422 | 0.2980508 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-52-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-53-1.png)

#### Soil water content (SWC.1)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| WOMBAT | granier | 1035 | -0.0597896 | -28.46473 | 0.0729993 | 34.75363 | 0.5339191 | -0.6611362 | -0.4258494 |
| WOMBAT | sperry | 1035 | -0.0652751 | -31.07628 | 0.0755334 | 35.96007 | 0.5879680 | -0.7690960 | -0.4753464 |
| WOMBAT | sureau | 1035 | -0.0624244 | -29.71911 | 0.0741003 | 35.27778 | 0.5510511 | -0.7085243 | -0.4473539 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-59-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-60-1.png)

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| WOMBAT | T1_7943 | granier | 1035 | -0.1081110 | -27.959994 | 0.1222158 | 31.60783 | 0.9083485 | 0.6133956 | 0.3973897 |
| WOMBAT | T1_7943 | sperry | 1035 | 0.0323046 | 8.354715 | 0.1360092 | 35.17512 | 0.9245394 | 0.3384062 | 0.3293784 |
| WOMBAT | T1_7943 | sureau | 1035 | -0.0955374 | -24.708185 | 0.1475857 | 38.16906 | 0.9066925 | 0.4725072 | 0.2722984 |
| WOMBAT | T2_8039 | granier | 1035 | -0.0823627 | -19.183883 | 0.1208118 | 28.13942 | 0.9024800 | 0.7301030 | 0.5401855 |
| WOMBAT | T2_8039 | sperry | 1035 | -0.1543371 | -35.948122 | 0.1600963 | 37.28955 | 0.9338218 | 0.5532765 | 0.3906671 |
| WOMBAT | T2_8039 | sureau | 1035 | -0.0407641 | -9.494749 | 0.1205193 | 28.07130 | 0.9407245 | 0.7369141 | 0.5412986 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-66-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-66-2.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-66-3.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-66-4.png)

## Puéchabon

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Puéchabon |
| Country | France |
| SAPFLUXNET code | FRA_PUE |
| SAPFLUXNET contributor (affiliation) | Jean-Marc Limousin (CEFE-CNRS) |
| FLUXNET/ICOS code | FR-Pue |
| FLUXNET/ICOS contributor (affiliation) | Jean-Marc Limousin (CEFE-CNRS) |
| Latitude (º) | 43.74 |
| Longitude (º) | 3.6 |
| Elevation (m) | 270 |
| Slope (º) | 0 |
| Aspect (º) | 0 |
| Parent material | Limestone |
| Soil texture | Silty clay loam |
| MAT (ºC) | 13.4 |
| MAP (mm) | 720 |
| Forest stand | Dense evergreen forest dominated by Q. ilex |
| Stand LAI | 2 |
| Stand description DOI | 10.1111/j.1365-2486.2009.01852.x |
| Species simulated | Quercus ilex, Buxus sempervirens |
| Species parameter table | SpParamsFR |
| Simulation period | 2004-2006 |
| Evaluation period | 2004-2006 |

### Model inputs

#### Vegetation

| Species            |    DBH |   Height |    N | Z50 | Z95 | LAI | Cover |
|:-------------------|-------:|---------:|-----:|----:|:----|----:|------:|
| Quercus ilex       | 9.1156 | 530.2222 | 1750 | 300 | NA  | 2.0 |    NA |
| Buxus sempervirens |     NA | 200.0000 |   NA |  NA | NA  | 0.2 |    13 |
| Herbaceous layer   |     NA |  20.0000 |   NA |  NA | NA  |  NA |    10 |

#### Soil

| widths | clay | sand |  om |   bd | rfc | VG_theta_sat | VG_theta_res | VG_n | VG_alpha |     Ksat |
|-------:|-----:|-----:|----:|-----:|----:|-------------:|-------------:|-----:|---------:|---------:|
|    200 |   39 |   26 |   6 | 1.45 |  75 |          0.5 |        0.098 | 1.55 | 5.099887 | 1107.446 |
|    800 |   39 |   26 |   3 | 1.45 |  82 |          0.5 |        0.098 | 1.55 | 5.099887 | 1107.446 |
|   3000 |   39 |   26 |   1 | 1.45 |  93 |          0.5 |        0.098 | 1.55 | 5.099887 | 1107.446 |

#### Custom traits

| Species | Hmax | Hmed | SLA | VCleaf_kmax | Kmax_stemxylem | LeafEPS | LeafPI0 | LeafAF | StemEPS | StemPI0 | StemAF | Al2As |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Quercus ilex | 1240 | 450 | 4.55 | 2.63 | 0.40 | 15 | -2.5 | 0.4 | 15 | -2.5 | 0.4 | 1540.671 |
| Buxus sempervirens | NA | NA | 5.19 | 2.00 | 0.15 | NA | NA | NA | NA | NA | NA | NA |

#### Custom control

||
||
||

#### Remarks

| Title      | Remark                              |
|:-----------|:------------------------------------|
| Soil       | Adjusted theta_res and theta_sat    |
| Vegetation | Using B. sempervirens as understory |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-77-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-78-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-79-1.png)

### Evaluation results

#### Sensible heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAPUE | sperry | 1096 | -2.791182 | -78.85006 | 4.507768 | 127.3431 | 0.5371472 | -0.1304664 | 0.0071267 |
| FRAPUE | sureau | 1096 | -2.557034 | -72.23547 | 4.413460 | 124.6789 | 0.5094970 | -0.1116584 | 0.0278990 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-99-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-100-1.png)

#### Latent heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAPUE | sperry | 1096 | -0.3633037 | -11.41945 | 1.469753 | 46.19761 | 0.5751748 | 0.2848089 | 0.2296231 |
| FRAPUE | sureau | 1096 | -0.5567072 | -17.49855 | 1.494153 | 46.96456 | 0.6220580 | 0.2957500 | 0.2168336 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-106-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-107-1.png)

#### Gross primary productivity

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAPUE | granier | 1096 | -0.2338208 | -7.087560 | 1.1177308 | 33.88058 | 0.6984496 | 0.4152789 | 0.2893789 |
| FRAPUE | sperry | 1096 | 0.2654043 | 8.044916 | 0.8605155 | 26.08389 | 0.8144272 | 0.6286653 | 0.4529090 |
| FRAPUE | sureau | 1096 | 0.1025776 | 3.109324 | 0.8465526 | 25.66065 | 0.8175679 | 0.6499710 | 0.4617862 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-113-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-114-1.png)

#### Soil water content (SWC.2)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAPUE | granier | 1021 | 0.1203453 | 75.55050 | 0.1309547 | 82.21091 | -0.0636747 | -11.81451 | -2.414056 |
| FRAPUE | sperry | 1021 | 0.1369690 | 85.98656 | 0.1442537 | 90.55975 | 0.5555680 | -11.53127 | -2.760767 |
| FRAPUE | sureau | 1021 | 0.1409162 | 88.46456 | 0.1455166 | 91.35259 | 0.5536627 | -12.15947 | -2.793691 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-120-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-121-1.png)

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAPUE | T1_3094 | granier | 1096 | -0.0894729 | -26.083078 | 0.1349602 | 39.34352 | 0.7351244 | 0.3533474 | 0.2544205 |
| FRAPUE | T1_3094 | sperry | 1096 | 0.0289603 | 8.442482 | 0.1423538 | 41.49888 | 0.7835174 | 0.2250589 | 0.2135752 |
| FRAPUE | T1_3094 | sureau | 1096 | -0.0037179 | -1.083838 | 0.1473275 | 42.94879 | 0.8234513 | 0.1049354 | 0.1860986 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-127-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-127-2.png)

#### Leaf water potential

| Site | Cohort | WP | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAPUE | T1_3094 | Midday | sperry | 28 | 0.0412514 | 1.322066 | 0.4843666 | 15.52346 | 0.7698202 | 0.2434778 | 0.1886779 |
| FRAPUE | T1_3094 | Midday | sureau | 28 | 0.1192195 | 3.820865 | 0.8477280 | 27.16882 | 0.8117100 | -1.0690346 | -0.4199586 |
| FRAPUE | T1_3094 | Predawn | sperry | 28 | -0.3285895 | -22.464231 | 0.5174199 | 35.37374 | 0.8625442 | 0.6559535 | 0.4558528 |
| FRAPUE | T1_3094 | Predawn | sureau | 28 | -0.5678500 | -38.821422 | 0.7653019 | 52.32035 | 0.9062627 | 0.1020634 | 0.1951664 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-132-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-132-2.png)

## Hesse

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Hesse |
| Country | France |
| SAPFLUXNET code | FRA_HES_HE2_NON |
| SAPFLUXNET contributor (affiliation) | André Granier (INRAE) |
| FLUXNET/ICOS code | FR-Hes |
| FLUXNET/ICOS contributor (affiliation) | Matthias Cuntz (INRAE) |
| Latitude (º) | 48.6742 |
| Longitude (º) | 7.0647 |
| Elevation (m) | 300 |
| Slope (º) | 0 |
| Aspect (º) | 0 |
| Parent material |  |
| Soil texture | Silt loam |
| MAT (ºC) | 10 |
| MAP (mm) | 1003 |
| Forest stand | Naturally regenerated, managed beech forest |
| Stand LAI | 7 |
| Stand description DOI | 10.1051/forest:2008052 |
| Species simulated | Fagus sylvatica |
| Species parameter table | SpParamsFR |
| Simulation period | 2001-2003 |
| Evaluation period | 2001-2003 |

### Model inputs

#### Vegetation

| Species          |   DBH | Height |    N | Z50 |  Z95 | LAI | Cover |
|:-----------------|------:|-------:|-----:|----:|-----:|----:|------:|
| Fagus sylvatica  | 12.91 |   1300 | 3203 | 300 | 1200 |   7 |    NA |
| Herbaceous layer |    NA |     20 |   NA |  NA |   NA |  NA |     5 |

#### Soil

| widths | sand | clay |  om | rfc |   bd | VG_theta_sat |
|-------:|-----:|-----:|----:|----:|-----:|-------------:|
|    200 |    8 |   25 |   6 |   9 | 1.16 |         0.46 |
|    300 |    8 |   35 |   3 |  13 | 1.37 |         0.43 |
|    300 |    8 |   45 |   1 |  15 | 1.58 |         0.38 |
|    400 |    8 |   45 |   0 |  40 | 1.58 |         0.35 |
|   2100 |    8 |   45 |   0 |  90 | 1.58 |         0.30 |

#### Custom traits

| Species         |   Al2As |
|:----------------|--------:|
| Fagus sylvatica | 2076.12 |

#### Custom control

||
||
||

#### Remarks

| Title      | Remark                                      |
|:-----------|:--------------------------------------------|
| Soil       | VG_theta_sat modified                       |
| Vegetation | No woody understory but 5% herbaceous layer |
| Sapflow    | Scaling using species-level Huber value     |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-142-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-143-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-144-1.png)

### Evaluation results

#### Sensible heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | sperry | 1070 | -5.732929 | -390.4848 | 7.023230 | 478.3706 | 0.0349318 | -3.617777 | -1.615028 |
| FRAHES | sureau | 1070 | -5.464891 | -372.2281 | 6.764574 | 460.7529 | 0.0382209 | -3.281878 | -1.518720 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-164-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-165-1.png)

#### Latent heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | sperry | 1064 | 3.846183 | 162.6500 | 4.292906 | 181.5413 | 0.7310505 | -3.927479 | -0.8960482 |
| FRAHES | sureau | 1064 | 3.130479 | 132.3838 | 3.564854 | 150.7530 | 0.7275653 | -2.228866 | -0.5744893 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-171-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-172-1.png)

#### Soil water content (SWC.1)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | granier | 43 | -0.0733145 | -22.57736 | 0.0748747 | 23.05782 | 0.9241502 | -0.5958813 | -0.2922147 |
| FRAHES | sperry | 43 | -0.1085137 | -33.41701 | 0.1085137 | 33.41701 | 0.8478213 | -1.9657533 | -0.8727681 |
| FRAHES | sureau | 43 | -0.0942559 | -29.02628 | 0.0942559 | 29.02628 | 0.9008615 | -1.2546932 | -0.6267012 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-179-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-180-1.png)

#### Soil water content (SWC.2)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | granier | 43 | -0.0206988 | -6.040845 | 0.0286476 | 8.36065 | 0.9190748 | 0.7031703 | 0.4711572 |
| FRAHES | sperry | 43 | -0.0735400 | -21.462257 | 0.0736687 | 21.49982 | 0.8729621 | -0.9539070 | -0.3599452 |
| FRAHES | sureau | 43 | -0.0500454 | -14.605496 | 0.0501734 | 14.64284 | 0.9375376 | 0.1466529 | 0.0737847 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-185-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-186-1.png)

#### Soil water content (SWC.3)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | granier | 43 | 0.0064332 | 1.919332 | 0.0156938 | 4.682239 | 0.8820598 | 0.6820972 | 0.4470670 |
| FRAHES | sperry | 43 | -0.0640638 | -19.113426 | 0.0729081 | 21.752112 | 0.8163246 | -7.1806658 | -1.5687411 |
| FRAHES | sureau | 43 | -0.0364483 | -10.874355 | 0.0459324 | 13.703929 | 0.9495164 | -2.1692021 | -0.6183186 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-191-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-192-1.png)

#### Soil water content (SWC.4)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | granier | 43 | -0.0101924 | -3.145267 | 0.0252677 | 7.797342 | 0.7620111 | -4.427329 | -1.548342 |
| FRAHES | sperry | 43 | -0.0794609 | -24.520788 | 0.0896072 | 27.651843 | 0.7034423 | -82.242959 | -8.037228 |
| FRAHES | sureau | 43 | -0.0583930 | -18.019470 | 0.0691968 | 21.353391 | 0.8447336 | -50.418732 | -5.978756 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-197-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-198-1.png)

#### Soil water content (SWC.5)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | granier | 43 | 0.0019371 | 0.6547895 | 0.0029087 | 0.983199 | 0.3635613 | -0.4059024 | -0.2178813 |
| FRAHES | sperry | 43 | 0.0035808 | 1.2103636 | 0.0038715 | 1.308625 | 0.2942035 | -1.3574477 | -0.6209837 |
| FRAHES | sureau | 43 | 0.0032666 | 1.1041699 | 0.0037655 | 1.272809 | 0.0851456 | -1.2412673 | -0.5766196 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-203-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-204-1.png)

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FRAHES | T1_1509 | granier | 559 | -0.1881947 | -37.19877 | 0.2665649 | 52.68951 | 0.7774383 | 0.1586925 | 0.1789760 |
| FRAHES | T1_1509 | sperry | 559 | -0.0258111 | -5.10185 | 0.2449513 | 48.41734 | 0.6575855 | 0.3611909 | 0.2455463 |
| FRAHES | T1_1509 | sureau | 559 | -0.0885088 | -17.49474 | 0.2064577 | 40.80865 | 0.7527233 | 0.4956929 | 0.3641072 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-210-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-210-2.png)

## Font-Blanche

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Font-Blanche |
| Country | France |
| SAPFLUXNET code |  |
| SAPFLUXNET contributor (affiliation) |  |
| FLUXNET/ICOS code | FR-Fbn |
| FLUXNET/ICOS contributor (affiliation) | Nicolas Martin-StPaul (INRAE) |
| Latitude (º) | 43.24 |
| Longitude (º) | 5.68 |
| Elevation (m) | 420 |
| Slope (º) | 0 |
| Aspect (º) | 0 |
| Parent material | Cretaceous limestone |
| Soil texture | Clay loam |
| MAT (ºC) | 13.5 |
| MAP (mm) | 722 |
| Forest stand | Mixed forest with P. halepensis and Q. ilex |
| Stand LAI | 2 |
| Stand description DOI | 10.1016/j.agrformet.2021.108472 |
| Species simulated | Quercus ilex, Pinus halepensis, Phillyrea latifolia |
| Species parameter table | SpParamsFR |
| Simulation period | 2014-2018 |
| Evaluation period | 2014-2018 |

### Model inputs

#### Vegetation

| Species             |       DBH |    Height |    N | Z50 |  Z95 |       LAI | Cover |
|:--------------------|----------:|----------:|-----:|----:|-----:|----------:|------:|
| Phillyrea latifolia |  2.587859 |  323.0000 | 1248 | 200 | 1500 | 0.2238497 |    NA |
| Pinus halepensis    | 26.759914 | 1195.7667 |  256 | 200 |  800 | 1.0767397 |    NA |
| Quercus ilex        |  6.220031 |  495.5532 | 3104 | 300 | 2000 | 1.3994106 |    NA |
| Herbaceous layer    |        NA |   10.0000 |   NA |  NA |   NA |        NA |     5 |

#### Soil

| widths | clay | sand |  om |   bd | rfc |
|-------:|-----:|-----:|----:|-----:|----:|
|    300 |   39 |   26 |   6 | 1.45 |  50 |
|    700 |   39 |   26 |   3 | 1.45 |  65 |
|   1000 |   39 |   26 |   1 | 1.45 |  90 |
|   2500 |   39 |   26 |   1 | 1.45 |  95 |

#### Custom traits

| Species | GrowthForm | Hmax | Hmed | SLA | Kmax_stemxylem | LeafEPS | LeafPI0 | LeafAF | StemEPS | StemPI0 | StemAF | Al2As |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Phillyrea latifolia | Tree/Shrub | NA | NA | NA | NA | 12.38 | -2.13 | 0.5 | 12.38 | -2.13 | 0.4 | NA |
| Pinus halepensis | Tree | NA | NA | NA | 0.15 | 5.31 | -1.50 | 0.6 | 5.00 | -1.65 | 0.4 | 631.000 |
| Quercus ilex | Tree | 1240 | 450 | 4.55 | 0.40 | 15.00 | -2.50 | 0.4 | 15.00 | -2.50 | 0.4 | 1540.671 |

#### Custom control

||
||
||

#### Remarks

| Title      | Remark                        |
|:-----------|:------------------------------|
| Soil       | Equal to Puechabon            |
| Vegetation |                               |
| Weather    | Missing values for some dates |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-221-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-222-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-223-1.png)

### Evaluation results

#### Sensible heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FONBLA | sperry | 1004 | -3.027751 | -61.76625 | 4.401005 | 89.78070 | 0.6575276 | -0.0212091 | 0.0488328 |
| FONBLA | sureau | 1004 | -2.846327 | -58.06520 | 4.285984 | 87.43426 | 0.6398097 | 0.0134732 | 0.0736918 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-243-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-244-1.png)

#### Latent heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FONBLA | sperry | 1026 | -0.3336197 | -11.37850 | 1.412869 | 48.18760 | 0.4802245 | -0.0358942 | 0.0659241 |
| FONBLA | sureau | 1026 | -0.5300741 | -18.07882 | 1.752157 | 59.75943 | 0.3357015 | -0.3949125 | -0.1583861 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-250-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-251-1.png)

#### Soil water content (SWC)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FONBLA | granier | 1760 | -0.1477678 | -33.15614 | 0.1477992 | 33.16317 | 0.9106894 | -0.3352652 | -0.1563538 |
| FONBLA | sperry | 1760 | -0.1514660 | -33.98593 | 0.1514843 | 33.99005 | 0.9251928 | -0.4090696 | -0.1851859 |
| FONBLA | sureau | 1760 | -0.1407200 | -31.57474 | 0.1417401 | 31.80363 | 0.8816509 | -0.2881569 | -0.1089485 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-258-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-259-1.png)

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FONBLA | T2_2851 | granier | 300 | 0.1541951 | 74.971499 | 0.1731620 | 84.19343 | 0.5507077 | -3.0829734 | -0.7498912 |
| FONBLA | T2_2851 | sperry | 300 | 0.0312223 | 15.180671 | 0.1234621 | 60.02875 | 0.3457555 | -1.1520579 | -0.2476482 |
| FONBLA | T2_2851 | sureau | 300 | 0.0077756 | 3.780579 | 0.1413507 | 68.72638 | 0.2051767 | -1.5556976 | -0.4284214 |
| FONBLA | T3_3094 | granier | 309 | 0.0053793 | 1.858406 | 0.0659809 | 22.79459 | 0.8714204 | 0.7529461 | 0.5504859 |
| FONBLA | T3_3094 | sperry | 309 | 0.1250579 | 43.204064 | 0.1806557 | 62.41160 | 0.7473701 | -0.7185791 | -0.2307696 |
| FONBLA | T3_3094 | sureau | 309 | 0.0514648 | 17.779664 | 0.1204600 | 41.61562 | 0.7941999 | 0.0083920 | 0.1793313 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-265-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-265-2.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-265-3.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-265-4.png)

#### Leaf water potential

| Site | Cohort | WP | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| FONBLA | T2_2851 | Midday | sperry | 3 | 1.4902646 | 55.86165 | 1.4902646 | 55.86165 | 0.9247263 | -43.3036657 | -6.9677515 |
| FONBLA | T2_2851 | Midday | sureau | 3 | 1.8407196 | 68.99823 | 1.8407196 | 68.99823 | 0.7930693 | -65.7985144 | -8.8414709 |
| FONBLA | T2_2851 | Predawn | sperry | 3 | 1.6704950 | 85.88663 | 1.6704950 | 85.88663 | 0.9532199 | -14.4585393 | -3.6982672 |
| FONBLA | T2_2851 | Predawn | sureau | 3 | 1.6985604 | 87.32959 | 1.6985604 | 87.32959 | 0.9132948 | -15.0418468 | -3.7772013 |
| FONBLA | T3_3094 | Midday | sperry | 3 | -0.4733308 | -17.34518 | 0.4733308 | 17.34518 | 0.9916006 | -0.8989851 | -0.4622347 |
| FONBLA | T3_3094 | Midday | sureau | 3 | 1.0198951 | 37.37401 | 1.0198951 | 37.37401 | 0.9228515 | -8.6298463 | -2.1507056 |
| FONBLA | T3_3094 | Predawn | sperry | 3 | -0.7899985 | -52.04968 | 0.7899985 | 52.04968 | 1.0000000 | -1.7998101 | -0.7849338 |
| FONBLA | T3_3094 | Predawn | sureau | 3 | 0.4432163 | 29.20166 | 0.5490810 | 36.17664 | 0.9532997 | -0.4213155 | -0.2406014 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-270-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-270-2.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-270-3.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-270-4.png)

## Yatir

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Yatir |
| Country | Israel |
| SAPFLUXNET code | ISR_YAT_YAT |
| SAPFLUXNET contributor (affiliation) | Fyodor Tatarinov (Weizmann Institute of Science) |
| FLUXNET/ICOS code | IL-Yat |
| FLUXNET/ICOS contributor (affiliation) | Dan Yakir (Weizmann Institute of Science) |
| Latitude (º) | 31.3449993133544 |
| Longitude (º) | 35.0514984130859 |
| Elevation (m) | 650 |
| Slope (º) | 0 |
| Aspect (º) | 0 |
| Parent material | Chalk and limestone |
| Soil texture | Clay loam |
| MAT (ºC) | 17.9 |
| MAP (mm) | 294 |
| Forest stand | Pinus halepensis managed plantation |
| Stand LAI | 1.5 |
| Stand description DOI | 10.1111/nph.13597 |
| Species simulated | Pinus halepensis |
| Species parameter table | SpParamsES |
| Simulation period | 2014-2015 |
| Evaluation period | 2014-2015 |

### Model inputs

#### Vegetation

| Species          |  DBH | Height |   N | Z50 |  Z95 | LAI |
|:-----------------|-----:|-------:|----:|----:|-----:|----:|
| Pinus halepensis | 19.8 |   1020 | 300 | 150 | 2000 | 1.7 |

#### Soil

| widths | sand | clay |  om |   bd | rfc | VG_theta_sat | VG_theta_res |
|-------:|-----:|-----:|----:|-----:|----:|-------------:|-------------:|
|     50 |   31 |   30 |   3 | 1.54 |   5 |         0.30 |         0.05 |
|    100 |   31 |   30 |   2 | 1.54 |   5 |         0.30 |         0.05 |
|    100 |   31 |   40 |   2 | 1.54 |  10 |         0.30 |         0.08 |
|    100 |   31 |   42 |   1 | 1.54 |  20 |         0.30 |         0.09 |
|    150 |   31 |   42 |   1 | 1.54 |  20 |         0.33 |         0.11 |
|    500 |   31 |   42 |   1 | 1.54 |  30 |         0.33 |         0.11 |
|   3000 |   31 |   42 |   0 | 1.54 |  90 |         0.33 |         0.11 |

#### Custom traits

| Species          | Kmax_stemxylem |
|:-----------------|---------------:|
| Pinus halepensis |           0.15 |

#### Custom control

||
||
||

#### Remarks

| Title | Remark |
|:---|:---|
| Soil | 50-cm soil with rocky layers. Modification of theta_res and theta_sat |
| Vegetation | No understory considered |
| Sapflow | Scaling done using stand density and stand LAI |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-280-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-281-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-282-1.png)

### Evaluation results

#### Sensible heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| ISRYAT | sperry | 365 | -4.254605 | -50.99171 | 4.679861 | 56.08843 | 0.6891379 | -0.2930627 | -0.0894626 |
| ISRYAT | sureau | 365 | -4.511890 | -54.07529 | 4.916934 | 58.92976 | 0.6584529 | -0.4324849 | -0.1446527 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-302-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-303-1.png)

#### Latent heat turbulent flux

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| ISRYAT | sperry | 365 | -0.8788734 | -40.19103 | 1.261291 | 57.67903 | 0.1782012 | -0.8103869 | -0.3438670 |
| ISRYAT | sureau | 365 | -0.5375392 | -24.58176 | 1.106279 | 50.59034 | 0.2526532 | -0.4905917 | -0.1787073 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-309-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-310-1.png)

#### Gross primary productivity

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| ISRYAT | granier | 365 | 0.7852077 | 39.87074 | 0.9546434 | 48.47423 | 0.7986507 | 0.2714493 | 0.2705153 |
| ISRYAT | sperry | 365 | 0.3967600 | 20.14641 | 1.1316269 | 57.46097 | 0.5857537 | 0.2635628 | 0.1352745 |
| ISRYAT | sureau | 365 | 0.9155601 | 46.48968 | 1.3632933 | 69.22437 | 0.5841474 | -0.0101898 | -0.0417519 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-316-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-317-1.png)

#### Soil water content (SWC.3)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| ISRYAT | granier | 300 | 0.0654786 | 55.63602 | 0.0657311 | 55.85052 | 0.9232642 | -0.5728669 | -0.3761978 |
| ISRYAT | sperry | 300 | 0.0870181 | 73.93771 | 0.0872426 | 74.12843 | 0.8428786 | -1.7802831 | -0.8265788 |
| ISRYAT | sureau | 300 | 0.0697643 | 59.27742 | 0.0699810 | 59.46156 | 0.9092877 | -0.7521904 | -0.4651765 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-323-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-324-1.png)

#### Soil water content (SWC.6)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| ISRYAT | granier | 300 | -0.0111614 | -4.702687 | 0.0198749 | 8.374000 | 0.8550025 | 0.6392384 | 0.3642076 |
| ISRYAT | sperry | 300 | 0.0044639 | 1.880796 | 0.0206214 | 8.688499 | 0.7579224 | 0.5456027 | 0.3403295 |
| ISRYAT | sureau | 300 | -0.0109288 | -4.604691 | 0.0240689 | 10.141056 | 0.8098069 | 0.4656420 | 0.2300447 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-329-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-330-1.png)

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| ISRYAT | T1_391 | granier | 309 | -0.1293704 | -28.84138 | 0.1889870 | 42.13209 | 0.7138692 | 0.3538445 | 0.3064075 |
| ISRYAT | T1_391 | sperry | 309 | -0.2432924 | -54.23876 | 0.2513558 | 56.03639 | 0.4099058 | -0.4042978 | 0.0775103 |
| ISRYAT | T1_391 | sureau | 309 | -0.1433723 | -31.96292 | 0.2286875 | 50.98280 | 0.4347559 | -0.0224582 | 0.1607041 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-336-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-336-2.png)

## Mitra

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Mitra II |
| Country | Portugal |
| SAPFLUXNET code | PRT_MIT |
| SAPFLUXNET contributor (affiliation) | Teresa David (INIAV IP) |
| FLUXNET/ICOS code | PT-Mi1 |
| FLUXNET/ICOS contributor (affiliation) | Joao Santos Pereira |
| Latitude (º) | 38.54056 |
| Longitude (º) | -8.00028 |
| Elevation (m) | 235 |
| Slope (º) | 0 |
| Aspect (º) | 0 |
| Parent material | Granite |
| Soil texture | Sand |
| MAT (ºC) | 16.5 |
| MAP (mm) | 584 |
| Forest stand | Evergreen forest dominated by Quercus ilex subsp. rotundifolia |
| Stand LAI | 0.55 (trees) |
| Stand description DOI | 10.1093/treephys/27.6.793 |
| Species simulated | Quercus ilex |
| Species parameter table | SpParamsES |
| Simulation period | 2001-2003 |
| Evaluation period | 2001-2003 |

### Model inputs

#### Vegetation

| Species                |  DBH | Height |   N | Z50 |  Z95 |  LAI | Cover |
|:-----------------------|-----:|-------:|----:|----:|-----:|-----:|------:|
| Quercus ilex ssp. ilex | 38.9 |    750 |  30 | 529 | 2287 | 0.55 |    NA |
| Herbaceous layer       |   NA |     15 |  NA |  NA |   NA |   NA |   100 |

#### Soil

| widths |     clay | sand |   om |       bd |      rfc |
|-------:|---------:|-----:|-----:|---------:|---------:|
|    300 | 14.86667 | 58.4 | 2.92 | 1.463333 | 20.46667 |
|    700 | 15.05000 | 63.8 | 1.10 | 1.535000 | 21.65000 |
|   1000 | 14.70000 | 64.1 | 0.87 | 1.550000 | 80.00000 |
|   2000 | 14.70000 | 64.1 | 0.00 | 1.550000 | 90.00000 |

#### Custom traits

| Species                |    Al2As |
|:-----------------------|---------:|
| Quercus ilex ssp. ilex | 1540.671 |

#### Custom control

||
||
||

#### Remarks

| Title                | Remark                                  |
|:---------------------|:----------------------------------------|
| Soil                 | Taken from SoilGrids                    |
| Vegetation           | No understory but 100% herbaceous cover |
| Soil moisture data   | Not available                           |
| Eddy covariance data | Not enough quality for evaluation       |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-347-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-348-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-349-1.png)

### Evaluation results

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| MITRA | T1_431 | granier | 1060 | -0.6207926 | -59.95775 | 0.6332131 | 61.15734 | 0.8473664 | -1.1440275 | -0.6813127 |
| MITRA | T1_431 | sperry | 1060 | -0.1918802 | -18.53228 | 0.2968685 | 28.67233 | 0.8986766 | 0.4070701 | 0.2117521 |
| MITRA | T1_431 | sureau | 1060 | -0.2817111 | -27.20838 | 0.4357574 | 42.08657 | 0.8337063 | -0.1372899 | -0.1570268 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-373-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-373-2.png)

## Prades

### General information

| Attribute | Value |
|:---|:---|
| Plot name | Prades (Tillar valley) |
| Country | Spain |
| SAPFLUXNET code | ESP_TIL_MIX |
| SAPFLUXNET contributor (affiliation) | Rafael Poyatos (CREAF) |
| FLUXNET/ICOS code |  |
| FLUXNET/ICOS contributor (affiliation) |  |
| Latitude (º) | 41.33263 |
| Longitude (º) | 1.014429 |
| Elevation (m) | 1018 |
| Slope (º) | 35 |
| Aspect (º) | 8.53 |
| Parent material | Fractured schist |
| Soil texture | Clay loam |
| MAT (ºC) | 10.5 |
| MAP (mm) | 651.274727491089 |
| Forest stand | Mixed forest with P. sylvestris (overstory) Q. ilex (midstory) |
| Stand LAI | 3.27 |
| Stand description DOI | 10.1111/nph.12278 |
| Species simulated | Quercus ilex, Pinus sylvestris |
| Species parameter table | SpParamsES |
| Simulation period | 2010-2013 |
| Evaluation period | 2010-2013 |

### Model inputs

#### Vegetation

| Species                |  DBH | Height |    N | Z50 |  Z95 |  LAI | Cover |
|:-----------------------|-----:|-------:|-----:|----:|-----:|-----:|------:|
| Pinus sylvestris       | 27.7 |   1424 |  257 | 300 | 1200 | 0.58 |    NA |
| Quercus ilex ssp. ilex |  8.4 |    500 | 2913 | 529 | 2287 | 2.69 |    NA |
| Herbaceous layer       |   NA |     20 |   NA |  NA |   NA |   NA |    10 |

#### Soil

| widths | clay | sand |  om |  bd | rfc |
|-------:|-----:|-----:|----:|----:|----:|
|    300 |   21 |   47 |   4 | 1.5 |  45 |
|    700 |   19 |   48 |   4 | 1.5 |  70 |
|   1000 |   19 |   48 |   4 | 1.5 |  85 |
|   2500 |   19 |   48 |   4 | 1.5 |  90 |

#### Custom traits

| Species                |     Al2As |
|:-----------------------|----------:|
| Pinus sylvestris       |  594.5372 |
| Quercus ilex spp. ilex | 1387.0312 |

#### Custom control

||
||
||

#### Remarks

| Title      | Remark                                      |
|:-----------|:--------------------------------------------|
| Soil       | Additional rocky layer considered           |
| Vegetation | Understory not considered                   |
| Sapflow    | No scaling required (already per leaf area) |

### Macroclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-384-1.png)

### Microclimate

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-385-1.png)

### Runoff & deep drainage

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-386-1.png)

### Evaluation results

#### Soil water content (SWC)

| Site | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| PRADES | granier | 1219 | 0.0197937 | 10.388462 | 0.0300629 | 15.77815 | 0.9307095 | 0.7618726 | 0.4967886 |
| PRADES | sperry | 1219 | -0.0103288 | -5.420946 | 0.0250003 | 13.12108 | 0.9099812 | 0.8070553 | 0.5815304 |
| PRADES | sureau | 1219 | 0.0042544 | 2.232875 | 0.0224052 | 11.75909 | 0.9199922 | 0.8424277 | 0.6249682 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-409-1.png)

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-410-1.png)

#### Transpiration per leaf area

| Site | Cohort | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| PRADES | T1_396 | granier | 1157 | -0.0006283 | -0.2392618 | 0.1282901 | 48.85597 | 0.7290643 | 0.4555556 | 0.3457632 |
| PRADES | T1_396 | sperry | 1157 | 0.0213492 | 8.1302907 | 0.1404282 | 53.47846 | 0.7295948 | 0.4790616 | 0.2838629 |
| PRADES | T1_396 | sureau | 1157 | 0.0348184 | 13.2596715 | 0.1363978 | 51.94356 | 0.7650504 | 0.3498242 | 0.3044169 |
| PRADES | T2_431 | granier | 908 | 0.0711907 | 43.0242248 | 0.0924315 | 55.86115 | 0.8183738 | -0.0013280 | 0.0879218 |
| PRADES | T2_431 | sperry | 908 | 0.1554434 | 93.9425385 | 0.2264016 | 136.82629 | 0.7037619 | -6.6352568 | -1.2340444 |
| PRADES | T2_431 | sureau | 908 | 0.1260171 | 76.1587151 | 0.1589423 | 96.05709 | 0.7481035 | -2.5896668 | -0.5683814 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-416-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-416-2.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-416-3.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-416-4.png)

#### Leaf water potential

| Site | Cohort | WP | Mode | n | Bias | Bias.rel | MAE | MAE.rel | r | NSE | NSE.abs |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| PRADES | T1_396 | Midday | sperry | 13 | 0.6068000 | 35.405302 | 0.6068000 | 35.40530 | 0.9340058 | -2.7778535 | -1.6108653 |
| PRADES | T1_396 | Midday | sureau | 13 | 0.0790109 | 4.610095 | 0.3950797 | 23.05194 | 0.9060737 | -1.2890515 | -0.6999008 |
| PRADES | T1_396 | Predawn | sperry | 13 | 0.4800099 | 40.127141 | 0.4800099 | 40.12714 | 0.9577229 | -0.3207430 | -0.3558209 |
| PRADES | T1_396 | Predawn | sureau | 13 | -0.1758831 | -14.703205 | 0.4903177 | 40.98883 | 0.9342564 | -0.4560361 | -0.3849359 |
| PRADES | T2_431 | Midday | sperry | 9 | -1.3108461 | -45.531800 | 1.7478669 | 60.71157 | 0.7199570 | -2.9471320 | -1.0547685 |
| PRADES | T2_431 | Midday | sureau | 9 | 0.8629472 | 29.974181 | 1.1853819 | 41.17384 | 0.9463863 | -0.4116881 | -0.3935188 |
| PRADES | T2_431 | Predawn | sperry | 9 | -1.5566010 | -73.684563 | 1.9838829 | 93.91074 | 0.7581399 | -3.3405642 | -1.1821317 |
| PRADES | T2_431 | Predawn | sureau | 9 | 0.3103323 | 14.690150 | 0.9683908 | 45.84055 | 0.9426924 | 0.2519774 | -0.0651618 |

![](StandLevelEvaluation_files/figure-html/unnamed-chunk-421-1.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-421-2.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-421-3.png)![](StandLevelEvaluation_files/figure-html/unnamed-chunk-421-4.png)
