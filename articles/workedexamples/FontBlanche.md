# Soil and plant water balances at Font-Blanche

## Introduction

### About this vignette

This document describes how to run the water balance model on a forest
plot at Font-Blanche (France), using the R function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)
included in package `medfate`. The document indicates how to prepare the
model inputs, use the model simulation function, evaluate the
predictions against available observations and inspect the outputs.

### About the Font-Blanche research forest

The Font-Blanche research forest, located in southeastern France
(43º14′27″ N 5°40′45″ E, 420 m elevation), is composed of a top strata
of *Pinus halepensis* (Aleppo pine) reaching about 12 m, a lower strata
of *Quercus ilex* (holm oak), reaching about 6 m, and an understorey
strata dominated by *Quercus coccifera* but including other species such
as *Phillyrea latifolia*. It is spatially heterogeneous: not all trees
in each strata are contiguous, so trees from the lower stratas are
partially exposed to direct light. The forest grows on rocky and shallow
soils that have a low retention capacity and are of Jurassic limestone
origin. The climate is Mediterranean, with a water stress period in
summer, cold or mild winters and most precipitation occurring between
September and May. The experimental site, which is dedicated to study
forest carbon and water cycles, has an enclosed area of 80×80 m (Simioni
et al. 2013) but our specific plot is a quadrat of dimensions 25x25 m.

## Model inputs

Any forest water balance model needs information on **climate**,
**vegetation** and **soils** of the forest stand to be simulated.
Moreover, since the soil water balance in `medfate` differentiates
between species, **species-specific parameters** are also needed. Since
FontBlanche is one of the sites used for evaluating the model, and much
of the data can be found in Moreno et al. (2021). We can use a data list
`fb` with all the necessary inputs:

``` r

fb <- readRDS(paste0("~/mcaceres_work/model_development/medfate_evaluation/StandLevelEvaluation/data/input/FONBLA/FONBLA_", as.character(packageVersion("medfate")), ".rds"))
```

### Soil

We require information on the physical attributes of soil in
Font-Blanche, namely *soil depth*, *texture*, *bulk density* and *rock
fragment content*. Soil information needs to be entered as a
`data frame` with soil layers in rows and physical attributes in
columns. The model accepts one to five soil layers with arbitrary
widths. Because soil properties vary strongly at fine spatial scales,
ideally soil physical attributes should be measured on samples taken at
the forest stand to be simulated. For those users lacking such data,
soil properties modelled at larger scales are available via
soilgrids.org (see function `soilgridsParams()`). In our case soil
physical attributes are already defined in the data bundled for
FontBlanche:

``` r

spar <- fb$soilData
print(spar)
```

    ##   widths clay sand om   bd rfc
    ## 1    300   39   26  6 1.45  50
    ## 2    700   39   26  3 1.45  65
    ## 3   1000   39   26  1 1.45  90
    ## 4   2500   39   26  1 1.45  95

The soil input for function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) is
actually an object of class `soil` that is created using a function with
the same name:

``` r

fb_soil <- soil(spar)
```

The [`print()`](https://rdrr.io/r/base/print.html) function for objects
`soil` provides a lot of information on soil physical properties and
water capacity:

``` r

print(fb_soil)
```

    ##   widths sand clay      usda om nitrogen ph   bd rfc   macro     Ksat VG_alpha
    ## 1    300   26   39 Clay loam  6       NA NA 1.45  50 0.07387 7232.425 44.14586
    ## 2    700   26   39 Clay loam  3       NA NA 1.45  65 0.07387 3481.917 61.34088
    ## 3   1000   26   39 Clay loam  1       NA NA 1.45  90 0.07387 1879.187 76.38182
    ## 4   2500   26   39 Clay loam  1       NA NA 1.45  95 0.07387 1879.187 76.38182
    ##       VG_n VG_theta_res VG_theta_sat W Temp
    ## 1 1.254346        0.041    0.4388377 1   NA
    ## 2 1.273896        0.041    0.4388377 1   NA
    ## 3 1.287757        0.041    0.4388377 1   NA
    ## 4 1.287757        0.041    0.4388377 1   NA

The soil object is also used to store the moisture degree of each soil
layer. In particular, `W` contains the state variable that represents
moisture content - the proportion of moisture **relative to field
capacity** - which is by default initialized to 1 for each layer:

``` r

fb_soil$W
```

    ## [1] 1 1 1 1

### Species parameters

Simulation models in `medfate` require a data frame with species
parameter values. The package provides a default data set of parameter
values for a number of Mediterranean species occurring in Spain (rows),
resulting from bibliographic search, fit to empirical data or
expert-based guesses:

``` r

data("SpParamsMED")
```

However, sometimes one may wish to override species defaults with custom
values. In the case of FontBlanche there is a table of preferred
parameters:

``` r

fb$customParams
```

    ##               Species GrowthForm Hmax Hmed  SLA Kmax_stemxylem LeafEPS LeafPI0
    ## 1 Phillyrea latifolia Tree/Shrub   NA   NA   NA             NA   12.38   -2.13
    ## 2    Pinus halepensis       Tree   NA   NA   NA           0.15    5.31   -1.50
    ## 3        Quercus ilex       Tree 1240  450 4.55           0.40   15.00   -2.50
    ##   LeafAF StemEPS StemPI0 StemAF    Al2As
    ## 1    0.5   12.38   -2.13    0.4       NA
    ## 2    0.6    5.00   -1.65    0.4  631.000
    ## 3    0.4   15.00   -2.50    0.4 1540.671

We can use function
[`modifySpParams()`](https://emf-creaf.github.io/medfate/reference/modifyParams.md)
to replace the values of parameters for the desired traits, leaving the
rest unaltered:

``` r

SpParamsFB <- modifySpParams(traits4models::SpParamsFR, fb$customParams)
SpParamsFB
```

    ##                     Name SpIndex        AcceptedName             Species
    ## 2791 Phillyrea latifolia    2790 Phillyrea latifolia Phillyrea latifolia
    ## 2852    Pinus halepensis    2851    Pinus halepensis    Pinus halepensis
    ## 3094        Quercus ilex    3094        Quercus ilex        Quercus ilex
    ##          Genus   Family    Order      Group GrowthForm     LifeForm LeafShape
    ## 2791 Phillyrea Oleaceae Lamiales Angiosperm Tree/Shrub Phanerophyte     Broad
    ## 2852     Pinus Pinaceae  Pinales Gymnosperm       Tree Phanerophyte    Needle
    ## 3094   Quercus Fagaceae  Fagales Angiosperm       Tree Phanerophyte     Broad
    ##      LeafSize      PhenologyType SenescencePeriod GrowthPeriod
    ## 2791   Medium oneflush-evergreen               NA           NA
    ## 2852    Small oneflush-evergreen               NA           NA
    ## 3094   Medium oneflush-evergreen               NA           NA
    ##      GrowthDeterminacy DispersalType Hmed      Hmax Dmax Z50       Z95 fHDmin
    ## 2791                NA    vertebrate 1500  850.7389   NA  NA  714.6226     NA
    ## 2852                NA          wind 2000 2200.0000   NA  NA 7500.0000     NA
    ## 3094                NA    vertebrate  450 1240.0000  200  NA 7000.0000     NA
    ##      fHDmax       a_ash    b_ash     a_bsh     b_bsh    a_btsh    b_btsh cr
    ## 2791     NA 0.008047873 2.865021 0.2502494 0.7300031 0.3105815 0.7509837 NA
    ## 2852     NA          NA       NA        NA        NA        NA        NA NA
    ## 3094     NA 1.857486249 1.885548 0.5238830 0.7337293 0.7327147 0.7375770 NA
    ##      BTsh      a_fbt    b_fbt       c_fbt a_cr b_1cr b_2cr b_3cr c_1cr c_2cr
    ## 2791   NA         NA       NA          NA   NA    NA    NA    NA    NA    NA
    ## 2852   NA 0.07607828 1.462411 -0.02280106   NA    NA    NA    NA    NA    NA
    ## 3094   NA 0.07848713 1.497670 -0.00309341   NA    NA    NA    NA    NA    NA
    ##           a_cw  b_cw      a_bt      b_bt LeafDuration BudFormationDays t0gdd
    ## 2791        NA    NA        NA        NA     2.500000               NA    NA
    ## 2852 0.6415296 0.731 0.5535741 1.1848613     2.083333               NA    NA
    ## 3094        NA    NA 0.5622245 0.9626839     2.000000               NA    NA
    ##      Sgdd Tbgdd Ugdd Ssen Phsen Tbsen xsen ysen Fsen LeafPLCCrit BudPLCCrit
    ## 2791   NA    NA   NA   NA    NA    NA   NA   NA   NA          NA         NA
    ## 2852   NA    NA   NA   NA    NA    NA   NA   NA   NA          NA         NA
    ## 3094   NA    NA   NA   NA    NA    NA   NA   NA   NA          NA         NA
    ##      LeafTSCrit     SLA LeafDensity WoodDensity FineRootDensity conduit2sapwood
    ## 2791         NA 5.40000     0.56000        0.70              NA              NA
    ## 2852         NA 4.99002     0.28812        0.60              NA              NA
    ## 3094         NA 4.55000     0.66500        0.89              NA              NA
    ##          r635   pDead    Al2As Ar2Al LeafWidth      SRL RLD   maxFMC   minFMC
    ## 2791 1.917579      NA 1698.950    NA      0.40 902.1171  NA 106.2825 41.20000
    ## 2852 1.964226 0.00050  631.000    NA      0.10       NA  NA 122.1644 53.74550
    ## 3094 1.805872 0.00026 1540.671    NA      1.63 735.7025  NA 109.2304 58.66087
    ##       Ptlp LeafPI0 LeafEPS LeafAF StemPI0 StemEPS StemAF  SAV HeatContent
    ## 2791    NA   -2.13   12.38    0.5   -2.13   12.38    0.4   NA    17146.03
    ## 2852 -2.20   -1.50    5.31    0.6   -1.65    5.00    0.4 6050    22150.00
    ## 3094 -3.09   -2.50   15.00    0.4   -2.50   15.00    0.4 4050    19300.00
    ##      LeafLigninPercent WoodLigninPercent FineRootLigninPercent LeafAngle
    ## 2791                NA                NA                    NA  35.14508
    ## 2852                NA                NA                    NA        NA
    ## 3094                NA                NA                    NA  36.00819
    ##      LeafAngleSD ClumpingIndex gammaSWR alphaSWR kPAR  g Tmax_LAI Tmax_LAIsq
    ## 2791    18.87379            NA       NA       NA   NA NA       NA         NA
    ## 2852          NA            NA       NA       NA   NA NA       NA         NA
    ## 3094    20.15953            NA       NA       NA   NA NA       NA         NA
    ##      Psi_Extract Exp_Extract WUE WUE_par WUE_co2 WUE_vpd       Gswmin
    ## 2791          NA          NA  NA      NA      NA      NA 0.0039671810
    ## 2852          NA          NA  NA      NA      NA      NA 0.0006655459
    ## 3094          NA          NA  NA      NA      NA      NA 0.0028095533
    ##          Gswmax Gsw_Toptim_Jarvis Gsw_Tsens_Jarvis Gsw_AC_slope_Baldocchi
    ## 2791 0.45220000                NA               NA                     NA
    ## 2852 0.04554533                NA               NA                     NA
    ## 3094 0.21575000                NA               NA                     NA
    ##      Gsw_P50_Baldocchi Gsw_slope_Baldocchi VCleaf_kmax VCleaf_P12 VCleaf_P50
    ## 2791                NA                  NA          NA         NA         NA
    ## 2852                NA                  NA          NA         NA         NA
    ## 3094                NA                  NA    9.276068         NA       -3.5
    ##      VCleaf_P88 VCleaf_slope VCleafapo_P12 VCleafapo_P50 VCleafapo_P88
    ## 2791         NA           NA            NA            NA            NA
    ## 2852         NA           NA            NA            NA            NA
    ## 3094         NA           NA            NA            NA            NA
    ##      VCleafapo_slope Kmax_stemxylem VCstem_P12 VCstem_P50 VCstem_P88
    ## 2791              NA      0.4083769   -3.06267      -6.55  -12.17000
    ## 2852              NA      0.1500000   -4.50000      -5.14   -6.24103
    ## 3094              NA      0.4000000   -4.30000      -6.88   -7.90000
    ##      VCstem_slope Kmax_rootxylem VCroot_P12 VCroot_P50 VCroot_P88 VCroot_slope
    ## 2791     8.344927       1.889495   -3.12248      -5.30   -7.47752     17.45105
    ## 2852    43.652321       0.890000   -0.51103      -0.88   -1.24897    102.98940
    ## 3094    21.111111       0.470000   -0.43456      -2.39   -7.03000     11.52311
    ##       Vmax298  Jmax298   Nleaf Nsapwood Nfineroot  WoodC RERleaf RERsapwood
    ## 2791       NA       NA 15.7000     2.53        NA     NA      NA         NA
    ## 2852       NA       NA 11.7940       NA  12.90000 0.4981      NA         NA
    ## 3094 39.44837 93.30728 13.9021     5.63   2.45857 0.4751      NA         NA
    ##      RERfineroot CCleaf CCsapwood CCfineroot RGRleafmax RGRsapwoodmax
    ## 2791          NA   1.63        NA         NA         NA            NA
    ## 2852          NA     NA        NA         NA         NA            NA
    ## 3094          NA   1.43        NA         NA         NA            NA
    ##      RGRcambiummax RGRfinerootmax RGRbud SRsapwood SRfineroot RSSG
    ## 2791            NA             NA     NA        NA         NA   NA
    ## 2852            NA             NA     NA        NA         NA 0.25
    ## 3094            NA             NA     NA        NA         NA 0.25
    ##      MortalityBaselineRate SurvivalModelStep SurvivalB0 SurvivalB1
    ## 2791                    NA                NA         NA         NA
    ## 2852                    NA                NA         NA         NA
    ## 3094                    NA                NA         NA         NA
    ##      SeedProductionHeight SeedProductionDiameter  SeedMass SeedLongevity
    ## 2791                   NA                     NA   31.5244            NA
    ## 2852                   NA                     NA   19.6100            10
    ## 3094                   NA               10.64702 3225.8100            NA
    ##      DispersalDistance DispersalShape ProbRecr MinTempRecr MinMoistureRecr
    ## 2791                NA             NA       NA          NA              NA
    ## 2852                NA             NA       NA          NA              NA
    ## 3094                NA             NA       NA          NA              NA
    ##      MinFPARRecr RecrAge RecrTreeDBH RecrTreeHeight RecrShrubHeight
    ## 2791          NA      NA          NA             NA              NA
    ## 2852          NA      NA          NA             NA              NA
    ## 3094          NA      NA          NA             NA              NA
    ##      RecrTreeDensity RecrShrubCover RespFire RespDist RespClip
    ## 2791              NA             NA       NA       NA       NA
    ## 2852              NA             NA       NA       NA       NA
    ## 3094              NA             NA       NA       NA       NA
    ##      IngrowthTreeDensity IngrowthTreeDBH
    ## 2791                  NA              NA
    ## 2852                  NA              NA
    ## 3094                  NA              NA

Note that the function returns a subset of rows for the species
mentioned in `customParams`. Not all parameters are needed for the soil
water balance model. The user can find parameter definitions in the help
page of this data set. However, to fully understand the role of
parameters in the model, the user should read the details of model
design and formulation (<http://emf-creaf.github.io/medfate>).

### Vegetation

Models included in `medfate` were primarily designed to be ran on
**forest inventory plots**. In this kind of data, the vegetation of a
sampled area is described in terms of woody plants (trees and shrubs)
along with their size and species identity. Forest plots in `medfate`
are assumed to be in a format that follows closely the Spanish forest
inventory. Each forest plot is represented in an object of class
`forest`, a list that contains several elements. Among them, the most
important items are two data frames, `treeData` (for trees) and
`shrubData` for shrubs:

``` r

fb_forest <- emptyforest()
fb_forest
```

    ## $treeData
    ## [1] Species DBH     Height  N       Z50     Z95    
    ## <0 rows> (or 0-length row.names)
    ## 
    ## $shrubData
    ## [1] Species Height  Cover   Z50     Z95    
    ## <0 rows> (or 0-length row.names)
    ## 
    ## attr(,"class")
    ## [1] "forest" "list"

Trees are expected to be primarily described in terms of species,
diameter (DBH) and height, whereas shrubs are described in terms of
species, percent cover and mean height. In our case, we will for
simplicity avoid shrubs and concentrate on the main three tree species
in the Font-Blanche forest plot: *Phillyrea latifolia* (code 142),
*Pinus halepensis* (Alepo pine, code 148), and *Quercus ilex* (holm oak;
code 168). In order to run the model, one has to prepare a data table
like this one, already prepared for Font-Blanche:

``` r

fb$treeData
```

    ##               Species       DBH    Height    N Z50  Z95       LAI
    ## 1 Phillyrea latifolia  2.587859  323.0000 1248 200 1500 0.2238497
    ## 2    Pinus halepensis 26.759914 1195.7667  256 200  800 1.0767397
    ## 3        Quercus ilex  6.220031  495.5532 3104 300 2000 1.3994106

Trees have been grouped by species, so DBH and height values are means
(in cm), and `N` indicates the number of trees in each category. Package
`medfate` allows separating trees by size, but for simplicity we do not
distinguish here between tree sizes within each species. Columns `Z50`
and `Z95` indicate the depths (in mm) corresponding to cumulative 50%
and 95% of fine roots, respectively.

In order to use this data, we need to replace the part corresponding to
trees into the forest object that we created before:

``` r

fb_forest$treeData <- fb$treeData
fb_forest
```

    ## $treeData
    ##               Species       DBH    Height    N Z50  Z95       LAI
    ## 1 Phillyrea latifolia  2.587859  323.0000 1248 200 1500 0.2238497
    ## 2    Pinus halepensis 26.759914 1195.7667  256 200  800 1.0767397
    ## 3        Quercus ilex  6.220031  495.5532 3104 300 2000 1.3994106
    ## 
    ## $shrubData
    ## [1] Species Height  Cover   Z50     Z95    
    ## <0 rows> (or 0-length row.names)
    ## 
    ## attr(,"class")
    ## [1] "forest" "list"

Because the forest plot format is rather specific, `medfate` also allows
starting in an alternative way using two data frames, one with
**aboveground** information (i.e. the leave area and size of plants) and
the other with **belowground** information (i.e. root distribution). The
aboveground data frame does not distinguish between trees and shrubs. It
includes, for each plant cohort to be considered in rows, its *species
identity*, *height*, *leaf area index* (LAI) and *crown ratio*. While
users can build their input data themselves, we use internal function
[`forest2aboveground()`](https://emf-creaf.github.io/medfate/reference/forest2aboveground.md)
on the object `fb_forest` to show how should the data look like:

``` r

fb_above <- forest2aboveground(fb_forest, SpParamsFB)
fb_above
```

    ##           SP    N       DBH DBH_stump N_resprouts Cover         H        CR
    ## T1_2790 2790 1248  2.587859        NA          NA    NA  323.0000 0.5510653
    ## T2_2851 2851  256 26.759914        NA          NA    NA 1195.7667 0.6001765
    ## T3_3094 3094 3104  6.220031        NA          NA    NA  495.5532 0.6059123
    ##          LAI_live LAI_expanded LAI_dead LAI_nocomp LAI_mistletoe Age ObsID
    ## T1_2790 0.2238497    0.2238497        0  0.2238497             0  NA  <NA>
    ## T2_2851 1.0767397    1.0767397        0  1.0767397             0  NA  <NA>
    ## T3_3094 1.3994106    1.3994106        0  1.3994106             0  NA  <NA>

Note that the call to
[`forest2aboveground()`](https://emf-creaf.github.io/medfate/reference/forest2aboveground.md)
included species parameters, because species-specific parameter values
are needed to calculate leaf area from tree diameters or shrub cover
using allometric relationships. Columns `N`, `DBH` and `Cover` are
required for simulating growth, but not for soil water balance, which
only requires columns `SP`, `H` (in cm), `CR` (i.e. the crown ratio),
`LAI_live`, `LAI_expanded` and `LAI_dead`. Here plant cohorts are given
unique codes that tell us whether they correspond to trees or shrubs. In
practice, the user only needs to worry to calculate the values for
`LAI_live`. `LAI_live` and `LAI_expanded` can contain the same LAI
values, and `LAI_dead` is normally zero.

We see that at Font-Blanche holm oaks (code 68) represent most of the
total leaf area. On the other hand, pines are taller than oaks.
`medfate` assumes that leaf distribution follows a truncated normal
curve between the crown base height and the total height. This can be
easily inspected using function
[`vprofile_leafAreaDensity()`](https://emf-creaf.github.io/medfate/reference/vprofile_leafAreaDensity.md):

``` r

vprofile_leafAreaDensity(fb_forest, SpParamsFB, byCohorts = T, bySpecies = T)
```

![](FontBlanche_files/figure-html/unnamed-chunk-12-1.png)

Regarding **belowground** information, the usuer should supply a matrix
describing for each plant cohort, the proportion of fine roots in each
soil layer. As before, we use internal function
[`forest2belowground()`](https://emf-creaf.github.io/medfate/reference/forest2aboveground.md)
on the object `fb_forest` to show how should the data look like:

``` r

fb_below <- forest2belowground(fb_forest, fb_soil, SpParamsFB)
fb_below
```

    ##                 1         2          3           4
    ## T1_2790 0.6505881 0.2719302 0.05418875 0.023292883
    ## T2_2851 0.7035917 0.2658370 0.02440189 0.006169504
    ## T3_3094 0.5075225 0.3714797 0.08507611 0.035921747

In our case, these proportions were implicitly specified in parameters
`Z50` and `Z95`. In fact, these values describe a continuous
distribution of fine roots along depth, which can be displayed using
function
[`vprofile_rootDistribution()`](https://emf-creaf.github.io/medfate/reference/vprofile_leafAreaDensity.md):

``` r

vprofile_rootDistribution(fb_forest, SpParamsFB, bySpecies = T)
```

![](FontBlanche_files/figure-html/unnamed-chunk-14-1.png)

Note that in Font-Blanche we set that the root system of Aleppo pines
(*Pinus halepensis*) would be more superficial than that of the other
two species. Moreover, holm oak trees are the ones who extend their
roots down to deepest soil layers.

### Meteorology

Water balance simulations of function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)
require **daily weather** inputs. The weather variables that are
required depend on the complexity of the soil water balance model we are
using. In the simplest case, only **mean temperature**,
**precipitation** and **potential evapo-transpiration (PET)** is
required, but the more complex simulation model also requires radiation,
wind speed, min/max temparature and relative humitidy. Here we already
have a data frame with the daily meteorology measured at Font-Blanche
for year 2014:

``` r

fb_meteo <- fb$meteoData
head(fb_meteo)
```

    ##        dates MeanTemperature MinTemperature MaxTemperature MeanRelativeHumidity
    ## 1 2014-01-01        7.661856       5.988889       8.960000             87.78224
    ## 2 2014-01-02        9.525431       7.958333      11.550000             96.40669
    ## 3 2014-01-03        9.482417       8.176111      11.762220             93.05705
    ## 4 2014-01-04       10.016813       6.313000      11.010000             96.31667
    ## 5 2014-01-05        6.619919       4.766000       9.060555             57.77938
    ## 6 2014-01-06        8.923008       6.793889      12.329440             64.40477
    ##   MinRelativeHumidity MaxRelativeHumidity WindSpeed Precipitation Radiation
    ## 1            80.37265            98.48404  2.317495      0.000000 1.5050178
    ## 2            84.22588           100.00000  2.407691      0.000000 2.6173102
    ## 3            79.93501           100.00000  1.950114      0.000000 3.9089762
    ## 4            90.14023           100.00000  3.596797      2.590674 0.4753025
    ## 5            48.92043            65.71329  7.310334      0.000000 8.6224570
    ## 6            51.31975            74.46718  2.301697      0.000000 6.7835715

Simulation models in `medfate` have been designed to work along with
data generated from package `meteoland` (De Cáceres et al. 2018), which
specifies conventions for variable names and units. The user is strongly
recommended to resort to this package to obtain suitable weather input
for soil water balance simulations (see
<http://emf-creaf.github.io/meteoland>).

### Simulation control

Apart from data inputs, the behavior of simulation models can be
controlled using a set of **global parameters**. The default global
parameter values are obtained using function
[`defaultControl()`](https://emf-creaf.github.io/medfate/reference/defaultControl.md):

``` r

fb_control <- defaultControl(transpirationMode = "Sureau")
fb_control$subdailyResults <- TRUE
```

Where the following changes are set to control parameters:

1.  Transpiration is set `transpirationMode = "Sureau"`, which implies a
    greater complexity of plant hydraulics and energy balance
    calculations.
2.  Subdaily results generated by the model are kept.

### Water balance input object

A last step is needed before calling simulation functions. It consists
in the compilation of all aboveground and belowground parameters and the
specification of additional parameter values for each plant cohort, such
as their light extinction coefficient or their response to drought. If
one has a `forest` object, the `spwbInput` object can be generated in
directly from it, avoiding the need to explicitly build `fb_above` and
`fb_below` data frames:

``` r

fb_x <- spwbInput(fb_forest, fb_soil, SpParamsFB, fb_control)
```

Different species parameter variables will be drawn from `SpParamsMED`
depending on the value of `transpirationMode`. For the simple water
balance model, relatively few parameters are needed. All the input
information for forest data and species parameter values can be
inspected by printing the input object.

Finally, note that one can play with plant-specific parameters for soil
water balance (instead of using species-level values) by using function
[`modifyCohortParams()`](https://emf-creaf.github.io/medfate/reference/modifyParams.md).

## Running the model

Function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)
requires two main objects as input:

- A `spwbInput` object with forest and soil parameters (`fb_x` in our
  case).
- A data frame with daily meteorology for the study period (`fb_meteo`
  in our case).

Now we are ready to call function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md):

``` r

fb_SWB <- spwb(fb_x, fb_meteo, elevation = 420, latitude = 43.24083)
```

    ## Initial plant water content (mm): 35.1976
    ## Initial soil water content (mm): 213.886
    ## Initial snowpack content (mm): 0
    ## Performing daily simulations
    ## 
    ##  [Year 2014]:............
    ##  [Year 2015]:............
    ##  [Year 2016]:............
    ##  [Year 2017]:............
    ##  [Year 2018]:............
    ## 
    ## Final plant water content (mm): 34.4694
    ## Final soil water content (mm): 249.827
    ## Final snowpack content (mm): 0
    ## Change in plant water content (mm): -0.728272
    ## Plant water balance result (mm): -7.82448
    ## Change in soil water content (mm): 35.9415
    ## Soil water balance result (mm): 35.9415
    ## Change in snowpack water content (mm): 0
    ## Snowpack water balance result (mm): 0
    ## Water balance components:
    ##   Precipitation (mm) 3638 Rain (mm) 3638 Snow (mm) 1
    ##   Interception (mm) 584 Net rainfall (mm) 3054 Runon (mm) 0
    ##   Infiltration (mm) 2724 Infiltration excess (mm) 330 Saturation excess (mm) 401 Capillarity rise (mm) 0
    ##   Soil evaporation (mm) 129  Herbaceous transpiration (mm) 0  Woody plant transpiration (mm) 1245  Mistletoe transpiration (mm) 0
    ##   Plant extraction from soil (mm) 1237  Plant water balance (mm) -8 Hydraulic redistribution (mm) 73
    ##   Runoff (mm) 731 Deep drainage (mm) 921

Console output provides the water balance totals for the period
considered, which may span several years. The output of function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) is an
object of class with the same name, actually a list:

``` r

class(fb_SWB)
```

    ## [1] "spwb" "list"

If we inspect its elements, we realize that there are several
components:

``` r

names(fb_SWB)
```

    ##  [1] "latitude"      "topography"    "weather"       "spwbInput"    
    ##  [5] "spwbOutput"    "WaterBalance"  "EnergyBalance" "Temperature"  
    ##  [9] "Soil"          "Snow"          "Stand"         "Plants"       
    ## [13] "SunlitLeaves"  "ShadeLeaves"   "subdaily"

For example, `WaterBalance` contains water balance components in form of
a data frame with days in rows:

``` r

head(fb_SWB$WaterBalance)
```

    ##                  PET Precipitation     Rain Snow   NetRain Snowmelt Runon
    ## 2014-01-01 0.6209989      0.000000 0.000000    0 0.0000000        0     0
    ## 2014-01-02 0.5671238      0.000000 0.000000    0 0.0000000        0     0
    ## 2014-01-03 0.5418115      0.000000 0.000000    0 0.0000000        0     0
    ## 2014-01-04 0.6072565      2.590674 2.590674    0 0.6850665        0     0
    ## 2014-01-05 2.0447148      0.000000 0.000000    0 0.0000000        0     0
    ## 2014-01-06 0.9330456      0.000000 0.000000    0 0.0000000        0     0
    ##            Infiltration InfiltrationExcess SaturationExcess Runoff DeepDrainage
    ## 2014-01-01    0.0000000                  0                0      0    0.0000000
    ## 2014-01-02    0.0000000                  0                0      0    0.0000000
    ## 2014-01-03    0.0000000                  0                0      0    0.0000000
    ## 2014-01-04    0.6850665                  0                0      0    0.1611079
    ## 2014-01-05    0.0000000                  0                0      0    0.0000000
    ## 2014-01-06    0.0000000                  0                0      0    0.0000000
    ##            CapillarityRise Evapotranspiration Interception SoilEvaporation
    ## 2014-01-01               0          0.2409107     0.000000       0.2151227
    ## 2014-01-02               0          0.2114911     0.000000       0.1964596
    ## 2014-01-03               0          0.2259222     0.000000       0.1876911
    ## 2014-01-04               0          2.0791664     1.905607       0.1735306
    ## 2014-01-05               0          0.6095845     0.000000       0.2715329
    ## 2014-01-06               0          0.4084490     0.000000       0.1505002
    ##            HerbTranspiration PlantExtraction Transpiration
    ## 2014-01-01                 0    0.0245690059  2.578802e-02
    ## 2014-01-02                 0    0.0150889554  1.503145e-02
    ## 2014-01-03                 0    0.0369622403  3.823105e-02
    ## 2014-01-04                 0   -0.0002648113  2.869237e-05
    ## 2014-01-05                 0    0.3217052589  3.380515e-01
    ## 2014-01-06                 0    0.2606914119  2.579488e-01
    ##            MistletoeTranspiration HydraulicRedistribution
    ## 2014-01-01                      0            0.0000000000
    ## 2014-01-02                      0            0.0006940889
    ## 2014-01-03                      0            0.0019030410
    ## 2014-01-04                      0            0.0056865014
    ## 2014-01-05                      0            0.0000000000
    ## 2014-01-06                      0            0.0000000000

## Comparing results with observations

Before examining the results of the model, it is important to compare
its predictions against observed data, if available. The following
observations are available from the experimental forest plot for year
2014:

- Stand total evapotranspiration estimated using an Eddy-covariance flux
  tower.
- Soil moisture content of the first 0-30 cm layer.
- Cohort transpiration estimates derived from sapflow measurements
  for Q. ilex and P. halepensis.
- Pre-dawn and midday leaf water potentials for Q. ilex and P.
  halepensis.

We first load the measured data into the workspace and filter for the
dates used in the simulation:

``` r

fb_observed <- fb$measuredData
fb_observed <- fb_observed[fb_observed$dates %in% fb_meteo$dates,]
row.names(fb_observed) <- fb_observed$dates
head(fb_observed)
```

    ##                 dates       SWC E_T2_2851 E_T2_2851_err E_T3_3094 E_T3_3094_err
    ## 2014-01-01 2014-01-01 0.5813407        NA            NA        NA            NA
    ## 2014-01-02 2014-01-02 0.6507478        NA            NA        NA            NA
    ## 2014-01-03 2014-01-03 0.6224243        NA            NA        NA            NA
    ## 2014-01-04 2014-01-04        NA        NA            NA        NA            NA
    ## 2014-01-05 2014-01-05 0.6285134        NA            NA        NA            NA
    ## 2014-01-06 2014-01-06 0.6035415        NA            NA        NA            NA
    ##            PD_T2_2851 PD_T2_2851_err PD_T3_3094 PD_T3_3094_err MD_T2_2851
    ## 2014-01-01         NA             NA         NA             NA         NA
    ## 2014-01-02         NA             NA         NA             NA         NA
    ## 2014-01-03         NA             NA         NA             NA         NA
    ## 2014-01-04         NA             NA         NA             NA         NA
    ## 2014-01-05         NA             NA         NA             NA         NA
    ## 2014-01-06         NA             NA         NA             NA         NA
    ##            MD_T2_2851_err MD_T3_3094 MD_T3_3094_err LE  H
    ## 2014-01-01             NA         NA             NA NA NA
    ## 2014-01-02             NA         NA             NA NA NA
    ## 2014-01-03             NA         NA             NA NA NA
    ## 2014-01-04             NA         NA             NA NA NA
    ## 2014-01-05             NA         NA             NA NA NA
    ## 2014-01-06             NA         NA             NA NA NA

### Stand evapotranspiration

Package `medfate` contains several functions to assist the evaluation of
model results. We can first compare the observed vs modelled latent
heat. We can plot the two time series:

``` r

evaluation_plot(fb_SWB, fb_observed, type = "LE", plotType="dynamics")+
  theme(legend.position = c(0.8,0.85))
```

![](FontBlanche_files/figure-html/unnamed-chunk-23-1.png)

The relationship can be shown in a scatter plot:

``` r

evaluation_plot(fb_SWB, fb_observed, type = "LE", plotType="scatter")
```

![](FontBlanche_files/figure-html/unnamed-chunk-24-1.png) Where we see
that the model tends to underestimate total evapotranspiration during
seasons with low evaporative demand. Function
[`evaluation_stats()`](https://emf-creaf.github.io/medfate/reference/evaluation.md)
allows us to generate evaluation statistics:

``` r

evaluation_stats(fb_SWB, fb_observed, type = "LE")
```

    ##            n         Bias     Bias.rel          MAE      MAE.rel            r 
    ## 1026.0000000   -0.4882344  -16.6518235    1.7137810   58.4505737    0.3511306 
    ##          NSE      NSE.abs 
    ##   -0.3390099   -0.1330151

### Soil moisture

We can compare observed vs modelled soil moisture content in a similar
way as we did for total evapotranspiration:

``` r

evaluation_plot(fb_SWB, fb_observed, type = "SWC", plotType="dynamics")
```

![](FontBlanche_files/figure-html/unnamed-chunk-26-1.png)

As before, we can generate a scatter plot:

``` r

evaluation_plot(fb_SWB, fb_observed, type = "SWC", plotType="scatter")
```

![](FontBlanche_files/figure-html/unnamed-chunk-27-1.png)

or examine evaluation statistics:

``` r

evaluation_stats(fb_SWB, fb_observed, type = "SWC")
```

    ##            n         Bias     Bias.rel          MAE      MAE.rel            r 
    ## 1760.0000000   -0.1401438  -31.4454661    0.1406112   31.5503320    0.8830764 
    ##          NSE      NSE.abs 
    ##   -0.2657643   -0.1001165

### Plant transpiration

The following plots display the observed and predicted transpiration
dynamics for *Pinus halepensis* and *Quercus ilex*:

``` r

g1<-evaluation_plot(fb_SWB, fb_observed, 
                            cohort = "T2_2851",
                            type="E", plotType = "dynamics")+
  theme(legend.position = c(0.85,0.83))
g2<-evaluation_plot(fb_SWB, fb_observed, 
                            cohort = "T3_3094",
                            type="E", plotType = "dynamics")+
  theme(legend.position = c(0.85,0.83))
plot_grid(g1, g2, ncol=1)
```

![](FontBlanche_files/figure-html/unnamed-chunk-29-1.png)

In general, the agreement is quite good, but the model seems to
overestimate the transpiration of *P. halepensis* in early summer and
after the first drought period. The transpiration of *Q. ilex* seems
also overestimated in spring and autumn. We can also inspect the
evaluation statistics for both species using:

``` r

evaluation_stats(fb_SWB, fb_observed, cohort = "T2_2851", type="E")
```

    ##             n          Bias      Bias.rel           MAE       MAE.rel 
    ## 300.000000000   0.002035147   0.989512502   0.142116081  69.098528279 
    ##             r           NSE       NSE.abs 
    ##   0.200130520  -1.512298113  -0.436156134

``` r

evaluation_stats(fb_SWB, fb_observed, cohort = "T3_3094", type="E")
```

    ##            n         Bias     Bias.rel          MAE      MAE.rel            r 
    ## 309.00000000   0.04551057  15.72265067   0.10893815  37.63513795   0.85016933 
    ##          NSE      NSE.abs 
    ##   0.16803728   0.25782729

### Leaf water potentials

Finally, we can compare observed with predicted water potentials. In
this case measurements are available for three dates, but they include
the standard deviation of several measurements.

``` r

g1<-evaluation_plot(fb_SWB, fb_observed, 
                            cohort = "T2_2851",
                            type="WP", plotType = "dynamics")+
  theme(legend.position = c(0.85,0.23))
g2<-evaluation_plot(fb_SWB, fb_observed, 
                            cohort = "T3_3094",
                            type="WP", plotType = "dynamics")+
  theme(legend.position = c(0.85,0.23))
plot_grid(g1, g2, ncol=1)
```

![](FontBlanche_files/figure-html/unnamed-chunk-31-1.png)

The model seems to overestimate water potentials (i.e. it predicts less
negative values than those observed) for P. halepensis during the
drought season.

## Drawing plots

Package `medfate` provides a simple `plot` function for objects of class
`spwb`. Here we will use this function to display the seasonal variation
predicted by the model, as well as the variation at higher temporal
resolution within four different selected 3-day periods that we define
here:

``` r

d1 = seq(as.Date("2014-03-01"), as.Date("2014-03-03"), by="day")
d2 = seq(as.Date("2014-06-01"), as.Date("2014-06-03"), by="day")
d3 = seq(as.Date("2014-08-01"), as.Date("2014-08-03"), by="day")
d4 = seq(as.Date("2014-10-01"), as.Date("2014-10-03"), by="day")
```

### Meteorological input and input/output water flows

Function [`plot()`](https://rdrr.io/r/graphics/plot.default.html) can be
used to show the meteorological input:

``` r

plot(fb_SWB, type = "PET_Precipitation")
```

![](FontBlanche_files/figure-html/unnamed-chunk-33-1.png) It is apparent
the climatic drought period between april and august 2014. This should
have an impact on soil moisture and plant stress.

If we are interested in forest hydrology, we can plot the amount of
water that the model predicts to leave the forest via surface runoff or
drainage to lower water compartments.

``` r

plot(fb_SWB, type = "Export")
```

![](FontBlanche_files/figure-html/unnamed-chunk-34-1.png) As expected,
water exported from the forest plot was only relevant for the autumn and
winter periods. Note also that the model predicts some runoff during
convective storms during autumn, whereas winter events occur when the
soil is already full, so that most exported water is assumed to be lost
via deep drainage. One can also display the evapotranspiration flows,
which we do in the following plot that also combines the two previous:

``` r

g1<-plot(fb_SWB)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")
g2<-plot(fb_SWB, "Evapotranspiration")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.13,0.73))
g3<-plot(fb_SWB, "Export")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.35,0.60))
plot_grid(g1,g2, g3, ncol=1, rel_heights = c(0.4,1,0.6))
```

![](FontBlanche_files/figure-html/unnamed-chunk-35-1.png)

### Soil moisture dynamics and hydraulic redistribution

It is also useful to plot the dynamics of soil state variables by layer,
such as the percentage of moisture in relation to field capacity:

``` r

plot(fb_SWB, type="SoilTheta")
```

![](FontBlanche_files/figure-html/unnamed-chunk-36-1.png) Note that the
model predicts soil drought to occur earlier in the season for the first
three layers (0-200 cm) whereas the bottom layer dries out much more
slowly. At this point is important to mention that the water balance
model incorporates. We can also display the dynamics of the
corresponding soil layer water potentials:

``` r

plot(fb_SWB, type="SoilPsi")
```

![](FontBlanche_files/figure-html/unnamed-chunk-37-1.png) or draw a
composite plot including absolute soil water volume:

``` r

g1<-plot(fb_SWB)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")
g2<-plot(fb_SWB, "SoilVol")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.08,0.65))
g3<-plot(fb_SWB, "SoilPsi")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.08,0.5))
plot_grid(g1, g2,  g3, rel_heights = c(0.4,0.8,0.8), ncol=1)
```

![](FontBlanche_files/figure-html/unnamed-chunk-38-1.png)

### Root water uptake and hydraulic redistribution

The following composite plot shows the daily root water uptake (or
release) from different soil layers, and the daily amount of water
entering soil layers due to hydraulic redistribution:

``` r

g1<-plot(fb_SWB, "SoilPsi")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")+ylab("Soil wp (MPa)")
g2<-plot(fb_SWB, "PlantExtraction")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.08,0.68))
g3<-plot(fb_SWB, "HydraulicRedistribution")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.08,0.5))
plot_grid(g1, g2,  g3, rel_heights = c(0.4,0.8,0.8), ncol=1)
```

![](FontBlanche_files/figure-html/unnamed-chunk-39-1.png)

If we create a composite plot including subdaily water uptake/release
patterns, we can further understand the redistribution flows created by
the model during different periods:

``` r

g0<-plot(fb_SWB, "PlantExtraction")+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.08,0.68))
g1<-plot(fb_SWB, "PlantExtraction", subdaily = T, dates = d1)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylim(c(-0.05,0.13))
g2<-plot(fb_SWB, "PlantExtraction", subdaily = T, dates = d2)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(-0.05,0.13))
g3<-plot(fb_SWB, "PlantExtraction", subdaily = T, dates = d3)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(-0.05,0.13))
g4<-plot(fb_SWB, "PlantExtraction", subdaily = T, dates = d4)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(-0.05,0.13))
plot_grid(g0,plot_grid(g1, g2, g3, g4, ncol=4),ncol=1)
```

![](FontBlanche_files/figure-html/unnamed-chunk-40-1.png)

### Plant transpiration

We can use function
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to display the
seasonal dynamics of cohort-level variables, such as plant transpiration
per leaf area:

``` r

par(mar=c(5,5,1,1))
plot(fb_SWB, type="TranspirationPerLeaf", bySpecies = T)
```

![](FontBlanche_files/figure-html/unnamed-chunk-41-1.png) Where we can
observe that some species transpire more than others due to their
vertical position within the canopy.

``` r

g1<-plot(fb_SWB)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")
g2<-plot(fb_SWB, "TranspirationPerLeaf", bySpecies = T)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.1,0.75))
g21<-plot(fb_SWB, "LeafTranspiration", subdaily = T, dates = d1)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylim(c(0,0.32))
g22<-plot(fb_SWB, "LeafTranspiration", subdaily = T, dates = d2)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(0,0.32))
g23<-plot(fb_SWB, "LeafTranspiration", subdaily = T, dates = d3)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(0,0.32))
g24<-plot(fb_SWB, "LeafTranspiration", subdaily = T, dates = d4)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(0,0.32))
plot_grid(g1, g2,  
          plot_grid(g21,g22,g23,g24, ncol=4), 
          ncol=1, rel_heights = c(0.4,0.8,0.8))
```

![](FontBlanche_files/figure-html/unnamed-chunk-42-1.png)

### Plant stress

In the model, reduction of (whole-plant) plant transpiration is what
used to define drought stress, which depends on the species identity:

``` r

plot(fb_SWB, type="PlantStress", bySpecies = T)
```

![](FontBlanche_files/figure-html/unnamed-chunk-43-1.png)

To examine the impact of drought on plants, one can inspect the
whole-plant conductance (from which the stress index is derived) or the
stem percent loss of conductance derived from embolism, as we do in the
following composite plot:

``` r

g1<-plot(fb_SWB)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")
g2<-plot(fb_SWB, "SoilPlantConductance", bySpecies = T)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+
  ylab(expression(paste("Soil-plant conductance ",(mmol%.%m^{-2}%.%s^{-1}))))+
  theme(legend.position = "none")
g3<-plot(fb_SWB, "StemPLC", bySpecies = T)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.2,0.75))
plot_grid(g1, g2,g3,                          
          ncol=1, rel_heights = c(0.4,0.8,0.8))
```

![](FontBlanche_files/figure-html/unnamed-chunk-44-1.png)

### Leaf water potentials

``` r

g1<-plot(fb_SWB)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")
g2<-plot(fb_SWB, "LeafPsiRange", bySpecies = T)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.1,0.25)) + ylab("Leaf water potential (MPa)")
g21<-plot(fb_SWB, "LeafPsi", subdaily = T, dates = d1)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylim(c(-7,0))
g22<-plot(fb_SWB, "LeafPsi", subdaily = T, dates = d2)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(-7,0))
g23<-plot(fb_SWB, "LeafPsi", subdaily = T, dates = d3)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(-7,0))
g24<-plot(fb_SWB, "LeafPsi", subdaily = T, dates = d4)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(-7,0))
plot_grid(g1, g2,                          
          plot_grid(g21,g22,g23,g24, ncol=4), 
          ncol=1, rel_heights = c(0.4,0.8,0.8))
```

![](FontBlanche_files/figure-html/unnamed-chunk-45-1.png)

### Stomatal conductance

``` r

g1<-plot(fb_SWB)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = "none")
g2<-plot(fb_SWB, "GSWMax_SL", bySpecies = T)+scale_x_date(date_breaks = "1 month", date_labels = "%m")+theme(legend.position = c(0.5,0.74))+ylab("Sunlit leaf stomatal conductance")+ylim(c(0,0.3))
g21<-plot(fb_SWB, "LeafStomatalConductance", subdaily = T, dates = d1)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylim(c(0,0.2))
g22<-plot(fb_SWB, "LeafStomatalConductance", subdaily = T, dates = d2)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(0,0.2))
g23<-plot(fb_SWB, "LeafStomatalConductance", subdaily = T, dates = d3)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(0,0.2))
g24<-plot(fb_SWB, "LeafStomatalConductance", subdaily = T, dates = d4)+scale_x_datetime(date_breaks = "1 day",  date_labels = "%m/%d")+theme(legend.position = "none")+ylab("")+ylim(c(0,0.2))
plot_grid(g1, g2,
          plot_grid(g21,g22,g23,g24, ncol=4),
          ncol=1, rel_heights = c(0.4,0.8,0.8))
```

![](FontBlanche_files/figure-html/unnamed-chunk-46-1.png)

## Generating output summaries

While the water balance model operates at daily and sub-daily steps,
users will normally be interested in outputs at larger time scales. The
package provides a `summary` for objects of class `spwb`. This function
can be used to summarize the model’s output at different temporal steps
(i.e. weekly, monthly or annual). For example, to obtain the average
soil moisture and water potentials by months one can use:

``` r

summary(fb_SWB, freq="months",FUN=sum, output="WaterBalance")
```

    ##                  PET Precipitation      Rain Snow      NetRain Snowmelt Runon
    ## 2014-01-01  27.03414     205.04814 205.04814  0.0 182.21891620      0.0     0
    ## 2014-02-01  37.11592     181.09641 181.09641  0.0 154.86636766      0.0     0
    ## 2014-03-01  80.49737      44.61248  44.61248  0.0  39.82086651      0.0     0
    ## 2014-04-01 109.24874      15.00000  15.00000  0.0   7.20513315      0.0     0
    ## 2014-05-01 147.99639      21.60000  21.60000  0.0  16.29630775      0.0     0
    ## 2014-06-01 167.27898      33.60000  33.60000  0.0  25.81618677      0.0     0
    ## 2014-07-01 183.99299       0.60000   0.60000  0.0   0.14372730      0.0     0
    ## 2014-08-01 159.66330      60.40000  60.40000  0.0  52.84146790      0.0     0
    ## 2014-09-01 103.42793     137.60000 137.60000  0.0 125.85970729      0.0     0
    ## 2014-10-01  63.53896      50.60000  50.60000  0.0  41.88124898      0.0     0
    ## 2014-11-01  30.12083     222.60000 222.60000  0.0 197.78703073      0.0     0
    ## 2014-12-01  26.01617      93.00000  93.00000  0.0  78.54241321      0.0     0
    ## 2015-01-01  33.33412      97.40000  97.40000  0.0  86.26089135      0.0     0
    ## 2015-02-01  38.17936      67.60000  67.60000  0.0  47.18123000      0.0     0
    ## 2015-03-01  78.27482      53.00000  53.00000  0.0  36.51114632      0.0     0
    ## 2015-04-01 109.20859      41.20000  41.20000  0.0  35.19442416      0.0     0
    ## 2015-05-01 157.73664       0.80000   0.80000  0.0   0.19122493      0.0     0
    ## 2015-06-01 176.08186      71.80000  71.80000  0.0  58.07831699      0.0     0
    ## 2015-07-01 199.29900       0.20000   0.20000  0.0   0.04806749      0.0     0
    ## 2015-08-01 158.13941       6.40000   6.40000  0.0   4.18301236      0.0     0
    ## 2015-09-01 107.67144      50.40000  50.40000  0.0  41.05784176      0.0     0
    ## 2015-10-01  54.97221      94.00000  94.00000  0.0  78.96082739      0.0     0
    ## 2015-11-01  40.87647      32.20000  32.20000  0.0  26.10778474      0.0     0
    ## 2015-12-01  18.36149      23.80000  23.80000  0.0  12.35565364      0.0     0
    ## 2016-01-01  25.98382      21.40000  21.40000  0.0  12.99825149      0.0     0
    ## 2016-02-01  42.43210      87.80000  87.80000  0.0  74.01092903      0.0     0
    ## 2016-03-01  72.70349      19.40000  19.40000  0.0  11.47616854      0.0     0
    ## 2016-04-01 110.36442      13.00000  13.00000  0.0   5.06482696      0.0     0
    ## 2016-05-01 151.45145      50.20000  50.20000  0.0  37.19096869      0.0     0
    ## 2016-06-01 168.69569       8.20000   8.20000  0.0   5.45885709      0.0     0
    ## 2016-07-01 194.66192      41.40000  41.40000  0.0  36.21414226      0.0     0
    ## 2016-08-01 167.03376       6.00000   6.00000  0.0   2.02377403      0.0     0
    ## 2016-09-01 113.75042      87.40000  87.40000  0.0  79.17633235      0.0     0
    ## 2016-10-01  59.38548     109.80000 109.80000  0.0  95.74802591      0.0     0
    ## 2016-11-01  31.62855     154.40000 154.40000  0.0 139.98652134      0.0     0
    ## 2016-12-01  25.74714      16.60000  16.60000  0.0  13.07365575      0.0     0
    ## 2017-01-01  30.97017      51.20000  51.20000  0.0  40.51584507      0.0     0
    ## 2017-02-01  39.00523      27.20000  27.20000  0.0  12.85801207      0.0     0
    ## 2017-03-01  75.39796      59.00000  59.00000  0.0  48.49954268      0.0     0
    ## 2017-04-01 115.11745      71.00000  71.00000  0.0  59.26651058      0.0     0
    ## 2017-05-01 148.68280      21.20000  21.20000  0.0  12.99558374      0.0     0
    ## 2017-06-01 178.51316      14.20000  14.20000  0.0  10.99358238      0.0     0
    ## 2017-07-01 200.88791       0.60000   0.60000  0.0   0.14484833      0.0     0
    ## 2017-08-01 171.08660       1.40000   1.40000  0.0   0.42658260      0.0     0
    ## 2017-09-01 109.87609      19.80000  19.80000  0.0  15.09297812      0.0     0
    ## 2017-10-01  75.77870       0.40000   0.40000  0.0   0.14217698      0.0     0
    ## 2017-11-01  40.14167      48.00000  48.00000  0.0  45.91818099      0.0     0
    ## 2017-12-01  26.10486      57.40000  57.40000  0.0  45.82707855      0.0     0
    ## 2018-01-01  34.17212      68.60000  68.60000  0.0  59.07230692      0.0     0
    ## 2018-02-01  32.99313      27.60000  27.00000  0.6  15.88012843      0.0     0
    ## 2018-03-01  65.00212     105.60000 105.60000  0.0  86.25390058      0.6     0
    ## 2018-04-01 106.80480      89.40000  89.40000  0.0  80.15346392      0.0     0
    ## 2018-05-01 110.14567     101.20000 101.20000  0.0  81.47420229      0.0     0
    ## 2018-06-01 149.84895      51.60000  51.60000  0.0  37.44954454      0.0     0
    ## 2018-07-01 188.24784      12.00000  12.00000  0.0   9.16432301      0.0     0
    ## 2018-08-01 161.32739      89.00000  89.00000  0.0  81.89636154      0.0     0
    ## 2018-09-01 113.71008       1.00000   1.00000  0.0   0.27975627      0.0     0
    ## 2018-10-01  61.59182     299.40000 299.40000  0.0 277.34498857      0.0     0
    ## 2018-11-01  28.64739     153.00000 153.00000  0.0 129.15473813      0.0     0
    ## 2018-12-01  25.83913      48.20000  48.20000  0.0  40.95986653      0.0     0
    ##            Infiltration InfiltrationExcess SaturationExcess     Runoff
    ## 2014-01-01 182.21891620           0.000000        90.324914  90.324914
    ## 2014-02-01 154.86636766           0.000000       122.585228 122.585228
    ## 2014-03-01  39.82086651           0.000000         0.000000   0.000000
    ## 2014-04-01   7.20513315           0.000000         0.000000   0.000000
    ## 2014-05-01  16.29630775           0.000000         0.000000   0.000000
    ## 2014-06-01  25.81618677           0.000000         0.000000   0.000000
    ## 2014-07-01   0.14372730           0.000000         0.000000   0.000000
    ## 2014-08-01  43.76750690           9.073961         0.000000   9.073961
    ## 2014-09-01  97.77001453          28.089693         0.000000  28.089693
    ## 2014-10-01  31.25394695          10.627302         0.000000  10.627302
    ## 2014-11-01 144.79050623          52.996525        20.555938  73.552462
    ## 2014-12-01  78.54241321           0.000000        54.996460  54.996460
    ## 2015-01-01  86.26089135           0.000000         5.537840   5.537840
    ## 2015-02-01  47.18123000           0.000000         3.442954   3.442954
    ## 2015-03-01  36.51114632           0.000000         0.000000   0.000000
    ## 2015-04-01  35.19442416           0.000000         0.000000   0.000000
    ## 2015-05-01   0.19122493           0.000000         0.000000   0.000000
    ## 2015-06-01  58.07831699           0.000000         0.000000   0.000000
    ## 2015-07-01   0.04806749           0.000000         0.000000   0.000000
    ## 2015-08-01   4.18301236           0.000000         0.000000   0.000000
    ## 2015-09-01  37.95018587           3.107656         0.000000   3.107656
    ## 2015-10-01  73.04237848           5.918449         0.000000   5.918449
    ## 2015-11-01  24.79763925           1.310145         0.000000   1.310145
    ## 2015-12-01  12.35565364           0.000000         0.000000   0.000000
    ## 2016-01-01  12.99825149           0.000000         0.000000   0.000000
    ## 2016-02-01  74.01092903           0.000000         0.000000   0.000000
    ## 2016-03-01  11.47616854           0.000000         0.000000   0.000000
    ## 2016-04-01   5.06482696           0.000000         0.000000   0.000000
    ## 2016-05-01  37.19096869           0.000000         0.000000   0.000000
    ## 2016-06-01   5.45885709           0.000000         0.000000   0.000000
    ## 2016-07-01  34.02795841           2.186184         0.000000   2.186184
    ## 2016-08-01   2.02377403           0.000000         0.000000   0.000000
    ## 2016-09-01  72.37602058           6.800312         0.000000   6.800312
    ## 2016-10-01  71.56781541          24.180210         0.000000  24.180210
    ## 2016-11-01  97.92158718          42.064934         8.898633  50.963567
    ## 2016-12-01  13.07365575           0.000000         0.000000   0.000000
    ## 2017-01-01  40.51584507           0.000000         0.000000   0.000000
    ## 2017-02-01  12.85801207           0.000000         0.000000   0.000000
    ## 2017-03-01  48.49954268           0.000000         0.000000   0.000000
    ## 2017-04-01  59.26651058           0.000000         0.000000   0.000000
    ## 2017-05-01  12.99558374           0.000000         0.000000   0.000000
    ## 2017-06-01  10.99358238           0.000000         0.000000   0.000000
    ## 2017-07-01   0.14484833           0.000000         0.000000   0.000000
    ## 2017-08-01   0.42658260           0.000000         0.000000   0.000000
    ## 2017-09-01  15.09297812           0.000000         0.000000   0.000000
    ## 2017-10-01   0.14217698           0.000000         0.000000   0.000000
    ## 2017-11-01  39.67993812           6.238243         0.000000   6.238243
    ## 2017-12-01  45.82707855           0.000000         0.000000   0.000000
    ## 2018-01-01  59.07230692           0.000000         0.000000   0.000000
    ## 2018-02-01  15.88012843           0.000000         0.000000   0.000000
    ## 2018-03-01  86.85390058           0.000000         0.000000   0.000000
    ## 2018-04-01  80.15346392           0.000000        13.235354  13.235354
    ## 2018-05-01  81.47420229           0.000000         4.532715   4.532715
    ## 2018-06-01  37.44954454           0.000000         0.000000   0.000000
    ## 2018-07-01   9.16432301           0.000000         0.000000   0.000000
    ## 2018-08-01  64.36682903          17.529533         0.000000  17.529533
    ## 2018-09-01   0.27975627           0.000000         0.000000   0.000000
    ## 2018-10-01 188.04039361          89.304595        18.723874 108.028469
    ## 2018-11-01  98.65081530          30.503923        50.369058  80.872981
    ## 2018-12-01  40.95986653           0.000000         7.973901   7.973901
    ##            DeepDrainage CapillarityRise Evapotranspiration Interception
    ## 2014-01-01   27.4042892               0          30.576546   22.8292243
    ## 2014-02-01   40.1478462               0          34.206392   26.2300407
    ## 2014-03-01   44.4494011               0          25.569638    4.7916099
    ## 2014-04-01   19.4112946               0          31.119623    7.7948668
    ## 2014-05-01    0.0000000               0          40.415158    5.3036923
    ## 2014-06-01    0.0000000               0          57.344607    7.7838132
    ## 2014-07-01    0.0000000               0          44.836195    0.4562727
    ## 2014-08-01    0.0000000               0          42.384909    7.5585321
    ## 2014-09-01    0.5718093               0          36.162129   11.7402917
    ## 2014-10-01   13.4708564               0          25.056880    8.7187510
    ## 2014-11-01   38.7139945               0          33.125339   24.8129693
    ## 2014-12-01   44.4494011               0          22.293849   14.4575868
    ## 2015-01-01   44.4307088               0          20.215673   11.1391087
    ## 2015-02-01   40.1478462               0          28.562234   20.4187700
    ## 2015-03-01   44.4494011               0          36.227740   16.4888537
    ## 2015-04-01   29.2267182               0          31.153890    6.0055758
    ## 2015-05-01    5.4409232               0          42.377845    0.6087751
    ## 2015-06-01    3.5046904               0          65.335077   13.7216820
    ## 2015-07-01    0.0000000               0          63.818642    0.1519325
    ## 2015-08-01    0.0000000               0          25.207518    2.2169876
    ## 2015-09-01    0.0000000               0          27.638384    9.3421582
    ## 2015-10-01    0.0000000               0          27.359987   15.0391716
    ## 2015-11-01    0.0000000               0          18.080101    6.0922153
    ## 2015-12-01    0.9450977               0          17.577037   11.4443464
    ## 2016-01-01    3.8516767               0          14.784241    8.4017485
    ## 2016-02-01   13.1458582               0          24.696028   13.7890710
    ## 2016-03-01   33.8193250               0          23.029965    7.9238315
    ## 2016-04-01    0.0000000               0          30.573423    7.9351730
    ## 2016-05-01    0.7729829               0          47.965221   13.0090313
    ## 2016-06-01    0.0000000               0          49.916313    2.7411429
    ## 2016-07-01    0.0000000               0          59.628865    5.1858577
    ## 2016-08-01    0.0000000               0          38.810872    3.9762260
    ## 2016-09-01    0.0000000               0          28.120598    8.2236677
    ## 2016-10-01    7.0363918               0          30.791005   14.0519741
    ## 2016-11-01   14.3385165               0          23.065467   14.4134787
    ## 2016-12-01   44.4494011               0          14.034152    3.5263443
    ## 2017-01-01   18.5079003               0          18.412446   10.6841549
    ## 2017-02-01   26.2609038               0          24.422573   14.3419879
    ## 2017-03-01   22.8141586               0          29.620992   10.5004573
    ## 2017-04-01   33.1529968               0          38.763722   11.7334894
    ## 2017-05-01   10.1862373               0          48.428273    8.2044163
    ## 2017-06-01    0.0000000               0          55.798784    3.2064176
    ## 2017-07-01    0.0000000               0          44.597980    0.4551517
    ## 2017-08-01    0.0000000               0          12.534263    0.9734174
    ## 2017-09-01    0.0000000               0          13.497278    4.7070219
    ## 2017-10-01    0.0000000               0           6.299868    0.2578230
    ## 2017-11-01    0.0000000               0           8.708720    2.0818190
    ## 2017-12-01    0.0000000               0          16.620916   11.5729215
    ## 2018-01-01    2.8590464               0          18.241405    9.5276931
    ## 2018-02-01    3.4145454               0          19.288986   11.1198716
    ## 2018-03-01   43.0096726               0          34.343639   19.3460994
    ## 2018-04-01   43.0155495               0          32.610060    9.2465361
    ## 2018-05-01   44.4494011               0          42.945856   19.7257977
    ## 2018-06-01   42.7966080               0          50.375509   14.1504555
    ## 2018-07-01    6.3185393               0          56.420969    2.8356770
    ## 2018-08-01    0.7026926               0          56.408856    7.1036385
    ## 2018-09-01    0.0000000               0          31.931178    0.7202437
    ## 2018-10-01   21.4239677               0          40.455189   22.0550114
    ## 2018-11-01   43.0155495               0          28.966114   23.8452619
    ## 2018-12-01   44.4494011               0          16.620757    7.2401335
    ##            SoilEvaporation HerbTranspiration PlantExtraction Transpiration
    ## 2014-01-01     4.392466719                 0        3.337293      3.354855
    ## 2014-02-01     3.185605997                 0        4.753489      4.790746
    ## 2014-03-01     3.385089388                 0       17.300659     17.392939
    ## 2014-04-01     0.614720350                 0       22.600167     22.710036
    ## 2014-05-01     0.422436876                 0       34.574753     34.689029
    ## 2014-06-01     0.323238364                 0       48.976038     49.237555
    ## 2014-07-01     0.148710493                 0       42.865531     44.231212
    ## 2014-08-01     0.461788688                 0       34.663412     34.364588
    ## 2014-09-01     0.811446669                 0       23.952317     23.610391
    ## 2014-10-01     3.386946562                 0       12.978132     12.951182
    ## 2014-11-01     3.784267351                 0        4.548448      4.528103
    ## 2014-12-01     3.312442669                 0        4.508967      4.523820
    ## 2015-01-01     2.483653041                 0        6.593753      6.592911
    ## 2015-02-01     2.724401821                 0        5.411131      5.419062
    ## 2015-03-01     5.876211631                 0       13.784007     13.862674
    ## 2015-04-01     1.268325319                 0       23.786949     23.879989
    ## 2015-05-01     0.561211743                 0       41.017663     41.207858
    ## 2015-06-01     2.037340166                 0       49.482777     49.576055
    ## 2015-07-01     0.152704230                 0       62.066578     63.514005
    ## 2015-08-01     0.057093970                 0       21.832684     22.933436
    ## 2015-09-01     0.156206316                 0       19.250835     18.140020
    ## 2015-10-01     2.135411995                 0       10.494554     10.185403
    ## 2015-11-01     3.116351425                 0        8.871031      8.871534
    ## 2015-12-01     3.432429923                 0        2.713659      2.700261
    ## 2016-01-01     2.984805769                 0        3.390358      3.397687
    ## 2016-02-01     4.258088912                 0        6.646309      6.648868
    ## 2016-03-01     2.543097210                 0       12.539725     12.563036
    ## 2016-04-01     0.672742502                 0       21.926917     21.965507
    ## 2016-05-01     1.310478680                 0       33.605542     33.645711
    ## 2016-06-01     0.343075305                 0       46.484336     46.832095
    ## 2016-07-01     0.200137835                 0       53.811140     54.242869
    ## 2016-08-01     0.086298169                 0       33.088614     34.748348
    ## 2016-09-01     1.175321815                 0       19.634364     18.721608
    ## 2016-10-01     4.084813959                 0       12.682525     12.654217
    ## 2016-11-01     3.053868302                 0        5.611006      5.598120
    ## 2016-12-01     3.415990252                 0        7.071752      7.091817
    ## 2017-01-01     2.362045228                 0        5.373931      5.366246
    ## 2017-02-01     3.820973916                 0        6.250805      6.259611
    ## 2017-03-01     3.685977191                 0       15.402862     15.434557
    ## 2017-04-01     2.799499709                 0       24.220609     24.230733
    ## 2017-05-01     2.960998843                 0       37.157230     37.262858
    ## 2017-06-01     0.189528888                 0       52.076908     52.402837
    ## 2017-07-01     0.087461449                 0       41.968869     44.055367
    ## 2017-08-01     0.006732334                 0       10.108630     11.554113
    ## 2017-09-01     0.045795601                 0        9.115650      8.744461
    ## 2017-10-01     0.033883185                 0        5.857052      6.008162
    ## 2017-11-01     0.293901208                 0        6.998808      6.332999
    ## 2017-12-01     1.833270382                 0        3.297410      3.214724
    ## 2018-01-01     3.975084797                 0        4.749660      4.738627
    ## 2018-02-01     4.470081910                 0        3.695741      3.699033
    ## 2018-03-01     7.288815041                 0        7.694735      7.708725
    ## 2018-04-01     2.284231475                 0       21.057267     21.079292
    ## 2018-05-01     5.049621420                 0       18.160640     18.170437
    ## 2018-06-01     2.736304742                 0       33.415008     33.488749
    ## 2018-07-01     0.307708441                 0       53.118520     53.277584
    ## 2018-08-01     1.581449440                 0       47.755512     47.723768
    ## 2018-09-01     0.214478694                 0       30.815045     30.996455
    ## 2018-10-01     5.375210938                 0       13.205861     13.024967
    ## 2018-11-01     1.591114142                 0        3.528538      3.529738
    ## 2018-12-01     3.821434866                 0        5.533596      5.559189
    ##            MistletoeTranspiration HydraulicRedistribution
    ## 2014-01-01                      0             0.311699569
    ## 2014-02-01                      0             0.316548295
    ## 2014-03-01                      0             0.162191244
    ## 2014-04-01                      0             0.279468407
    ## 2014-05-01                      0             0.329388550
    ## 2014-06-01                      0             1.003470419
    ## 2014-07-01                      0             1.054142380
    ## 2014-08-01                      0             4.113682272
    ## 2014-09-01                      0             5.954100738
    ## 2014-10-01                      0             1.946694059
    ## 2014-11-01                      0             0.526617953
    ## 2014-12-01                      0             0.391536515
    ## 2015-01-01                      0             0.208719337
    ## 2015-02-01                      0             0.419065226
    ## 2015-03-01                      0             0.240216754
    ## 2015-04-01                      0             0.180136139
    ## 2015-05-01                      0             0.401515604
    ## 2015-06-01                      0             1.046583661
    ## 2015-07-01                      0             1.704012874
    ## 2015-08-01                      0             0.606408124
    ## 2015-09-01                      0             5.733598520
    ## 2015-10-01                      0             6.376374198
    ## 2015-11-01                      0             0.992400490
    ## 2015-12-01                      0             0.834216952
    ## 2016-01-01                      0             0.278662703
    ## 2016-02-01                      0             0.445519556
    ## 2016-03-01                      0             0.065661025
    ## 2016-04-01                      0             0.065781030
    ## 2016-05-01                      0             0.200365104
    ## 2016-06-01                      0             0.372139714
    ## 2016-07-01                      0             3.894167954
    ## 2016-08-01                      0             0.261152428
    ## 2016-09-01                      0             6.845540311
    ## 2016-10-01                      0             2.883884897
    ## 2016-11-01                      0             1.545640047
    ## 2016-12-01                      0             0.159393142
    ## 2017-01-01                      0             0.080147379
    ## 2017-02-01                      0             0.076205261
    ## 2017-03-01                      0             0.061563370
    ## 2017-04-01                      0             0.139865394
    ## 2017-05-01                      0             0.024373174
    ## 2017-06-01                      0             2.598236101
    ## 2017-07-01                      0             0.682463214
    ## 2017-08-01                      0             0.004187974
    ## 2017-09-01                      0             0.965307139
    ## 2017-10-01                      0             0.100985755
    ## 2017-11-01                      0             6.842025899
    ## 2017-12-01                      0             4.251508305
    ## 2018-01-01                      0             1.084124778
    ## 2018-02-01                      0             0.046526161
    ## 2018-03-01                      0             0.053967532
    ## 2018-04-01                      0             0.120354669
    ## 2018-05-01                      0             0.070932142
    ## 2018-06-01                      0             0.040458338
    ## 2018-07-01                      0             0.411938170
    ## 2018-08-01                      0             1.061756752
    ## 2018-09-01                      0             0.675222791
    ## 2018-10-01                      0             0.991695594
    ## 2018-11-01                      0             0.236173655
    ## 2018-12-01                      0             0.278847344

Parameter `output` is used to indicate the element of the `spwb` object
for which we desire summaries. Similarly, it is possible to calculate
the average stress of the three tree species by months:

``` r

summary(fb_SWB, freq="months",FUN=mean, output="PlantStress", bySpecies = TRUE)
```

    ##            Phillyrea latifolia Pinus halepensis Quercus ilex
    ## 2014-01-01          0.08025025     0.0001081547  0.002362212
    ## 2014-02-01          0.08065017     0.0001081388  0.002371080
    ## 2014-03-01          0.08441716     0.0001287957  0.002592229
    ## 2014-04-01          0.08782962     0.0001400269  0.002793517
    ## 2014-05-01          0.09298450     0.0001654619  0.003219070
    ## 2014-06-01          0.10427224     0.0002083842  0.004333702
    ## 2014-07-01          0.14096563     0.0002854214  0.022909031
    ## 2014-08-01          0.19899730     0.0005191547  0.094206790
    ## 2014-09-01          0.19584028     0.0002201063  0.098491894
    ## 2014-10-01          0.17899023     0.0001232959  0.084023591
    ## 2014-11-01          0.15841238     0.0001100908  0.066197667
    ## 2014-12-01          0.13749749     0.0001090578  0.048088117
    ## 2015-01-01          0.11689084     0.0001146703  0.030118981
    ## 2015-02-01          0.09734279     0.0001096329  0.013080103
    ## 2015-03-01          0.08455120     0.0001224678  0.002773635
    ## 2015-04-01          0.08769131     0.0001407157  0.002791702
    ## 2015-05-01          0.09221778     0.0001727938  0.003241737
    ## 2015-06-01          0.10004779     0.0002008514  0.003816339
    ## 2015-07-01          0.12654686     0.0003959841  0.016659538
    ## 2015-08-01          0.20658457     0.0024552455  0.109690148
    ## 2015-09-01          0.23265020     0.0048771920  0.140505369
    ## 2015-10-01          0.22334360     0.0008072863  0.131996108
    ## 2015-11-01          0.20338565     0.0001208896  0.114454111
    ## 2015-12-01          0.18274587     0.0001098629  0.096302131
    ## 2016-01-01          0.16153718     0.0001106046  0.077838840
    ## 2016-02-01          0.14139325     0.0001162825  0.060251011
    ## 2016-03-01          0.12164961     0.0001232086  0.042893578
    ## 2016-04-01          0.10216296     0.0001404517  0.025641408
    ## 2016-05-01          0.09259033     0.0001571368  0.009378066
    ## 2016-06-01          0.09701099     0.0001948866  0.003874119
    ## 2016-07-01          0.16139478     0.0003890400  0.036065789
    ## 2016-08-01          0.19695188     0.0006622794  0.087807665
    ## 2016-09-01          0.25338715     0.0034501452  0.169375529
    ## 2016-10-01          0.24698097     0.0003190704  0.166592290
    ## 2016-11-01          0.22590150     0.0001133037  0.148098981
    ## 2016-12-01          0.20449183     0.0001162636  0.129315943
    ## 2017-01-01          0.18326085     0.0001151671  0.110572452
    ## 2017-02-01          0.16317513     0.0001157180  0.092892285
    ## 2017-03-01          0.14359211     0.0001274462  0.075525612
    ## 2017-04-01          0.12396519     0.0001404555  0.057930846
    ## 2017-05-01          0.10505775     0.0001568662  0.040712489
    ## 2017-06-01          0.10918167     0.0002822813  0.026042203
    ## 2017-07-01          0.17194359     0.0013345252  0.053841892
    ## 2017-08-01          0.27265152     0.0094547153  0.260643003
    ## 2017-09-01          0.35662277     0.0129963378  0.420206341
    ## 2017-10-01          0.35807193     0.0129438061  0.423489968
    ## 2017-11-01          0.35265785     0.0109535591  0.418810977
    ## 2017-12-01          0.33678306     0.0049565440  0.403360958
    ## 2018-01-01          0.31576215     0.0002714220  0.383038958
    ## 2018-02-01          0.29431840     0.0001125372  0.362435416
    ## 2018-03-01          0.27290371     0.0001158702  0.341922921
    ## 2018-04-01          0.25155517     0.0001346480  0.321247685
    ## 2018-05-01          0.23066714     0.0001238220  0.300941002
    ## 2018-06-01          0.21006819     0.0001450739  0.280896236
    ## 2018-07-01          0.19224250     0.0002122561  0.262434463
    ## 2018-08-01          0.18113896     0.0002115931  0.246393922
    ## 2018-09-01          0.16810802     0.0001991765  0.229562778
    ## 2018-10-01          0.16609435     0.0001444524  0.214950380
    ## 2018-11-01          0.14659824     0.0001052835  0.195592225
    ## 2018-12-01          0.12586274     0.0001111372  0.175975222

In this case, the `summary` function aggregates the output by species
using LAI values as weights.

## Bibliography

- De Caceres M, Martin-StPaul N, Turco M, et al (2018) Estimating daily
  meteorological data and downscaling climate models over landscapes.
  Environ Model Softw 108:186–196.
  <https://doi.org/10.1016/j.envsoft.2018.08.003>

- De Caceres M, Martinez-Vilalta J, Coll L, et al (2015) Coupling a
  water balance model with forest inventory data to predict drought
  stress: the role of forest structural changes vs. climate changes.
  Agric For Meteorol 213:77–90.
  <https://doi.org/10.1016/j.agrformet.2015.06.012>

- Simioni G, Durand-gillmann M, Huc R, et al (2013) Asymmetric
  competition increases leaf inclination effect on light absorption in
  mixed canopies. Ann For Sci 70:123–131.
  <https://doi.org/10.1007/s13595-012-0246-8>

- Moreno, M., Simioni, G., Cailleret, M., Ruffault, J., Badel, E.,
  Carrière, S., Davi, H., Gavinet, J., Huc, R., Limousin, J.-M.,
  Marloie, O., Martin, L., Rodríguez-Calcerrada, J., Vennetier, M.,
  Martin-StPaul, N., 2021. Consistently lower sap velocity and growth
  over nine years of rainfall exclusion in a Mediterranean mixed
  pine-oak forest. Agric. For. Meteorol. 308–309, 108472.
  <https://doi.org/10.1016/j.agrformet.2021.108472>
