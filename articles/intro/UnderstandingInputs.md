# Understanding model inputs

## About this article

Any process-based model of forest functioning and dynamics needs
information on **climate**, **vegetation** and **soils** of the forest
stand to be simulated. Moreover, since `medfate` allows simulating
cohorts belonging to different species, **species-specific parameters**
are also needed. Finally, **simulation control parameters** may need to
be changed, depending on the goals of the simulation. This article
explains data structures required as input to run simulations using the
package so that the user can understand them. A companion article
[*Preparing model
inputs*](https://emf-creaf.github.io/medfate/articles/intro/PreparingInputs.html)
provides a practical example to illustrate how to create model inputs
and some common problems encountered. A more in-depth presentation of
input can be found in the
[**medfatebook**](https://emf-creaf.github.io/medfatebook/index.html).

## Species parameter tables

Simulation models in `medfate` require a data frame with species (taxon)
parameter values. The package includes a default data sets to be readily
used. The values of the parameter table were obtained from global trait
data bases, bibliographic searches, fit to empirical data or
expert-based guesses:

``` r

data("SpParamsMED") # For the Spanish forest inventory (including taxon groups)
```

A large number of parameters (columns) can be found in species parameter
tables. Not all parameters are needed for all models. You can find
parameter definitions in table `SpParamsDefinition`, which we reproduce
below:

| ParameterName | Definition | Type | Units | Strict | MinimumValue | MaximumValue |
|:---|:---|:---|:---|:---|---:|---:|
| Name | Plant names (species binomials, genus or other) used in vegetation data | String | NA | TRUE | NA | NA |
| SpIndex | Internal species codification (0,1,2,) | Integer | NA | TRUE | 0 | NA |
| AcceptedName | Accepted scientific name of a taxon (genus, species, subspecies or variety) used for parameterization | String | NA | FALSE | NA | NA |
| Species | Taxonomic species of accepted name | String | NA | FALSE | NA | NA |
| Genus | Taxonomic genus of accepted name | String | NA | TRUE | NA | NA |
| Family | Taxonomic family of accepted name | String | NA | TRUE | NA | NA |
| Order | Taxonomic order of accepted name | String | NA | TRUE | NA | NA |
| Group | Either “Gymnosperm” or “Angiosperm” | String | NA | TRUE | NA | NA |
| GrowthForm | Growth form: Either “Shrub”, “Tree” or “Tree/Shrub” | String | Categorical | TRUE | NA | NA |
| LifeForm | Raunkiaer life form | String | Categorical | TRUE | NA | NA |
| LeafShape | Broad/Needle/Linear/Scale/Spines/Succulent | String | Categorical | TRUE | NA | NA |
| LeafSize | Either “Small” (\< 225 mm), “Medium” (\> 225 mm & \< 2025 mm) or “Large” (\> 2025 mm) | String | Categorical | TRUE | NA | NA |
| PhenologyType | Leaf phenology type, either “evergreen” , “winter-deciduous” or “winter-semideciduous”. | String | Categorical | TRUE | NA | NA |
| SenescencePeriod | Period of senescence for evergreen plants, either whole-year, spring or autumn | String | Categorical | FALSE | NA | NA |
| GrowthPeriod | Period of primary growth for evergreen plants, either whole-year or spring | String | Categorical | FALSE | NA | NA |
| GrowthDeterminacy | Primary growth determinacy type, either determinate, indeterminate or intermediate | String | Categorical | FALSE | NA | NA |
| DispersalType | Dispersal type, either wind-dispersed or animal-dispersed | String | Categorical | TRUE | NA | NA |
| Hmed | Median plant height | Numeric | cm | TRUE | 0 | NA |
| Hmax | Maximum plant height | Numeric | cm | TRUE | 0 | NA |
| Dmax | Maximum tree diameter | Numeric | cm | FALSE | 0 | NA |
| Z50 | Depth corresponding to 50% of fine roots | Numeric | mm | FALSE | 0 | NA |
| Z95 | Depth corresponding to 95% of fine roots | Numeric | mm | TRUE | 0 | NA |
| fHDmin | Minimum value of height-diameter ratio | Numeric | NA | FALSE | 0 | NA |
| fHDmax | Maximum value of height-diameter ratio | Numeric | NA | FALSE | 0 | NA |
| a_ash | Allometric coefficient for shrub area as function of height | Numeric | NA | FALSE | NA | NA |
| b_ash | Allometric coefficient for shrub area as function of height | Numeric | NA | FALSE | NA | NA |
| a_bsh | Allometric coefficient for fine fuel shrub biomass (dry weight) | Numeric | NA | FALSE | NA | NA |
| b_bsh | Allometric coefficient for fine fuel shrub biomass (dry weight) | Numeric | NA | FALSE | NA | NA |
| a_btsh | Allometric coefficient for total fuel shrub biomass (dry weight) | Numeric | NA | FALSE | NA | NA |
| b_btsh | Allometric coefficient for total fuel shrub biomass (dry weight) | Numeric | NA | FALSE | NA | NA |
| cr | Proportion of total height corresponding to the crown (i.e. Crown length divided by total height) | Numeric | \[0-1\] | FALSE | 0 | 1 |
| BTsh | Shrub bark thickness | Numeric | mm | FALSE | 0 | NA |
| a_fbt | Regression coefficient for tree foliar biomass | Numeric | NA | FALSE | NA | NA |
| b_fbt | Regression coefficient for tree foliar biomass | Numeric | NA | FALSE | NA | NA |
| c_fbt | Regression coefficient for tree foliar biomass | Numeric | NA | FALSE | NA | NA |
| a_cr | Regression coefficient for crown ratio | Numeric | NA | FALSE | NA | NA |
| b_1cr | Regression coefficient for crown ratio | Numeric | NA | FALSE | NA | NA |
| b_2cr | Regression coefficient for crown ratio | Numeric | NA | FALSE | NA | NA |
| b_3cr | Regression coefficient for crown ratio | Numeric | NA | FALSE | NA | NA |
| c_1cr | Regression coefficient for crown ratio | Numeric | NA | FALSE | NA | NA |
| c_2cr | Regression coefficient for crown ratio | Numeric | NA | FALSE | NA | NA |
| a_cw | Regression coefficient for crown width | Numeric | NA | FALSE | NA | NA |
| b_cw | Regression coefficient for crown width | Numeric | NA | FALSE | NA | NA |
| a_bt | Regression coefficient for bark thickness (mm) as function of DBH (cm) | Numeric | NA | FALSE | NA | NA |
| b_bt | Regression coefficient for bark thickness (mm) as function of DBH (cm) | Numeric | NA | FALSE | NA | NA |
| LeafDuration | Duration of leaves in year | Numeric | years | FALSE | 0 | NA |
| BudFormationDays | Number of days required to complete bud formation | Integer | days | FALSE | 0 | NA |
| t0gdd | Date to start the accumulation of degree days | Numeric | days | FALSE | 0 | 365 |
| Sgdd | Degree days for leaf budburst | Numeric | Degrees C | FALSE | 0 | NA |
| Tbgdd | Base temperature for the calculation of degree days to leaf budburst | Numeric | Degrees C | FALSE | NA | NA |
| Ugdd | Degree days to complete leaf unfolding after budburst has occurred | Numeric | Degrees C | FALSE | 0 | NA |
| Ssen | Degree days corresponding to senescence | Numeric | Degrees C | FALSE | 0 | NA |
| Phsen | Photoperiod corresponding to start counting senescence | Numeric | hours | FALSE | 0 | NA |
| Tbsen | Base temperature for the calculation of degree days to senescence | Numeric | Degrees C | FALSE | NA | NA |
| xsen | Discrete values, to allow for any absent/proportional/more than proportional effects of temperature on senescence | Integer | {0,1,2} | FALSE | 0 | 2 |
| ysen | Discrete values, to allow for any absent/proportional/more than proportional effects of photoperiod on senescence | Integer | {0,1,2} | FALSE | 0 | 2 |
| Fsen | Degree days corresponding to leaf fall | Numeric | Degrees C | FALSE | 0 | NA |
| LeafPLCCrit | Critical proportion loss of conductance associated with cavitation-induced leaf senescence | Numeric | \[0,1\] | FALSE | 0 | 1 |
| BudPLCCrit | Critical proportion loss of conductance associated with cavitation-induced bud (branch) senescence | Numeric | \[0,1\] | FALSE | 0 | 1 |
| LeafTSCrit | Critical temperature associated to heat-induced leaf senescence | Numeric | Degrees C | FALSE | NA | NA |
| SLA | Specificleafarea(mm2/mg=m2/kg) | Numeric | m2/kg | FALSE | 0 | NA |
| LeafDensity | Density of leaf tissue (dry weight over volume) | Numeric | g/cm3 | FALSE | 0 | NA |
| WoodDensity | Wood tissue density (at 0% humidity!) | Numeric | g/cm3 | FALSE | 0 | NA |
| FineRootDensity | Density of fine root tissue (dry weight over volume). | Numeric | g/cm3 | FALSE | 0 | NA |
| conduit2sapwood | Proportion of sapwood corresponding to conducive elements (vessels or tracheids) as opposed to parenchymatic tissue. | Numeric | \[0,1\] | FALSE | 0 | 1 |
| r635 | Ratio of foliar (photosynthetic) + small branches (\<6.35 mm) dry biomass to foliar (photosynthetic) dry biomass | Numeric | \>=1 | FALSE | 1 | NA |
| pDead | Proportion of total fine fuels that are dead | Numeric | \[0,1\] | FALSE | 0 | 1 |
| Al2As | Leaf area to sapwood area ratio | Numeric | m2 / m2 | FALSE | 0 | NA |
| Ar2Al | Root area to leaf area ratio | Numeric | m2 / m2 | FALSE | 0 | NA |
| LeafWidth | Leaf width | Numeric | cm | FALSE | 0 | NA |
| SRL | Specific root length | Numeric | cm/g | FALSE | 0 | NA |
| RLD | Fine root length density (density of root length per soil volume) | Numeric | cm/cm3 | FALSE | 0 | NA |
| maxFMC | Maximum fuel moisture (in percent of dry weight) | Numeric | % | FALSE | 0 | NA |
| minFMC | Minimum fuel moisture (in percent of dry weight) | Numeric | % | FALSE | 0 | NA |
| Ptlp | Leaf water potential at turgor loss point | Numeric | Mpa | FALSE | NA | 0 |
| LeafPI0 | Osmotic potential at full turgor of leaves | Numeric | Mpa | FALSE | NA | 0 |
| LeafEPS | Modulus of elasticity (capacity of the cell wall to resist changes in volume in response to changes in turgor) of leaves | Numeric | Mpa | FALSE | 0 | NA |
| LeafAF | Apoplastic fraction (proportion of water outside the living cells) in leaves | Numeric | \[0,1\] | FALSE | 0 | 1 |
| StemPI0 | Osmotic potential at full turgor of symplastic xylem tissue | Numeric | Mpa | FALSE | NA | 0 |
| StemEPS | Modulus of elasticity (capacity of the cell wall to resist changes in volume in response to changes in turgor) of symplastic xylem tissue | Numeric | Mpa | FALSE | 0 | NA |
| StemAF | Apoplastic fraction (proportion of water outside the living cells) in stem xylem | Numeric | \[0,1\] | FALSE | 0 | 1 |
| SAV | Surface-area-to-volume ratio of the small fuel (1h) fraction (leaves and branches \< 6.35mm) | Numeric | m2/m3 | FALSE | 0 | NA |
| HeatContent | High fuel heat content | Numeric | kJ/kg | FALSE | 0 | NA |
| LeafLigninPercent | Percent of lignin+cutin over dry weight in leaves | Numeric | % | FALSE | 0 | NA |
| WoodLigninPercent | Percent of lignin+cutin over dry weight in wood | Numeric | % | FALSE | 0 | NA |
| FineRootLigninPercent | Percent of lignin+cutin over dry weight in fine roots | Numeric | % | FALSE | 0 | NA |
| LeafAngle | The angle between the leaf plane and the horizontal plane (i.e. leaf zenith angle) | Numeric | degrees | FALSE | 0 | 90 |
| LeafAngleSD | Standard deviation of the leaf angle | Numeric | degrees | FALSE | 0 | NA |
| ClumpingIndex | Canopy clumping index | Numeric | \[0-1\] | FALSE | 0 | NA |
| gammaSWR | Reflectance (albedo) coefficient for SWR (gammaPAR is 0.8\*gammaSWR) | Numeric | unitless | FALSE | 0 | NA |
| alphaSWR | Absorbance coefficient for SWR (alphaPAR is alphaSWR\*1.35) | Numeric | unitless | FALSE | 0 | NA |
| kPAR | Light extinction coeficient for PAR (extinction coefficient for SWR is kPAR/1.35) | Numeric | unitless | FALSE | 0 | NA |
| g | Canopy water storage capacity per LAI unit | Numeric | mm/LAI | FALSE | 0 | NA |
| Tmax_LAI | Empirical coefficient relating LAI with the ratio of maximum transpiration over potential evapotranspiration. | Numeric | NA | FALSE | NA | NA |
| Tmax_LAIsq | Empirical coefficient relating squared LAI with the ratio of maximum transpiration over potential evapotranspiration. | Numeric | NA | FALSE | NA | NA |
| Psi_Extract | Water potential corresponding to 50% reduction of transpiration | Numeric | MPa | FALSE | NA | 0 |
| Exp_Extract | Parameter of the Weibull function regulating transpiration reduction | Numeric | NA | FALSE | 0 | NA |
| WUE | Daily water use efficiency (gross photosynthesis over transpiration) under no light, water or CO2 limitations and VPD = 1kPa | Numeric | g C \* mm H2O-1 | FALSE | 0 | NA |
| WUE_par | Coefficient regulating the influence of % PAR on gross photosynthesis | Numeric | NA | FALSE | NA | NA |
| WUE_co2 | Coefficient regulating the influence of atmospheric CO2 concentration on gross photosynthesis | Numeric | NA | FALSE | NA | NA |
| WUE_vpd | Coefficient regulating the influence of vapor pressure deficit (VPD) on gross photosynthesis | Numeric | NA | FALSE | NA | NA |
| Gswmin | Minimum leaf conductance (cuticular+incomplete closure) at 20C | Numeric | mol H2O \* s-1 \* m-2 | FALSE | 0 | NA |
| Gswmax | Maximum stomatal conductance to water vapour | Numeric | mol H2O \* s-1 \* m-2 | FALSE | 0 | NA |
| Gsw_Toptim_Jarvis | Temperature corresponding to maximal stomatal conductance (Jarvis stomatal model) | Numeric | Degrees C | FALSE | NA | NA |
| Gsw_Tsens_Jarvis | Stomatal sensitivity to temperature (Jarvis stomatal model) | Numeric | NA | FALSE | NA | NA |
| Gsw_AC_slope_Baldocchi | Slope of the Gsw vs Ac/Cs relationship (Baldocchi model). | Numeric | mol H2O \* mmol CO2-1 | FALSE | 0 | NA |
| Gsw_P50_Baldocchi | Water potential causing 50% reduction in stomatal conductance (Baldocchi stomatal model) | Numeric | MPa | FALSE | NA | 0 |
| Gsw_slope_Baldocchi | Rate of decrease in stomatal conductance at Gsw_Baldocchi_P50 (Baldocchi stomatal model) | Numeric | %/MPa | FALSE | 0 | NA |
| VCleaf_kmax | Maximum whole-leaf hydraulic conductance | Numeric | mmol H2O \* s-1 \* m-2 \* MPa-1 | FALSE | 0 | NA |
| VCleaf_P12 | 12% of maximum conductance of the whole-leaf vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCleaf_P50 | 50% of maximum conductance of the whole-leaf vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCleaf_P88 | 88% of maximum conductance of the whole-leaf vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCleaf_slope | Slope of the rate of whole-leaf embolism increase at VCleaf_P50 | Numeric | %/MPa | FALSE | 0 | NA |
| VCleafapo_P12 | 12% of maximum conductance of the leaf apoplasm vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCleafapo_P50 | 50% of maximum conductance of the leaf apoplasm vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCleafapo_P88 | 88% of maximum conductance of the leaf apoplasm vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCleafapo_slope | Slope of the rate of leaf apoplasm embolism increase at VCleafapo_P50 | Numeric | %/MPa | FALSE | 0 | NA |
| Kmax_stemxylem | Maximum sapwood-specific hydraulic conductivity of stem xylem | Numeric | kg H2O \* s-1 \* m-1 \* Mpa-1 | FALSE | 0 | NA |
| VCstem_P12 | 12% of maximum conductance of the stem vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCstem_P50 | 50% of maximum conductance of the stem vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCstem_P88 | 88% of maximum conductance of the stem vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCstem_slope | Slope of the rate of stem embolism increase at VCstem_P50 | Numeric | %/MPa | FALSE | 0 | NA |
| Kmax_rootxylem | Maximum sapwood-specific hydraulic conductivity of root xylem | Numeric | kg H2O \* s-1 \* m-1 \* Mpa-1 | FALSE | 0 | NA |
| VCroot_P12 | 12% of maximum conductance of the root vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCroot_P50 | 50% of maximum conductance of the root vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCroot_P88 | 88% of maximum conductance of the root vulnerability curve | Numeric | MPa | FALSE | NA | 0 |
| VCroot_slope | Slope of the rate of root embolism increase at VCroot_P50 | Numeric | %/MPa | FALSE | 0 | NA |
| Vmax298 | Maximum Rubisco carboxilation rate | Numeric | mmol CO2 \* s-1\* m-2 | FALSE | 0 | NA |
| Jmax298 | Maximum rate of electron transport at 298K | Numeric | mmol electrons \* s-1 \* m-2 | FALSE | 0 | NA |
| Nleaf | Nitrogen mass per leaf dry mass | Numeric | mg N / g dry | FALSE | 0 | NA |
| Nsapwood | Nitrogen mass per sapwood dry mass | Numeric | mg N / g dry | FALSE | 0 | NA |
| Nfineroot | Nitrogen mass per fine root dry mass | Numeric | mg N / g dry | FALSE | 0 | NA |
| WoodC | Wood carbon content per dry mass | Numeric | g C / g dry | FALSE | 0 | NA |
| RERleaf | Maintenance respiration rates for leaves. | Numeric | g gluc \* g dry-1 \* day-1 | FALSE | 0 | NA |
| RERsapwood | Maintenance respiration rates for living cells of sapwood. | Numeric | g gluc \* g dry-1 \* day-1 | FALSE | 0 | NA |
| RERfineroot | Maintenance respiration rates for fine roots. | Numeric | g gluc \* g dry-1 \* day-1 | FALSE | 0 | NA |
| CCleaf | Leaf construction costs | Numeric | g gluc \* g dry-1 | FALSE | 0 | NA |
| CCsapwood | Sapwood construction costs | Numeric | g gluc \* g dry-1 | FALSE | 0 | NA |
| CCfineroot | Fine root construction costs | Numeric | g gluc \* g dry-1 | FALSE | 0 | NA |
| RGRleafmax | Maximum leaf growth rate relative to sapwood area | Numeric | m2/cm2/day | FALSE | 0 | NA |
| RGRsapwoodmax | Maximum sapwood growth rate relative to sapwood area (for shrubs) | Numeric | cm2/cm2/day | FALSE | 0 | NA |
| RGRcambiummax | Maximum sapwood growth rate relative to cambium perimeter (for trees) | Numeric | cm2/cm/day | FALSE | 0 | NA |
| RGRfinerootmax | Maximum fineroot relative growth rate | Numeric | g dry/g dry/day | FALSE | 0 | NA |
| RGRbud | Bud (potential leaf area) formation rate per leaf area growth | Numeric | m2/m2 | FALSE | 0 | NA |
| SRsapwood | Sapwood daily senescence rate | Numeric | Day-1 | FALSE | 0 | NA |
| SRfineroot | Fine root daily senescence rate | Numeric | Day-1 | FALSE | 0 | NA |
| RSSG | Minimum relative starch for sapwood growth | Numeric | \[0-1\] | FALSE | 0 | 1 |
| MortalityBaselineRate | Deterministic proportion or probability specifying the baseline reduction of cohort’s density occurring in a year | Numeric | Year-1 | FALSE | 0 | NA |
| SurvivalModelStep | Time step in years of the empirical survival model depending on stand basal area (e.g. 10) | Numeric | Year | FALSE | 0 | NA |
| SurvivalB0 | Intercept of the logistic baseline survival model depending on stand basal area | Numeric | NA | FALSE | NA | NA |
| SurvivalB1 | Slope of the logistic baseline survival model depending on stand basal area | Numeric | NA | FALSE | NA | NA |
| SeedProductionHeight | Minimum shrub height for seed production | Numeric | cm | FALSE | 0 | NA |
| SeedProductionDiameter | Minimum tree diameter for seed production | Numeric | cm | FALSE | 0 | NA |
| SeedMass | Seed dry mass | Numeric | mg | FALSE | 0 | NA |
| SeedLongevity | Seedbank average longevity | Numeric | yr | FALSE | 0 | NA |
| DispersalDistance | Distance parameter for dispersal kernel | Numeric | m | FALSE | 0 | NA |
| DispersalShape | Shape parameter for dispersal kernel | Numeric | NA | FALSE | NA | NA |
| ProbRecr | Probability of recruitment within the bioclimatic envelope | Numeric | \[0-1\] | FALSE | 0 | 1 |
| MinTempRecr | Minimum average temperature of the coldest month for successful recruitment | Numeric | Degrees C | FALSE | NA | NA |
| MinMoistureRecr | Minimum value of the moisture index (annual precipitation over annual PET) for successful recruitment | Numeric | unitless | FALSE | 0 | NA |
| MinFPARRecr | Minimum percentage of PAR at the ground level for successful recruitment | Numeric | % | FALSE | 0 | 100 |
| RecrAge | Age of recruiment | Numeric | yr | FALSE | 0 | NA |
| RecrTreeDBH | Recruitment tree (sapling) stem diameter at breast height | Numeric | cm | FALSE | 0 | NA |
| RecrTreeHeight | Recruitment tree (sapling) height | Numeric | cm | FALSE | 0 | NA |
| RecrShrubHeight | Recruitment shrub height | Numeric | cm | FALSE | 0 | NA |
| RecrTreeDensity | Recruitment tree (sapling) density | Numeric | ind/ha | FALSE | 0 | NA |
| RecrShrubCover | Recruitment shrub cover | Numeric | % | FALSE | 0 | 100 |
| RespFire | Probability of resprouting after fire disturbance | Numeric | \[0-1\] | FALSE | 0 | 1 |
| RespDist | Probability of resprouting after undefined disturbance (typically desiccation) | Numeric | \[0-1\] | FALSE | 0 | 1 |
| RespClip | Probability of resprouting after clipping | Numeric | \[0-1\] | FALSE | 0 | 1 |
| IngrowthTreeDensity | Tree density when reaching DBH of ingrowth | Numeric | ind/ha | FALSE | 0 | NA |
| IngrowthTreeDBH | Tree DBH of ingrowth (typically 7.5 cm) | Numeric | cm | FALSE | 0 | NA |

In order to understand the role of parameters in the model, you should
read the details of model design and formulation included in the
[**medfatebook**](https://emf-creaf.github.io/medfatebook/index.html).
Details regarding how the species parameter tables are build can be
found in
[**traits4models**](https://emf-creaf.github.io/traits4models/index.html).

## Vegetation

### Forest objects

Models included in `medfate` were primarily designed to be ran on
**forest inventory plots**. In this kind of data, the vegetation of a
sampled area is often described by several records of plants (trees,
shrubs and herbs) along with their size and species identity. Forest
plots in `medfate` are assumed to be in a data structure that follows
closely the Spanish national forest inventory, but is simple enough to
so that other forest sampling schemes can be mapped onto it.

Each forest plot is represented in an object of class `forest`, a list
that contains several elements. Among them, the most important items are
two data frames, `treeData` (for trees) and `shrubData` (for shrubs):

``` r

data(exampleforest)
exampleforest
```

    ## $treeData
    ##            Species   DBH Height   N Z50  Z95
    ## 1 Pinus halepensis 37.55    800 168 100  300
    ## 2     Quercus ilex 14.60    660 384 300 1000
    ## 
    ## $shrubData
    ##             Species Height Cover Z50  Z95
    ## 1 Quercus coccifera     80  3.75 200 1000
    ## 
    ## attr(,"class")
    ## [1] "forest" "list"

Trees are expected to be primarily described in terms of species,
diameter (DBH; cm) and height (cm), whereas shrubs are described in
terms of species, percent cover (%) and mean height (cm). Root
distribution has to be specified for both growth forms, in terms of the
depths (mm) corresponding to 50% and 95% of cumulative fine root
distribution. Functions are provided in the package to map variables in
user data frames into tables `treeData` and `shrubData`. Information
about the herb layer may be either absent, defined in a table `herbData`
(analogous to `shrubData`) or included in an aggregated way
(i.e. without distinguishing cohorts).

While the former example illustrates the standard structure of a
`forest` object, users may use an alternative description, based on leaf
area index and crown ratio of woody cohorts and the herb layer:

``` r

data(exampleforest2)
exampleforest2
```

    ## $treeData
    ##            Species DBH Height  N Z50  Z95 LAI CrownRatio
    ## 1 Pinus halepensis  NA    800 NA 100  300 0.8       0.66
    ## 2     Quercus ilex  NA    660 NA 300 1000 0.5       0.60
    ## 
    ## $shrubData
    ##             Species Height Cover Z50  Z95  LAI CrownRatio
    ## 1 Quercus coccifera     80    NA 200 1000 0.03        0.8
    ## 
    ## $herbLAI
    ## [1] 0.25
    ## 
    ## attr(,"class")
    ## [1] "forest" "list"

This alternative `forest` form is suitable for water balance
simulations, but does not allow simulating forest dynamics.

### Single-cohort forests

Although `medfate` has been designed to perform simulations on
multi-cohort forests, it can also handle simulations where vegetation is
described using a single cohort. Functions
[`tree2forest()`](https://emf-creaf.github.io/medfate/reference/tree2forest.md)
and
[`shrub2forest()`](https://emf-creaf.github.io/medfate/reference/tree2forest.md)
allow defining single-cohort forests from attributes. For example a holm
oak (*Quercus ilex*) forest of 4-m height and having a leaf area index
of $`2\, m^2\cdot m^{-2}`$ can be defined using:

``` r

oak_forest <-tree2forest("Quercus ilex", Height= 400, LAI = 2)
```

The function will return a `forest` object where most attributes are
empty:

``` r

oak_forest
```

    ## $treeData
    ##        Species DBH Height  N Z50 Z95 LAI
    ## 1 Quercus ilex  NA    400 NA  NA  NA   2
    ## 
    ## $shrubData
    ## [1] Species Height  Cover   Z50     Z95    
    ## <0 rows> (or 0-length row.names)
    ## 
    ## attr(,"class")
    ## [1] "forest" "list"

Since density and diameter have not been provided, simulations in this
case will be restricted to water balance. Moreover, note that when
defining single-cohort forests all possible interactions with
functionally distinct plants are neglected.

### Summaries and vertical profiles

We can obtain a summary of the forest object using function
[`summary()`](https://rdrr.io/r/base/summary.html), which requires the
table of species parameters:

``` r

summary(exampleforest, SpParamsMED)
```

    ## Tree BA (m2/ha): 25.0333016  adult trees: 25.0333016  saplings: 0 
    ## Density (ind/ha) adult trees: 552  saplings: 0  shrubs (estimated): 749.4923076 
    ## Cover (%) adult trees: 100  saplings: 0  shrubs: 3.75  herbs: 0 
    ## LAI (m2/m2) total: 1.4977163  adult trees: 1.4449762  saplings: 0  shrubs: 0.0527401  herbs: 0  mistletoe: 0 
    ## Fuel loading (kg/m2) total: 0.5423816  adult trees: 0.5255004  saplings: 0  shrubs: 0.0168812  herbs: 0 
    ## PAR ground (%): 45.7239003  SWR ground (%): 56.0085428

Function [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
`forest` objects allows displaying vertical profiles of several forest
properties. For example, leaf area distribution can be examined using:

``` r

plot(exampleforest, SpParamsMED, type = "LeafAreaDensity", 
     byCohorts = FALSE)
```

![Leaf area density
plot](UnderstandingInputs_files/figure-html/unnamed-chunk-9-1.png)
Similarly, we can visually inspect the distribution of fine roots for
each cohort of a`forest` object using:

``` r

plot(exampleforest, SpParamsMED, type = "RootDistribution")
```

![Fine root
distribution](UnderstandingInputs_files/figure-html/unnamed-chunk-10-1.png)

## Soils

### Soil physical description

Simulation models in `medfate` require information on the physical
attributes of soil, namely soil depth, texture, bulk density and rock
fragment content. Soil physical attributes can be initialized to default
values, for a given number of layers, using function
[`defaultSoilParams()`](https://emf-creaf.github.io/medfate/reference/defaultSoilParams.md):

``` r

spar <- defaultSoilParams(4)
print(spar)
```

    ##   widths clay sand om nitrogen ph  bd rfc
    ## 1    300   25   25 NA       NA NA 1.5  25
    ## 2    700   25   25 NA       NA NA 1.5  45
    ## 3   1000   25   25 NA       NA NA 1.5  75
    ## 4   2000   25   25 NA       NA NA 1.5  95

where `widths` are soil layer widths in mm; `clay` and `sand` are the
percentage of clay and sand, in percent of dry weight, `om` stands for
organic matter, `bd` is bulk density (in $`g \cdot cm^{-3}`$) and `rfc`
the percentage of rock fragments. Because soil properties vary strongly
at fine spatial scales, ideally soil physical attributes should be
measured on samples taken at the forest stand to be simulated. For those
users lacking such data, soil properties are available via
SoilGrids.org.

### Initialized soil object

Simulations need additional soil parameters and state variables. The
soil input for simulations is an object of class `soil` (also a data
frame) that is created using a function with the same name:

``` r

examplesoil <- soil(spar)
class(examplesoil)
```

    ## [1] "soil"       "data.frame"

In addition to the physical soil description, this object contains soil
parameters and state variables needed for soil water balance
simulations:

``` r

examplesoil
```

    ##   widths sand clay      usda om nitrogen ph  bd rfc  macro     Ksat VG_alpha
    ## 1    300   25   25 Silt loam NA       NA NA 1.5  25 0.0485 5401.471 89.16112
    ## 2    700   25   25 Silt loam NA       NA NA 1.5  45 0.0485 5401.471 89.16112
    ## 3   1000   25   25 Silt loam NA       NA NA 1.5  75 0.0485 5401.471 89.16112
    ## 4   2000   25   25 Silt loam NA       NA NA 1.5  95 0.0485 5401.471 89.16112
    ##       VG_n VG_theta_res VG_theta_sat W Temp
    ## 1 1.303861        0.041     0.423715 1   NA
    ## 2 1.303861        0.041     0.423715 1   NA
    ## 3 1.303861        0.041     0.423715 1   NA
    ## 4 1.303861        0.041     0.423715 1   NA

For example, `macro` specifies the macroporosity of each layer. The
meaning of all elements in the soil object can be found in the help page
for function
[`soil()`](https://emf-creaf.github.io/medfate/reference/soil.md).

At any time, one can show the characteristics and status of the soil
object using its `summary` function:

``` r

summary(examplesoil, model = "SX")
```

    ## Soil depth (mm): 4000 
    ## 
    ## Layer  1  [ 0  to  300 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 25 macroporosity (%): 5 
    ##     Theta WP (%): 14 Theta FC (%): 30 Theta SAT (%): 49 Theta current (%) 30 
    ##     Vol. WP (mm): 32 Vol. FC (mm): 68 Vol. SAT (mm): 111 Vol. current (mm): 68 
    ##     Temperature (Celsius): NA 
    ## 
    ## Layer  2  [ 300  to  1000 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 45 macroporosity (%): 5 
    ##     Theta WP (%): 14 Theta FC (%): 30 Theta SAT (%): 49 Theta current (%) 30 
    ##     Vol. WP (mm): 55 Vol. FC (mm): 117 Vol. SAT (mm): 190 Vol. current (mm): 117 
    ##     Temperature (Celsius): NA 
    ## 
    ## Layer  3  [ 1000  to  2000 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 75 macroporosity (%): 5 
    ##     Theta WP (%): 14 Theta FC (%): 30 Theta SAT (%): 49 Theta current (%) 30 
    ##     Vol. WP (mm): 36 Vol. FC (mm): 76 Vol. SAT (mm): 123 Vol. current (mm): 76 
    ##     Temperature (Celsius): NA 
    ## 
    ## Layer  4  [ 2000  to  4000 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 95 macroporosity (%): 5 
    ##     Theta WP (%): 14 Theta FC (%): 30 Theta SAT (%): 49 Theta current (%) 30 
    ##     Vol. WP (mm): 14 Vol. FC (mm): 30 Vol. SAT (mm): 49 Vol. current (mm): 30 
    ##     Temperature (Celsius): NA 
    ## 
    ## Total soil saturated capacity (mm): 473 
    ## Total soil water holding capacity (mm): 291 
    ## Total soil extractable water (mm): 183 
    ## Total soil current Volume (mm): 291 
    ## Saturated water depth (mm): NA

Importantly, the soil object is used to store the degree of moisture of
each soil layer. In particular, element `W` contains the state variable
that represents moisture content - the proportion of moisture **relative
to field capacity** - which is normally initialized to 1 for each layer:

``` r

examplesoil$W
```

    ## [1] 1 1 1 1

Advanced soil plant energy and water balance modelling requires
considering the temperature of soil. Hence, `Temp` contains the
temperature (in degrees) of soil layers:

``` r

examplesoil$Temp
```

    ## [1] NA NA NA NA

Soil layer temperatures are initialized to missing values, so that at
the first time step they will be set to atmospheric temperature. While
simple water balance modeling can be run using either Saxton’s or Van
Genuchten’s equations as water retention curves, Van Genuchten’s model
is forced for advanced modelling.

Users can skip the call function
[`soil()`](https://emf-creaf.github.io/medfate/reference/soil.md) when
creating input objects for simulations (see below).

### Water retention curves

The modelled moisture content of the soil depends on the **water
retention curve** used to represent the relationship between soil
volumetric water content ($`\theta`$; %) and soil water potential
($`\Psi`$; MPa). By default the Saxton (`model = "SX"`) equations are
used to model the water retention curve, but the user may choose to
follow Van Genuchten - Mualem equations, which will give slightly
different values for the same texture:

``` r

summary(examplesoil, model="VG")
```

    ## Soil depth (mm): 4000 
    ## 
    ## Layer  1  [ 0  to  300 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 25 macroporosity (%): 5 
    ##     Theta WP (%): 13 Theta FC (%): 30 Theta SAT (%): 42 Theta current (%) 30 
    ##     Vol. WP (mm): 29 Vol. FC (mm): 68 Vol. SAT (mm): 95 Vol. current (mm): 68 
    ##     Temperature (Celsius): NA 
    ## 
    ## Layer  2  [ 300  to  1000 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 45 macroporosity (%): 5 
    ##     Theta WP (%): 13 Theta FC (%): 30 Theta SAT (%): 42 Theta current (%) 30 
    ##     Vol. WP (mm): 49 Vol. FC (mm): 117 Vol. SAT (mm): 163 Vol. current (mm): 117 
    ##     Temperature (Celsius): NA 
    ## 
    ## Layer  3  [ 1000  to  2000 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 75 macroporosity (%): 5 
    ##     Theta WP (%): 13 Theta FC (%): 30 Theta SAT (%): 42 Theta current (%) 30 
    ##     Vol. WP (mm): 32 Vol. FC (mm): 76 Vol. SAT (mm): 106 Vol. current (mm): 76 
    ##     Temperature (Celsius): NA 
    ## 
    ## Layer  4  [ 2000  to  4000 mm ] 
    ##     clay (%): 25 silt (%): 50 sand (%): 25  usda: Silt loam 
    ##     organic matter (%): NA nitrogen (g/kg): NA ph (0-14): NA 
    ##     rock fragment content (%): 95 macroporosity (%): 5 
    ##     Theta WP (%): 13 Theta FC (%): 30 Theta SAT (%): 42 Theta current (%) 30 
    ##     Vol. WP (mm): 13 Vol. FC (mm): 30 Vol. SAT (mm): 42 Vol. current (mm): 30 
    ##     Temperature (Celsius): NA 
    ## 
    ## Total soil saturated capacity (mm): 407 
    ## Total soil water holding capacity (mm): 291 
    ## Total soil extractable water (mm): 194 
    ## Total soil current Volume (mm): 291 
    ## Saturated water depth (mm): NA

While Saxton equations use texture and organic matter as inputs, the Van
Genuchten-Mualem equations need other parameters, which are estimated
using pedotransfer functions and their names start with `VG_` (two
alternative options are provided in function `soil` to estimate Van
Genuchten parameters). The following code calls function
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to illustrate
the difference between the two water retention models in this soil:

``` r

plot(examplesoil, model="both")
```

![Soil water
retention](UnderstandingInputs_files/figure-html/unnamed-chunk-18-1.png)

Low-level functions, such as
[`soil_psi2thetaSX()`](https://emf-creaf.github.io/medfate/reference/soil_texture.md)
and
[`soil_psi2thetaVG()`](https://emf-creaf.github.io/medfate/reference/soil_texture.md)
(and their counterparts
[`soil_theta2psiSX()`](https://emf-creaf.github.io/medfate/reference/soil_texture.md)
and
[`soil_theta2psiVG()`](https://emf-creaf.github.io/medfate/reference/soil_texture.md)),
can be used to calculate volumetric soil moisture from the water
potential (and viceversa) using the two models. When simulating soil
water balance, the user can choose among the two models (see `control`
parameters below).

## Meteorological forcing

All simulations in the package require daily weather inputs. The minimum
weather variables that are required are minimum/maximum temperature,
minimum/maximum relative humidity, precipitation and radiation. Among
them, minimum/maximum temperature and precipitation cannot contain
missing values, whereas the package can handle missing values in
radiation and minimum/maximum relative humidity. Other variables like
wind speed, atmospheric pressure or CO2 concentration are optional. Here
we show an example of meteorological forcing data.

``` r

data(examplemeteo)
head(examplemeteo)
```

    ##        dates MinTemperature MaxTemperature Precipitation MinRelativeHumidity
    ## 1 2001-01-01     -0.5934215       6.287950      4.869109            65.15411
    ## 2 2001-01-02     -2.3662458       4.569737      2.498292            57.43761
    ## 3 2001-01-03     -3.8541036       2.661951      0.000000            58.77432
    ## 4 2001-01-04     -1.8744860       3.097705      5.796973            66.84256
    ## 5 2001-01-05      0.3288287       7.551532      1.884401            62.97656
    ## 6 2001-01-06      0.5461322       7.186784     13.359801            74.25754
    ##   MaxRelativeHumidity Radiation WindSpeed
    ## 1           100.00000  12.89251  2.000000
    ## 2            94.71780  13.03079  7.662544
    ## 3            94.66823  16.90722  2.000000
    ## 4            95.80950  11.07275  2.000000
    ## 5           100.00000  13.45205  7.581347
    ## 6           100.00000  12.84841  6.570501

Simulation models in **medfate** have been designed to work along with
data generated from package
[meteoland](https://emf-creaf.github.io/meteoland/). The user is
strongly recommended to resort to this package to obtain suitable
weather input for medfate simulations.

## Simulation control

Apart from data inputs, the behaviour of simulation models can be
controlled using a set of global parameters. The default
parameterization is obtained using function
[`defaultControl()`](https://emf-creaf.github.io/medfate/reference/defaultControl.md):

``` r

control <- defaultControl()
names(control)
```

    ##   [1] "fillMissingRootParams"              "fillMissingSpParams"               
    ##   [3] "fillMissingWithGenusParams"         "verbose"                           
    ##   [5] "subdailyResults"                    "standResults"                      
    ##   [7] "soilResults"                        "soilPoolResults"                   
    ##   [9] "snowResults"                        "plantResults"                      
    ##  [11] "labileCarbonBalanceResults"         "plantStructureResults"             
    ##  [13] "growthMortalityResults"             "decompositionPoolResults"          
    ##  [15] "leafResults"                        "temperatureResults"                
    ##  [17] "fireHazardResults"                  "fireHazardStandardWind"            
    ##  [19] "fireHazardStandardDFMC"             "transpirationMode"                 
    ##  [21] "soilDomains"                        "rhizosphereOverlap"                
    ##  [23] "truncateRootDistribution"           "fullRhizosphereOverlapConductivity"
    ##  [25] "soilFunctions"                      "VG_PTF"                            
    ##  [27] "ndailysteps"                        "max_nsubsteps_soil"                
    ##  [29] "richards_tolerance"                 "defaultWindSpeed"                  
    ##  [31] "defaultCO2"                         "defaultRainfallIntensityPerMonth"  
    ##  [33] "leafPhenology"                      "bareSoilEvaporation"               
    ##  [35] "unlimitedSoilWater"                 "interceptionMode"                  
    ##  [37] "infiltrationMode"                   "infiltrationCorrection"            
    ##  [39] "verticalLayerSize"                  "windMeasurementHeight"             
    ##  [41] "stemCavitationRecovery"             "leafCavitationRecovery"            
    ##  [43] "lfmcComponent"                      "mistletoeParams"                   
    ##  [45] "defoliationParams"                  "hydraulicRedistributionFraction"   
    ##  [47] "nsubsteps_canopy"                   "taper"                             
    ##  [49] "multiLayerBalance"                  "leafConductanceEstimation"         
    ##  [51] "rootConductivityEstimation"         "sapFluidityVariation"              
    ##  [53] "TPhase_gmin"                        "Q10_1_gmin"                        
    ##  [55] "Q10_2_gmin"                         "tempGamma"                         
    ##  [57] "tempKc"                             "tempKo"                            
    ##  [59] "tempVmax"                           "tempJmax"                          
    ##  [61] "tempWUEBald"                        "rootRadialConductance"             
    ##  [63] "averageFracRhizosphereResistance"   "thermalCapacityLAI"                
    ##  [65] "boundaryLayerSize"                  "cavitationRecoveryMaximumRate"     
    ##  [67] "sunlitShade"                        "numericParams"                     
    ##  [69] "leafCavitationEffects"              "stemCavitationEffects"             
    ##  [71] "stomatalSubmodel"                   "plantCapacitance"                  
    ##  [73] "cavitationFlux"                     "leafCuticularTranspiration"        
    ##  [75] "stemCuticularTranspiration"         "C_SApoInit"                        
    ##  [77] "C_LApoInit"                         "k_SSym"                            
    ##  [79] "fractionLeafSymplasm"               "gs_NightFrac"                      
    ##  [81] "JarvisPAR"                          "fTRBToLeaf"                        
    ##  [83] "subdailyCarbonBalance"              "allowDessication"                  
    ##  [85] "allowStarvation"                    "sinkLimitation"                    
    ##  [87] "treeDynamics"                       "shrubDynamics"                     
    ##  [89] "herbDynamics"                       "allocationStrategy"                
    ##  [91] "phloemConductanceFactor"            "nonSugarConcentration"             
    ##  [93] "equilibriumOsmoticConcentration"    "minimumRelativeStarchForGrowth"    
    ##  [95] "constructionCosts"                  "senescenceRates"                   
    ##  [97] "maximumRelativeGrowthRates"         "organogenesisEfficiencyModulator"  
    ##  [99] "elongationEfficiencyModulator"      "mortalityMode"                     
    ## [101] "mortalityBaselineRate"              "mortalityRelativeSugarThreshold"   
    ## [103] "mortalityRWCThreshold"              "recrTreeDBH"                       
    ## [105] "recrTreeDensity"                    "ingrowthTreeDBH"                   
    ## [107] "ingrowthTreeDensity"                "decompositionAnnualBaseRates"      
    ## [109] "decompositionAnnualTurnoverRate"    "allowSeedBankDynamics"             
    ## [111] "allowRecruitment"                   "allowResprouting"                  
    ## [113] "maxResproutsPerStump"               "recruitmentMode"                   
    ## [115] "removeEmptyCohorts"                 "minimumTreeCohortDensity"          
    ## [117] "minimumShrubCohortCover"            "dynamicallyMergeCohorts"           
    ## [119] "keepCohortsWithObsID"               "seedRain"                          
    ## [121] "seedProductionTreeHeight"           "seedProductionShrubHeight"         
    ## [123] "probRecr"                           "minTempRecr"                       
    ## [125] "minMoistureRecr"                    "minFPARRecr"                       
    ## [127] "recrAge"                            "recrTreeHeight"                    
    ## [129] "recrShrubCover"                     "recrShrubHeight"

Control parameters should normally be left to their default value until
their effect on simulations is fully understood.

## Input objects for simulation functions

Simulation functions
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) and
[`growth()`](https://emf-creaf.github.io/medfate/reference/growth.md)
(and similar functions) require first combining forest, soil,
species-parameter and simulation control inputs into a single input
object (of class `spwbInput` or `growthInput`) that is then used as
input to the corresponding simulation function along with weather data.
The combination of vegetation, soil and control inputs is done via
functions
[`spwbInput()`](https://emf-creaf.github.io/medfate/reference/modelInput.md)
and
[`growthInput()`](https://emf-creaf.github.io/medfate/reference/modelInput.md).
While it requires one additional line of code, having this additional
step is handy because cohort-level parameters and state variables
initialized can then be modified by the user (or an automated
calibration algorithm) before calling the actual simulation functions.
The input objects for functions
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) and
[`growth()`](https://emf-creaf.github.io/medfate/reference/growth.md)
are presented in more detail in articles [*Basic water
balance*](https://emf-creaf.github.io/medfate/articles/runmodels/BasicWaterBalance.html)
and [*Forest
growth*](https://emf-creaf.github.io/medfate/articles/runmodels/ForestGrowth.html),
respectively.

Function
[`fordyn()`](https://emf-creaf.github.io/medfate/reference/fordyn.md) is
different from the other two simulation functions, in the sense that the
user enters forest, soil, species-parameter and simulation control
inputs directly into the simulation function (in fact,
[`fordyn()`](https://emf-creaf.github.io/medfate/reference/fordyn.md)
internally calls
[`growthInput()`](https://emf-creaf.github.io/medfate/reference/modelInput.md)
to initialize the input object to function
[`growth()`](https://emf-creaf.github.io/medfate/reference/growth.md)).
