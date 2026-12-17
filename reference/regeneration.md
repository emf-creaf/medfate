# Plant regeneration

Functions to simulate annual plant regeneration from seed recruitment or
from resprouting

## Usage

``` r
regeneration_seedproduction(forest, SpParams, control)

regeneration_seedrefill(seedBank, refillSpecies, refillPercent = NULL)

regeneration_seedmortality(seedBank, SpParams, minPercent = 1)

regeneration_germination(forest, SpParams, control)

regeneration_seedlings_daily(
  forest,
  SpParams,
  control,
  growthResult,
  verbose = FALSE
)

regeneration_seedlings(
  forest,
  SpParams,
  control,
  minMonthTemp,
  moistureIndex,
  verbose = FALSE
)

regeneration_recruitment(
  forest,
  SpParams,
  control,
  minMonthTemp,
  moistureIndex,
  verbose = FALSE
)

regeneration_recruitment_daily(
  forest,
  SpParams,
  control,
  growthResult,
  verbose = FALSE
)

regeneration_resprouting(
  forest,
  internalMortality,
  SpParams,
  control,
  management_results = NULL
)
```

## Arguments

- forest:

  An object of class
  [`forest`](https://emf-creaf.github.io/medfate/reference/forest.md).

- SpParams:

  A data frame with species parameters (see
  [`SpParamsMED`](https://emf-creaf.github.io/medfate/reference/SpParams.md)
  and
  [`SpParamsDefinition`](https://emf-creaf.github.io/medfate/reference/SpParams.md)).

- control:

  A list with default control parameters (see
  [`defaultControl`](https://emf-creaf.github.io/medfate/reference/defaultControl.md)).

- seedBank:

  A data frame with columns 'Species' and 'Percent', describing a seed
  bank.

- refillSpecies:

  A string vector of species names corresponding to seed rain to refill
  seed bank.

- refillPercent:

  A numeric vector of indicating the percentage of seed bank refilling
  (if missing then seed bank is set to 100%).

- minPercent:

  A minimum percent of seed bank to retain entry in `seedBank` element
  of `forest`.

- growthResult:

  An object of class 'growth'.

- verbose:

  Boolean flag to indicate console output during calculations.

- minMonthTemp:

  Minimum month temperature.

- moistureIndex:

  Moisture index (annual precipitation over annual potential
  evapotranspiration).

- internalMortality:

  A data frame with mortality occurred in the last year of simulation.

- management_results:

  The result of calling a management function (see
  [`defaultManagementFunction`](https://emf-creaf.github.io/medfate/reference/defaultManagementFunction.md)).

## Value

- `regeneration_seedproduction` returns a list of species names

- `regeneration_seedrefill` and `regeneration_seedmortality` return a
  copy of the input `data.frame` object with an update seed bank.

- `regeneration_resprouting` and `regeneration_recruitment` return a new
  object of class
  [`forest`](https://emf-creaf.github.io/medfate/reference/forest.md)
  with the new plant cohorts.

## Details

- `regeneration_seedproduction` evaluates if reproductive individuals
  (i.e. sufficiently tall individuals) are present.

- `regeneration_seedrefill` fills seed bank of input `forest` object
  with seed rain.

- `regeneration_seedmortality` updates seed bank of input `forest`
  object according to annual seed mortality.

- `regeneration_recruitment` evaluates recruitment from the seed bank
  (or local seed production if seed bank is missing). Minimum month
  temperature and moisture index values are used to determine if
  recruitment was successful. Species also require a minimum amount of
  light at the ground level.

- `regeneration_resprouting` evaluates resprouting occurs after
  “mortality” from die-back (including drought- or pathogen-induced
  dessication), cutting or burning of the aerial part in a species with
  resprouting ability, but not after carbon starvation or baseline
  mortality (unspecific mortality causes). Resprouting tree cohorts have
  a density (`N`) equal to the number of surviving stumps, a stump
  diameter (`DBHStump`) equal to the diameter of the dead or cut trees
  (or their stump diameter, if they were already resprouts) and a number
  of resprouts per stump (`NResprouts`) that is proportional to stump
  perimeter (with a maximum given by control parameter
  `maxResproutsPerStump`) and to the square root of the proportion of
  photosynthetically active radiation (PAR) reaching the ground under
  the remaining plants (see
  [`light_PARground`](https://emf-creaf.github.io/medfate/reference/light_basic.md)),
  with a minimum of one resprout per stump. Resprout diameter is given
  by `RecrTreeDBH` and resprout height is the product of resprout
  diameter and a height-to-diameter ratio of 160 (for all species).

## See also

[`fordyn`](https://emf-creaf.github.io/medfate/reference/fordyn.md)

## Author

Miquel De Cáceres Ainsa, CREAF

## Examples

``` r
#Load example plot plant data
data(exampleforest)

#Default species parameterization
data(SpParamsMED)

#Initialize control parameters
control <- defaultControl("Granier")
control$recruitmentMode = "annual/deterministic" 

#Recruitment limits
plant_parameter(exampleforest, SpParamsMED, "MinTempRecr")
#>    T1_158    T2_179    S1_176 
#>  1.083300 -3.744526  1.669536 
plant_parameter(exampleforest, SpParamsMED, "MinMoistureRecr")
#>     T1_158     T2_179     S1_176 
#> 0.10154153 0.09657161 0.22301894 

#Compare seed recruitment outcomes
regeneration_recruitment(exampleforest, SpParamsMED, control, 0, 0.25)
#> $treeData
#> [1] Species DBH     Height  N       Z50     Z95     Z100    Age     ObsID  
#> <0 rows> (or 0-length row.names)
#> 
#> $shrubData
#> [1] Species Height  Cover   Z50     Z95     Z100    Age     ObsID  
#> <0 rows> (or 0-length row.names)
#> 
#> $seedlingBank
#>        Species  Percent Age      Z50  Z95 Z100
#> 1 Quercus ilex 3.005748   1 176.6991 1400   NA
#> 
#> attr(,"class")
#> [1] "forest" "list"  
regeneration_recruitment(exampleforest, SpParamsMED, control, 3, 0.25)
#> $treeData
#> [1] Species DBH     Height  N       Z50     Z95     Z100    Age     ObsID  
#> <0 rows> (or 0-length row.names)
#> 
#> $shrubData
#> [1] Species Height  Cover   Z50     Z95     Z100    Age     ObsID  
#> <0 rows> (or 0-length row.names)
#> 
#> $seedlingBank
#>             Species  Percent Age      Z50  Z95 Z100
#> 1  Pinus halepensis 2.473379   1 185.6251 1500   NA
#> 2      Quercus ilex 3.005748   1 176.6991 1400   NA
#> 3 Quercus coccifera 5.000000   1 667.5118 9000   NA
#> 
#> attr(,"class")
#> [1] "forest" "list"  
```
