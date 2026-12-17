# Thinning and recovery of resprouting species

## About this vignette

Many Mediterranean broadleaved species, such as holm oak (*Quercus
ilex*), resprout from the stump after being cut. The aim of this
vignette is to illustrate how function
[`fordyn()`](https://emf-creaf.github.io/medfate/reference/fordyn.md)
simulates the recovery of a holm oak stand after thinning, in terms of
**leaf area index** (LAI), **stem density** and **basal area**. We
address two questions:

1.  How much of the recovery is due to resprouting, and how much to the
    growth of the remaining trees?
2.  How does recovery depend on thinning intensity?

The reader is assumed to be familiar with vignette [*Forest
dynamics*](https://emf-creaf.github.io/medfate/articles/runmodels/ForestDynamics.html).

## How resprouting is simulated

When trees are cut,
[`fordyn()`](https://emf-creaf.github.io/medfate/reference/fordyn.md)
creates a new cohort of resprouting trees at the end of the year:

- **Stumps**. The density of the new cohort (`N`) is the density of cut
  trees multiplied by the species resprouting survival after clipping
  (parameter `RespClip`). An individual is therefore a *stump*, not a
  stem.
- **Resprouts**. Each stump has a diameter (`DBHStump`) and a number of
  stems (`NResprouts`) that is proportional to stump perimeter, up to
  `control$maxResproutsPerStump`, and to the square root of the
  proportion of light (PAR) reaching the ground under the remaining
  plants. Stumps therefore produce fewer resprouts when thinning is
  light. Resprouts have an initial diameter of 1 cm by default.
- **Resprouting vigour**. The square root of the proportion of light
  reaching the ground when the cohort is created is stored as
  `resproutingVigour` (in element `internalAllocation` of the growth
  input object) and kept for the life of the cohort. Stumps can support
  the leaf area of a tree of the stump diameter, multiplied by their
  vigour, which also limits their sapwood growth.
- **Self-thinning of resprouts**. The number of resprouts per stump
  decreases, by at most 1% per day, towards the ratio `DBHStump/DBH`
  multiplied by resprouting vigour. When resprouts reach the diameter of
  the stump, the cohort becomes a regular tree cohort.

As a result, *tree density* (trees and stumps) differs from *stem
density* (`N` x `NResprouts` in resprouting cohorts). Basal area is
calculated from stem density.

## Simulation set-up

### Stand, soil and weather

We define a pure holm oak stand with four diameter classes:

``` r

data(SpParamsMED)
oak_forest <- emptyforest(ntree = 4)
oak_forest$treeData$Species <- "Quercus ilex"
oak_forest$treeData$DBH <- c(7.5, 12.5, 17.5, 22.5)
oak_forest$treeData$Height <- c(500, 650, 780, 880)
oak_forest$treeData$N <- c(700, 600, 250, 80)
oak_forest$treeData$Z50 <- 300
oak_forest$treeData$Z95 <- 1500
summary(oak_forest, SpParamsMED)
```

    ## Tree BA (m2/ha): 19.6496825  adult trees: 19.6496825  saplings: 0 
    ## Density (ind/ha) adult trees: 1630  saplings: 0  shrubs (estimated): 0 
    ## Cover (%) adult trees: 100  saplings: 0  shrubs: 0  herbs: 0 
    ## LAI (m2/m2) total: 2.3202937  adult trees: 2.3202937  saplings: 0  shrubs: 0  herbs: 0  mistletoe: 0 
    ## Fuel loading (kg/m2) total: 0.7510172  adult trees: 0.7510172  saplings: 0  shrubs: 0  herbs: 0 
    ## PAR ground (%): 27.910659  SWR ground (%): 38.8561106

The resprouting survival of the species after clipping is:

``` r

species_parameter("Quercus ilex", SpParamsMED, "RespClip")
```

    ## [1] 0.96

We build a 40-year weather series by repeating the example year included
in the package. Differences between years are therefore due to stand
dynamics only:

``` r

data(examplemeteo)
n_years <- 40
dates <- seq(as.Date("2001-01-01"), as.Date(paste0(2000 + n_years, "-12-31")), by = "day")
day_of_year <- pmin(as.numeric(format(dates, "%j")), 365)
meteo <- examplemeteo[day_of_year, ]
meteo$dates <- dates
row.names(meteo) <- NULL
```

### Management

We use
[`defaultManagementFunction()`](https://emf-creaf.github.io/medfate/reference/defaultManagementFunction.md)
with a *systematic* thinning, which removes the same proportion of trees
from all diameter classes. To obtain a single intervention, the basal
area threshold is set to a low value, and the minimum interval between
thinning operations to a value longer than the simulation. The initial
value of `yearsSinceThinning` then determines the year of the
intervention:

``` r

thinning_step <- 5 # Thinning is done at the end of this year
thinning_args <- function(percent) {
  args <- defaultManagementArguments()
  args$thinning <- "systematic"
  args$thinningPerc <- percent # Percentage of basal area to be removed
  args$thinningThreshold <- 1
  args$minThinningInterval <- 1000
  args$yearsSinceThinning <- 1000 - (thinning_step - 1)
  args
}
```

### Simulation function

Recruitment from seeds is deactivated, so that all new stems come from
stumps:

``` r

simulate_stand <- function(percent = 0, resprouting = TRUE) {
  control <- defaultControl("Granier")
  control$verbose <- FALSE
  control$allowRecruitment <- FALSE
  control$allowSeedBankDynamics <- FALSE
  control$allowResprouting <- resprouting
  management_function <- NULL
  management_args <- NULL
  if (percent > 0) {
    management_function <- defaultManagementFunction
    management_args <- thinning_args(percent)
  }
  set.seed(1234) # The fall of snags is stochastic
  fordyn(oak_forest, defaultSoilParams(4), SpParamsMED, meteo, control,
         latitude = 41.82592, elevation = 100,
         management_function = management_function,
         management_args = management_args)
}
```

## Contribution of resprouting to recovery

We compare three simulations: an unmanaged stand, a stand where 50% of
basal area is removed, and the same thinning with resprouting
deactivated. The last one is not realistic for holm oak, but shows the
recovery due to the growth of remaining trees alone.

``` r

scenarios <- list(
  "Unmanaged" = simulate_stand(),
  "Thinned, resprouting" = simulate_stand(50),
  "Thinned, no resprouting" = simulate_stand(50, resprouting = FALSE)
)
```

The trees cut were:

``` r

fd_thin <- scenarios[["Thinned, resprouting"]]
fd_thin$CutTreeTable[, c("Step", "Year", "Species", "DBH", "Height", "N")]
```

    ##   Step Year      Species       DBH   Height        N
    ## 1    5 2005 Quercus ilex  8.127308 519.4159 348.8231
    ## 2    5 2005 Quercus ilex 13.155971 662.0788 298.9912
    ## 3    5 2005 Quercus ilex 18.236070 787.4324 124.5797
    ## 4    5 2005 Quercus ilex 23.301567 885.1234  39.8655

and the resprouting cohort that originates from their stumps, just after
thinning and at later stages, is:

``` r

resprouts <- subset(fd_thin$TreeTable, !is.na(DBHStump))
subset(resprouts, Step %in% (thinning_step + c(0, 1, 5, 15, 35)))[
  , c("Step", "Cohort", "N", "DBH", "Height", "DBHStump", "NResprouts")]
```

    ##     Step Cohort        N      DBH   Height DBHStump NResprouts
    ## 25     5 T5_179 779.7692 1.000000 160.0000 13.02806  46.257573
    ## 30     6 T5_179 779.4792 1.009743 160.4427 13.02806   8.791074
    ## 50    10 T5_179 778.2909 1.421755 179.9516 13.02806   6.243496
    ## 100   20 T5_179 774.8090 2.658690 237.3047 13.02806   3.338758
    ## 200   40 T5_179 765.2157 5.202550 350.5027 13.02806   1.706225

In all figures, the dashed line indicates the thinning, at the end of
year 5. Stem density and basal area are recorded at the end of each
year, so that values of year 5 are those just after thinning, whereas
August LAI of the same year corresponds to the stand before thinning.

### Leaf area index

![August LAI over time for the three
scenarios](ThinningResprouting_files/figure-html/lai-1.png)

With resprouting, August LAI increases fast during the first two years,
because the established root system and the starch reserves of stumps
support a fast development of leaf area, and slowly afterwards, because
resprouting vigour was limited by the shade of remaining trees. The
value before thinning is recovered after 13 years. Without resprouting,
it reaches 2.1 at the end of the simulation, compared to 2.4 before
thinning.

Daily values show the years around the intervention in more detail:

![Daily LAI in the years around the
thinning](ThinningResprouting_files/figure-html/lai_daily-1.png)

Thinning removes half of the LAI at the end of the year. Resprouts start
without leaves and develop most of their leaf area during the first two
growing seasons.

### Stem density

![Stem density over time for the three scenarios, in logarithmic
scale](ThinningResprouting_files/figure-html/stems-1.png)

Resprouting increases stem density to 36,900 stems/ha just after
thinning. Self-thinning reduces it to 7,700 stems/ha in one year, and
more slowly afterwards, as the decrease depends on the diameter growth
of resprouts. At the end of the simulation there are 2,100 stems/ha,
compared to 1,600 stems/ha in the unmanaged stand. Tree density, which
counts stumps, hardly changes:

| Year | Trees and stumps (ind./ha) | Stems (stems/ha) | Basal area (m2/ha) |
|-----:|---------------------------:|-----------------:|-------------------:|
|    4 |                      1,626 |            1,626 |               21.3 |
|    5 |                      1,592 |           36,882 |               13.7 |
|    6 |                      1,591 |            7,664 |               11.6 |
|   15 |                      1,586 |            4,231 |               14.3 |
|   40 |                      1,562 |            2,103 |               22.6 |

### Basal area

![Stand basal area over time for the three
scenarios](ThinningResprouting_files/figure-html/ba-1.png)

Basal area increases steadily after thinning, without the fast initial
phase of LAI. With resprouting, the value before thinning is recovered
after 31 years; without resprouting, it is not recovered during the
simulation.

The basal area just after thinning includes all the resprouts created,
each with a diameter of 1 cm. The decrease during the following year
corresponds to the self-thinning of resprouts, not to the mortality of
remaining trees.

### Remaining trees and resprouts

The following figure splits LAI and basal area of the thinned stand with
resprouting between the two components of the stand:

![LAI and basal area of resprouts and remaining trees after
thinning](ThinningResprouting_files/figure-html/components-1.png)

At the end of the simulation, resprouts represent 26% of LAI but 12% of
basal area.

## Effect of thinning intensity

We now compare thinning intensities from 25% to 100% of basal area. The
last one corresponds to a coppice clear-cut, where all regrowth comes
from stumps.

``` r

intensities <- list(
  "25%" = simulate_stand(25),
  "50%" = fd_thin,
  "75%" = simulate_stand(75),
  "100%" = simulate_stand(100)
)
```

![August LAI, stem density and basal area for four thinning
intensities](ThinningResprouting_files/figure-html/intensity-1.png)

| Basal area removed | Years to recover LAI | Years to recover basal area | Final stem density (stems/ha) | Final basal area (m2/ha) |
|:---|---:|---:|---:|---:|
| 25% | 7 | 14 | 1,771 | 29.4 |
| 50% | 13 | 31 | 2,103 | 22.6 |
| 75% | 20 | Not recovered | 2,539 | 16.0 |
| 100% | 3 | Not recovered | 3,237 | 9.9 |

The recovery of LAI does not depend only on the amount of leaf area
removed. After the clear-cut, stumps are not shaded and their full
vigour results in a fast recovery, although LAI slowly decreases
afterwards. After partial thinning, remaining trees limit the vigour of
resprouts, so that LAI recovers slowly, especially when a large part of
the stand is removed but the remaining trees still shade the stumps. In
contrast, the time needed to recover basal area increases with thinning
intensity.

## Limitations

These simulations illustrate the behaviour of the model and are not a
prediction for a real stand:

- Weather is the same every year, without extreme droughts or climate
  change.
- Recruitment from seeds is deactivated.
- The browsing of resprouts is not considered, nor is the selection of
  resprouts, a common practice in coppices.
- The fast recovery of LAI results from allowing stumps to support the
  leaf area of a tree of the stump diameter, and to store starch in
  their whole section. It should be compared with observations before
  drawing conclusions on management.
