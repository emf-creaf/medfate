# Sensitivity analysis and calibration

## About this vignette

The present document shows how to conduct a sensitivity analyses and
calibration exercises on the simulation models included in package
`medfate`. The document is written assuming that the user is
familiarized with the basic water balance model (i.e. function `spwb`).
The aim of the exercises presented here are:

1.  To determine which
    [`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)
    model parameters are more influential in determining stand
    transpiration and plant drought stress.
2.  To determine which model parameters are more influential to
    determine model fit to soil water content dynamics.
3.  To reduce the uncertainty in parameters determining fine root
    distribution, given an observed data set of soil water content
    dynamics.

As an example data set we will use here the same data sets provided to
illustrate simulation functions in **medfate**. We begin by loading the
package and the example forest data:

``` r

library(medfate)
```

    ## Package 'medfate' [ver. 5.3.0]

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

We also load the species parameter table and the example weather
dataset:

``` r

data(SpParamsMED)
data(examplemeteo)
```

## Preparing model inputs

We will focus on three species/cohorts of the example data set:

``` r

PH_coh = paste0("T1_", SpParamsMED$SpIndex[SpParamsMED$Name=="Pinus halepensis"])
QI_coh = paste0("T2_", SpParamsMED$SpIndex[SpParamsMED$Name=="Quercus ilex"])
QC_coh = paste0("S1_", SpParamsMED$SpIndex[SpParamsMED$Name=="Quercus coccifera"])
```

The data set consists of a forest with two tree species (*Pinus
halepensis*/T1_158 and *Quercus ilex*/T2_179) and one shrub species
(*Quercus coccifera*/S1_176 or Kermes oak).

We first define a soil with four layers (default values of texture, bulk
density and rock content) and the species input parameters for
simulation function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md):

``` r

examplesoil <- defaultSoilParams(4)
x1 <- spwbInput(exampleforest,examplesoil, SpParamsMED, control = defaultControl())
```

Although it is not necessary, we make an initial call to the model
([`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)) with
the default parameter settings:

``` r

S1<-spwb(x1, examplemeteo, latitude = 41.82592, elevation = 100)
```

    ## Initial plant water content (mm): 4.67289
    ## Initial soil water content (mm): 290.875
    ## Initial snowpack content (mm): 0
    ## Performing daily simulations
    ## 
    ##  [Year 2001]:............
    ## 
    ## Final plant water content (mm): 4.67119
    ## Final soil water content (mm): 276.182
    ## Final snowpack content (mm): 0
    ## Change in plant water content (mm): -0.00169593
    ## Plant water balance result (mm): -0.00169593
    ## Change in soil water content (mm): -14.693
    ## Soil water balance result (mm): -14.693
    ## Change in snowpack water content (mm): 0
    ## Snowpack water balance result (mm): -7.10543e-15
    ## Water balance components:
    ##   Precipitation (mm) 513 Rain (mm) 462 Snow (mm) 51
    ##   Interception (mm) 79 Net rainfall (mm) 383 Runon (mm) 0
    ##   Infiltration (mm) 413 Infiltration excess (mm) 21 Saturation excess (mm) 0 Capillarity rise (mm) 0
    ##   Soil evaporation (mm) 26  Herbaceous transpiration (mm) 0  Woody plant transpiration (mm) 235  Mistletoe transpiration (mm) 0
    ##   Plant extraction from soil (mm) 235  Plant water balance (mm) -0 Hydraulic redistribution (mm) 1
    ##   Runoff (mm) 21 Deep drainage (mm) 166

Function
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) will
be implicitly called multiple times in the sensitivity analyses and
calibration analyses that we will illustrate below.

## Sensitivity analysis

### Introduction and input factors

Model sensitivity analyses are used to investigate how variation in the
output of a numerical model can be attributed to variations of its
*input factors*. Input factors are elements that can be changed before
model execution and may affect its output. They can be model parameters,
initial values of state variables, boundary conditions or the input
forcing data (Pianosi et al. 2016).

According to Saltelli et al. (2016), there are three main purposes of
sensitivity analyses:

- *Ranking* aims at generating the ranking of the input factors
  according to their relative contribution to the output variability.
- *Screening* aims at identifying the input factors, if any, which have
  a negligible influence on the output variability.
- *Mapping* aims at determining the region of the input variability
  space that produces significant output values.

Here we will mostly interested in ranking parameters according to
different objectives. We will take as input factors three plant traits
(leaf area index, fine root distribution and the water potential
corresponding to a reduction in plant conductance) in the three plant
cohorts (species), and two soil factors (the rock fragment content of
soil layer 1 and 2). In total, eleven model parameters will be studied.
The following shows the initial values for plant trait parameters:

``` r

x1$above$LAI_live
```

    ## [1] 0.82389823 0.62107792 0.05274013

``` r

x1$below$Z50
```

    ## [1] 100 300 200

``` r

x1$paramsTransp$Psi_Extract
```

    ## [1] -0.9218219 -1.9726871 -1.5755945

``` r

x1$soil$rfc[1:2]
```

    ## [1] 25 45

In the following code we define a vector of parameter names (using
naming rules of function
[`modifyInputParams()`](https://emf-creaf.github.io/medfate/reference/modifyParams.md))
as well as the input variability space, defined by the minimum and
maximum parameter values:

``` r

#Parameter names of interest
parNames = c(paste0(PH_coh,"/LAI_live"), paste0(QI_coh,"/LAI_live"), paste0(QC_coh,"/LAI_live"),
             paste0(PH_coh,"/Z50"), paste0(QI_coh,"/Z50"), paste0(QC_coh,"/Z50"),
             paste0(PH_coh,"/Psi_Extract"), paste0(QI_coh,"/Psi_Extract"), paste0(QC_coh,"/Psi_Extract"),
             "rfc@1", "rfc@2")
parNames
```

    ##  [1] "T1_158/LAI_live"    "T2_179/LAI_live"    "S1_176/LAI_live"   
    ##  [4] "T1_158/Z50"         "T2_179/Z50"         "S1_176/Z50"        
    ##  [7] "T1_158/Psi_Extract" "T2_179/Psi_Extract" "S1_176/Psi_Extract"
    ## [10] "rfc@1"              "rfc@2"

``` r

#Parameter minimum and maximum values
parMin = c(0.1,0.1,0.1,
           100,100,50,
           -5,-5,-5,
           25,25)
parMax = c(2,2,2,
           500,500,300,
           -1,-1,-1,
           75,75)
```

### Model output functions

In sensitivity analyses, model output is summarized into a single
variable whose variation is to be analyzed. Pianosi et al. (2016)
distinguish two types of model output functions:

- *objective functions* (also called loss or cost functions), which are
  measures of model performance calculated by comparison of modelled and
  observed variables.
- *prediction functions*, which are scalar values that are provided to
  the model-user for their practical use, and that can be computed even
  in the absence of observations.

Here we will use examples of both kinds. First, we define a function
that, given a simulation result, calculates total transpiration (mm)
over the simulated period (one year):

``` r

sf_transp<-function(x) {sum(x$WaterBalance$Transpiration, na.rm=TRUE)}
sf_transp(S1)
```

    ## [1] 234.8147

Another prediction function can focus on plant drought stress. We define
a function that, given a simulation result, calculates the average
drought stress of plants (measured using the water stress index) over
the simulated period:

``` r

sf_stress<-function(x) {
  lai <- x$spwbInput$above$LAI_live
  lai_p <- lai/sum(lai)
  stress <- droughtStress(x, index="WSI", draw = F)
  mean(sweep(stress,2, lai_p, "*"), na.rm=T)
}
sf_stress(S1)
```

    ## [1] 3.341559

Sensitivity analysis requires model output functions whose parameters
are the input factors to be studied.
``` math
\begin{equation}
y = g(\mathbf{x}) = g(x_1, x_2, \dots, x_n)
\end{equation}
```
where $`y`$ is the output, $`g`$ is the output function and
$`\mathbf{x} = \{x_1, x_2, \dots, x_n\}`$ is the vector of parameter
input factors. Functions `of_transp` and `of_stress` take simulation
results as input, not values of input factors. Instead, we need to
define functions that take soil and plant trait values as input, run the
soil plant water balance model and return the desired prediction or
performance statistic. These functions can be generated using the
function factory
[`optimization_function()`](https://emf-creaf.github.io/medfate/reference/optimization.md).
The following code defines one of such functions focusing on total
transpiration:

``` r

of_transp<-optimization_function(parNames = parNames,
                                 x = x1,
                                 meteo = examplemeteo, 
                                 latitude = 41.82592, elevation = 100,
                                 summary_function = sf_transp)
```

Note that we provided all the data needed for simulations as input to
[`optimization_function()`](https://emf-creaf.github.io/medfate/reference/optimization.md),
as well as the names of the parameters to study and the function
`sf_transp`. The resulting object `of_transp` is a function itself,
which we can call with parameter values (or sets of parameter values) as
input:

``` r

of_transp(parMin)
```

    ## [1] 47.6445

``` r

of_transp(parMax)
```

    ## coh: 0 pool: 0 layer: 0 psiSoilM: -40 V: 148072
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.00694853 V: -17.6669
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -40 V: 838.128
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.00694853 V: -17.6669
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -40 V: 804.363
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.00694853 V: -17.6669

    ## [1] 22.16459

It is important to understand the steps that are done when we call
`of_transp()`:

1.  The function `of_transp()` calls
    [`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md)
    using all the parameters specified in its construction (i.e. in the
    call to the function factory), except for the input factors
    indicated in `parNames`, which are specified as input at the time of
    calling `of_transp()`.
2.  The result of soil plant water balance is then passed to function
    `sf_transp()` and the output of this last function is returned as
    output of `of_transp()`.

We can build a similar model output function, in this case focusing on
plant stress (note that the only difference in the call to the factory
is in the specification of `sf_stress` as summary function, instead of
`sf_transp`).

``` r

of_stress<-optimization_function(parNames = parNames,
                                 x = x1, 
                                 meteo = examplemeteo, 
                                 latitude = 41.82592, elevation = 100,
                                 summary_function = sf_stress)
of_stress(parMin)
```

    ## [1] 0.6671779

``` r

of_stress(parMax)
```

    ## coh: 0 pool: 0 layer: 0 psiSoilM: -40 V: 148072
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.00694853 V: -17.6669
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -40 V: 838.128
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.00694853 V: -17.6669
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -40 V: 804.363
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.00694853 V: -17.6669

    ## [1] 0.3230265

As mentioned above, another kind of output function can be the
evaluation of model performance. Here we will assume that performance in
terms of predictability of soil water content is desired; and use a data
set of ‘observed’ values (actually simulated values with gaussian error)
as reference:

``` r

data(exampleobs)
head(exampleobs)
```

    ##        dates       SWC       ETR   E_T1_158  E_T2_179 FMC_T1_158 FMC_T2_179
    ## 1 2001-01-01 0.3016244 1.9474160 0.07394303 0.1822289   122.0455   109.1398
    ## 2 2001-01-02 0.3040070 1.9651707 0.35351052 0.1962037   121.9423   109.0370
    ## 3 2001-01-03 0.3031827 0.7190161 0.21687296 0.1250338   121.9851   109.2762
    ## 4 2001-01-04 0.3046733 1.5775066 0.10947125 0.1828698   122.0633   108.7878
    ## 5 2001-01-05 0.2998204 1.7896973 0.25503207 0.1672164   122.0393   109.1758
    ## 6 2001-01-06 0.2967922 1.9895665 0.18644647 0.1326796   121.9381   109.1323
    ##     BAI_T1_158   BAI_T2_179    DI_T1_158    DI_T2_179
    ## 1 1.312317e-05 0.000000e+00 1.082987e-07 0.000000e+00
    ## 2 0.000000e+00 0.000000e+00 0.000000e+00 0.000000e+00
    ## 3 1.448968e-13 5.770858e-14 0.000000e+00 1.705665e-15
    ## 4 2.662335e-11 1.322628e-11 2.698039e-13 4.199475e-13
    ## 5 1.662930e-03 5.140984e-04 1.811618e-05 2.245547e-05
    ## 6 8.502825e-04 3.013046e-04 2.762166e-05 1.864255e-05

where soil water content dynamics is in column `SWC`. The model fit to
observed data can be measured using the Nash-Sutcliffe coefficient,
which we calculate for the initial run using function
[`evaluation_metric()`](https://emf-creaf.github.io/medfate/reference/evaluation.md):

``` r

evaluation_metric(S1, measuredData = exampleobs, type = "SWC", 
                  metric = "NSE")
```

    ## [1] 0.9276814

A call to
[`evaluation_metric()`](https://emf-creaf.github.io/medfate/reference/evaluation.md)
provides the coefficient given a model simulation result, but is not a
model output function as we defined above. Analogously to the measures
of total transpiration and average plant stress, we can use a function
factory to define a model output function that takes input factors as
inputs, runs the model and performs the evaluation:

``` r

of_eval<-optimization_evaluation_function(parNames = parNames,
                x = x1,
                meteo = examplemeteo, latitude = 41.82592, elevation = 100,
                measuredData = exampleobs, type = "SWC", 
                metric = "NSE")
```

Function `of_eval()` stores internally both the data needed for
conducting simulations and the data needed for evaluating simulation
results, so that we only need to provide values for the input factors:

``` r

of_eval(parMin)
```

    ## [1] 0.4288197

``` r

of_eval(parMax)
```

    ## coh: 0 pool: 0 layer: 0 psiSoilM: -40 V: 148072
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.00694853 V: -17.6669
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -40 V: 838.128
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.00694853 V: -17.6669
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -40 V: 804.363
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: -48949.8
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: -937.002
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.00694853 V: -17.6669

    ## [1] -94.44959

### Global sensitivity analyses

Sensitivity analysis is either referred to as *local* or *global*,
depending on variation of input factors is studied with respect to some
initial parameter set (local) or the whole space of input factors is
taken into account (global). Here we will conduct global sensitivity
analyses using package **sensitivity** (Ioss et al. 2020):

``` r

library(sensitivity)
```

    ## Registered S3 method overwritten by 'sensitivity':
    ##   method    from 
    ##   print.src dplyr

    ## 
    ## Attaching package: 'sensitivity'

    ## The following object is masked from 'package:medfate':
    ## 
    ##     extract

This package provides a suite of approaches to global sensitivity
analysis. Among them, we will follow the *Elementary Effect Test*
implemented in function
[`morris()`](https://rdrr.io/pkg/sensitivity/man/morris.html). We call
this function to analyze sensitivity of total transpiration simulated by
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) to
input factors (500 runs are done, so be patient):

``` r

sa_transp <- morris(of_transp, parNames, r = 50, 
             design = list(type = "oat", levels = 10, grid.jump = 3), 
             binf = parMin, bsup = parMax, scale=TRUE, verbose=FALSE)
```

Apart from indicating the sampling design to sample the input factor
space, the call to
[`morris()`](https://rdrr.io/pkg/sensitivity/man/morris.html) includes
the response model function (in our case `of_transp`), the parameter
names and parameter value boundaries (i.e. `parMin` and `parMax`).

``` r

print(sa_transp)
```

    ## 
    ## Call:
    ## morris(model = of_transp, factors = parNames, r = 50, design = list(type = "oat",     levels = 10, grid.jump = 3), binf = parMin, bsup = parMax,     scale = TRUE, verbose = FALSE)
    ## 
    ## Model runs: 600 
    ##                             mu     mu.star      sigma
    ## T1_148/LAI_live    153.6591445 162.6752000 84.4307909
    ## T2_168/LAI_live     95.3652583 107.8969236 62.7946309
    ## S1_165/LAI_live    146.7424176 152.7440550 72.7860722
    ## T1_148/Z50          -3.1140109   4.9123925 10.9257630
    ## T2_168/Z50          -1.0121568   2.3895855  8.0897898
    ## S1_165/Z50           0.1440795   0.4817739  0.9125476
    ## T1_148/Psi_Extract  -3.1010337   6.1051877 10.9368259
    ## T2_168/Psi_Extract  -2.6449397   3.5882482  5.8285725
    ## S1_165/Psi_Extract  -0.4657024   3.3910221  9.9270164
    ## rfc@1              -10.0489723  10.0489723 17.5544947
    ## rfc@2              -16.0083538  16.0112776 33.9905052

`mu.star` values inform about the mean of elementary effects of each
$`i`$ factor and can be used to rank all the input factors, whereas
`sigma` inform about the degree of interaction of the $`i`$-th factor
with others. According to the result of this sensitivity analysis, leaf
area index (`LAI_live`) parameters are the most relevant to determine
total transpiration, much more than fine root distribution (`Z50`), the
rock fragment content in the soil and the water potentials corresponding
to whole-plant conductance reduction (i.e. `Psi_Extract`).

``` r

plot(sa_transp, xlim=c(0,150))
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-22-1.png)

We can run the same sensitivity analysis but focusing on the input
factors relevant for predicted plant drought stress (i.e. using
`of_stress` as model output function):

``` r

sa_stress <- morris(of_stress, parNames, r = 50, 
             design = list(type = "oat", levels = 10, grid.jump = 3), 
             binf = parMin, bsup = parMax, scale=TRUE, verbose=FALSE)
```

``` r

print(sa_stress)
```

    ## 
    ## Call:
    ## morris(model = of_stress, factors = parNames, r = 50, design = list(type = "oat",     levels = 10, grid.jump = 3), binf = parMin, bsup = parMax,     scale = TRUE, verbose = FALSE)
    ## 
    ## Model runs: 600 
    ##                            mu   mu.star    sigma
    ## T1_158/LAI_live     24.291690 28.891419 34.27815
    ## T2_179/LAI_live     21.136024 28.791363 47.06781
    ## S1_176/LAI_live     18.537879 21.622788 18.83771
    ## T1_158/Z50         -12.582348 33.966604 52.01521
    ## T2_179/Z50          -2.258228 10.315003 22.15033
    ## S1_176/Z50           4.319425 10.713070 21.34802
    ## T1_158/Psi_Extract   1.531500 10.699048 21.26347
    ## T2_179/Psi_Extract   4.306605 10.317033 20.74957
    ## S1_176/Psi_Extract  -1.591562  7.378222 17.98461
    ## rfc@1                9.760419 14.704693 23.59607
    ## rfc@2                1.049136 13.318355 22.82354

Again, LAI values parameters are the most relevant, but closely followed
by the water potentials corresponding to whole-plant conductance
reduction (i.e. `Psi_Extract`), which appear as more relevant than
parameters of fine root distribution (`Z50`) and rock fragment content
(`rfc`).

``` r

plot(sa_stress, xlim=c(0,300))
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-26-1.png)

Finally, we can study the contribution of input factors to model
performance in terms of soil water content dynamics (i.e. using
`of_eval` as model output function):

``` r

sa_eval <- morris(of_eval, parNames, r = 50, 
             design = list(type = "oat", levels = 10, grid.jump = 3), 
             binf = parMin, bsup = parMax, scale=TRUE, verbose=FALSE)
```

``` r

print(sa_eval)
```

    ## 
    ## Call:
    ## morris(model = of_eval, factors = parNames, r = 50, design = list(type = "oat",     levels = 10, grid.jump = 3), binf = parMin, bsup = parMax,     scale = TRUE, verbose = FALSE)
    ## 
    ## Model runs: 600 
    ##                              mu  mu.star    sigma
    ## T1_158/LAI_live    -5.099428062 5.838733 7.733265
    ## T2_179/LAI_live    -1.400898106 4.822833 6.934592
    ## S1_176/LAI_live    -1.945839381 4.728856 6.634815
    ## T1_158/Z50         -0.827515123 5.194339 7.913212
    ## T2_179/Z50          0.255024411 2.366398 4.994501
    ## S1_176/Z50         -0.893808468 3.497316 9.383696
    ## T1_158/Psi_Extract -0.005241555 1.947322 3.564852
    ## T2_179/Psi_Extract -0.592395311 1.264655 2.295926
    ## S1_176/Psi_Extract  0.894662968 1.551665 3.825224
    ## rfc@1              -2.403063779 3.062993 4.853783
    ## rfc@2               0.496800990 2.585777 4.447888

Contrary to the previous cases, the contribution of LAI parameters is
similar to that of parameters of fine root distribution (`Z50`), which
appear as more relevant than the water potentials corresponding to
whole-plant conductance reduction (i.e. `Psi_Extract`).

``` r

plot(sa_eval, xlim=c(0,15))
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-30-1.png)

## Calibration

By model calibration we mean here the process of finding suitable
parameter values (or suitable parameter distributions) given a set of
observations. Hence, the idea is to optimize the correspondence between
model predictions and observations by changing model parameter values.

### Defining parameter space and objective function

To simplify our analysis and avoid problems of parameter
identifiability, we focus here on the calibration of parameter `Z50` of
fine root distribution. Below we redefine vectors `parNames`, `parMin`,
and `parMax`; and we specify a vector of initial values.

``` r

#Parameter names of interest
parNames = c(paste0(PH_coh,"/Z50"), paste0(QI_coh,"/Z50"), paste0(QC_coh,"/Z50"))
#Parameter minimum and maximum values
parMin = c(50,50,50)
parMax = c(500,500,300)
parIni = x1$below$Z50
```

In order to run calibration analyses we need to define an objective
function. Many evaluation metrics could be used but it is common
practice to use *likelihood functions* . We can use the function factory
`optimization_evaluation_function` and the ‘observed’ data to this aim,
but in this case we specify a log-likelihood with Gaussian error as the
evaluation metric for `of_eval()`.

``` r

of_eval<-optimization_evaluation_function(parNames = parNames,
                x = x1,
                meteo = examplemeteo, latitude = 41.82592, elevation = 100,
                measuredData = exampleobs, type = "SWC", 
                metric = "loglikelihood")
```

### Calibration by gradient search

Model calibration can be performed using a broad range of approaches.
Many of them - including simulated annealing, genetic algorithms,
gradient methods, etc. - focus on the maximization or minimization of
the objective function. To illustrate this common approach, we will use
function `optim` from package **stats**, which provides several
optimization methods. In particular we will use “L-BFGS-B”, which is the
“BFGS” quasi-Newton method published by Broyden, Fletcher, Goldfarb and
Shanno, modified by the inclusion of minimum and maximum boundaries. By
default, function `optim` performs the minimization of the objective
function (here `of_eval`), but we can specify a negative value for
control parameter `fnscale` to turn the process into a maximization of
maximum likelihood:

``` r

opt_cal = optim(parIni, of_eval, method = "L-BFGS-B",
                control = list(fnscale = -1), verbose = FALSE)
```

The calibration result is the following:

``` r

print(opt_cal)
```

    ## $par
    ## [1] 2.508173e+02 4.107477e+02 8.954737e-04
    ## 
    ## $value
    ## [1] 959.8876
    ## 
    ## $counts
    ## function gradient 
    ##      132      132 
    ## 
    ## $convergence
    ## [1] 52
    ## 
    ## $message
    ## [1] "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH"

Note that the optimized parameters are relatively close to those of
`Z50` in the original `x1`.

``` r

cbind( x1$below[,"Z50", drop = FALSE], opt_cal$par)
```

    ##        Z50  opt_cal$par
    ## T1_158 100 2.508173e+02
    ## T2_179 300 4.107477e+02
    ## S1_176 200 8.954737e-04

This occurs because these default values were used to generate the
‘observed’ data in `exampleobs`, which contains a small amount of
non-systematic error.

### Bayesian calibration

As an example of a more sophisticated model calibration, we will conduct
a Bayesian calibration analysis using package **BayesianTools** (Hartig
et al. 2019):

``` r

library(BayesianTools)
```

In a Bayesian analysis one evaluates how the uncertainty in model
parameters is changed (hopefully reduced) after observing some data,
because observed values do not have the same likelihood under all
regions of the parameter space. For a Bayesian analysis we need to
specify a (log)likelihood function and the prior distribution (i.e. the
initial uncertainty) of the input factors. The central object in the
**BayesianTools** package is the `BayesianSetup`. This class, created by
calls to
[`createBayesianSetup()`](https://florianhartig.github.io/BayesianTools/reference/createBayesianSetup.html),
contains the information about the model to be fit (likelihood), and the
priors for model parameters. In absence of previous data, we specify a
uniform distribution between the minimum and maximum values, which in
the **BayesianTools** package can be done using function
[`createUniformPrior()`](https://florianhartig.github.io/BayesianTools/reference/createUniformPrior.html):

``` r

prior <- createUniformPrior(parMin, parMax, parIni)
mcmc_setup <- createBayesianSetup(likelihood = of_eval, 
                                  prior = prior, 
                                  names = parNames)
```

Function
[`createBayesianSetup()`](https://florianhartig.github.io/BayesianTools/reference/createBayesianSetup.html)
automatically creates the posterior and various convenience functions
for the Markov Chain Monte Carlo (MCMC) samplers. The
[`runMCMC()`](https://florianhartig.github.io/BayesianTools/reference/runMCMC.html)
function is the main wrapper for all other implemented MCMC functions.
Here we call it with nine chains of 1000 iterations each.

``` r

mcmc_out <- runMCMC(
  bayesianSetup = mcmc_setup, 
  sampler = "DEzs",
  settings = list(iterations = 1000, nrChains = 9))
```

By default
[`runMCMC()`](https://florianhartig.github.io/BayesianTools/reference/runMCMC.html)
uses parallel computation, but the calibration process is nevertheless
rather slow.

A summary function is provided to inspect convergence results and
correlation between parameters:

``` r

summary(mcmc_out)
```

    ## # # # # # # # # # # # # # # # # # # # # # # # # # 
    ## ## MCMC chain summary ## 
    ## # # # # # # # # # # # # # # # # # # # # # # # # # 
    ##  
    ## # MCMC sampler:  DEzs 
    ## # Nr. Chains:  27 
    ## # Iterations per chain:  334 
    ## # Rejection rate:  0.735 
    ## # Effective sample size:  709 
    ## # Runtime:  101.75  sec. 
    ##  
    ## # Parameters
    ##              psf     MAP    2.5%  median   97.5%
    ## T1_158/Z50 1.049 265.432  56.107 177.865 294.541
    ## T2_179/Z50 1.047 396.609 268.552 384.052 488.515
    ## S1_176/Z50 1.048  57.239  57.042 173.294 290.494
    ## 
    ## ## DIC:  -1907.43 
    ## ## Convergence 
    ##  Gelman Rubin multivariate psrf:  1.067 
    ##  
    ## ## Correlations 
    ##            T1_158/Z50 T2_179/Z50 S1_176/Z50
    ## T1_158/Z50      1.000      0.025     -0.008
    ## T2_179/Z50      0.025      1.000     -0.119
    ## S1_176/Z50     -0.008     -0.119      1.000

According to the Gelman-Rubin diagnostic, the convergence can be
accepted because the multivariate potential scale reduction factor was ≤
1.1. We can plot the Markov Chains and the posterior density
distribution of parameters that they generate using:

``` r

plot(mcmc_out)
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-42-1.png) We
can also plot the marginal prior and posterior density distributions for
each parameter. In this case, we see a similar `Z50` distribution for
the two trees, which is more informative than the prior distribution. In
contrast, the posterior distribution of `Z50` for the kermes oak remains
as uncertain as the prior one. This happens because the LAI value of
kermes oak is low, so that it has small influence on soil water dynamics
regardless of its root distribution.

``` r

marginalPlot(mcmc_out, prior = T)
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-43-1.png)

Plots can also be produced to display the correlation between parameter
values.

``` r

correlationPlot(mcmc_out)
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-44-1.png)
Here it can be observed the large correlation between `Z50` of the two
tree cohorts. Since their LAI values are similar, a similar effect on
soil water depletion can be obtained to some extent by exchanging their
fine root distribution.

Posterior model prediction distributions can be obtained if we take
samples from the Markov chains and use them to perform simulations (here
we use sample size of 100 but a larger value is preferred).

``` r

s = getSample(mcmc_out, numSamples = 100)
head(s)
```

    ##      T1_158/Z50 T2_179/Z50 S1_176/Z50
    ## [1,]  166.57761   290.2396   239.4203
    ## [2,]  282.32332   143.6187   284.0818
    ## [3,]   92.61102   160.8757   184.9401
    ## [4,]   51.43535   208.6051   100.5559
    ## [5,]  469.39983   335.2635   146.4967
    ## [6,]   82.82402   289.4179   187.4717

To this aim, **medfate** includes function
[`multiple_runs()`](https://emf-creaf.github.io/medfate/reference/optimization.md)
that allows running a simulation model with a matrix of parameter
values. For example, the following code runs
[`spwb()`](https://emf-creaf.github.io/medfate/reference/spwb.md) with
all combinations of fine root distribution specified in `s`.

``` r

MS = multiple_runs(s, x = x1, meteo = examplemeteo,
                   latitude = 41.82592, elevation = 100, verbose = FALSE)
```

    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 674617
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -669704
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -4860.75
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -51.6135
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 508546
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -504842
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -3664.17
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -38.9077
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 43184.2
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -42869.7
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -311.151
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -3.30393
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: 1.4574e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: -1.4574e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: -285283
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.033 V: -0.0348625
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: 1.09863e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: -1.09863e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: -215055
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.033 V: -0.0262804
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: 9.32923e+14
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: -9.32923e+14
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: -18261.8
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.033 V: -0.00223165
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 7.51754e+12
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -7.51751e+12
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -2.92226e+07
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -4008.23
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 5.66693e+12
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -5.66691e+12
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -2.20288e+07
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -3021.52
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 4.8122e+11
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -4.81218e+11
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -1.87062e+06
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -256.579
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 299050
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -295882
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -3126.67
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -41.4061
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 225433
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -223044
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -2356.97
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -31.2131
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 19143.1
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -18940.3
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -200.147
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -2.65052
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 493848
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -489694
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -4105.1
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -47.4353
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 372276
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -369146
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -3094.54
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -35.7581
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 31612.6
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -31346.8
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -262.78
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -3.03647
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 2.04595e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -2.03703e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -8851.09
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -69.6476
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.54229e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.53557e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -6672.2
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -52.5023
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 130967
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -130396
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -566.584
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.45835
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -1.06848e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: 1.06848e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: 15.5376
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.033 V: 7.96687e-09
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -8.05449e+15
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: 8.05449e+15
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: 11.7127
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.033 V: 6.00565e-09
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -6.83964e+14
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: 6.83964e+14
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: 0.994609
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.033 V: 5.09982e-10
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -3.50593e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.0330398 V: 3.50593e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.00501808 V: 2.82177e+09
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: 41520.2
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -2.64287e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.0330398 V: 2.64287e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.00501808 V: 2.12713e+09
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: 31299.1
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -2.24425e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.0330398 V: 2.24425e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.00501808 V: 1.8063e+08
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: 2657.83
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 4.41441e+10
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -4.41422e+10
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -1.86851e+06
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -1013.59
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 3.32771e+10
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -3.32756e+10
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1.40853e+06
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -764.07
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 2.82579e+09
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -2.82567e+09
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -119608
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -64.8826
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 138774
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -136682
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -2057.77
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -33.6106
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 104612
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -103035
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1551.21
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -25.3366
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 8883.33
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -8749.41
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -131.724
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -2.15151
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 4.4712e+17
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -4.4712e+17
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -1.97639e+06
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -0.102541
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 3.37052e+17
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -3.37052e+17
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1.48986e+06
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -0.0772981
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 2.86215e+16
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -2.86215e+16
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -126514
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -0.00656393

Function
[`multiple_runs()`](https://emf-creaf.github.io/medfate/reference/optimization.md)
determines the model to be called inspecting the class of `x` (here `x1`
is a `spwbInput`). Once we have conducted the simulations we can inspect
the posterior distribution of several prediction variables, for example
total transpiration:

``` r

plot(density(unlist(lapply(MS, sf_transp))), main = "Posterior transpiration", 
     xlab = "Total transpiration (mm)")
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-47-1.png)

or average plant drought stress:

``` r

plot(density(unlist(lapply(MS, sf_stress))), 
     xlab = "Average plant stress", main="Posterior stress")
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-48-1.png)

Finally, we can use object `prior` to generate another sample under the
prior parameter distribution, perform simulations:

``` r

s_prior = prior$sampler(100)
colnames(s_prior)<- parNames
MS_prior = multiple_runs(s_prior, x = x1, meteo = examplemeteo,
                         latitude = 41.82592, elevation = 100, verbose = FALSE)
```

    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.86572e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.85723e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -8421.67
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -67.9364
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.40643e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.40003e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -6348.49
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -51.2124
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 119430
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -118887
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -539.096
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.34881
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.38654e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.3793e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -7175.16
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -62.7063
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.04521e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.03976e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -5408.84
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -47.2698
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 88756.4
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -88293.1
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -459.303
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.01401
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.89993e+15
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.89993e+15
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -5.30036e+08
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -15953.2
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.43222e+15
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.43222e+15
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -3.99556e+08
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -12025.9
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 1.2162e+14
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -1.2162e+14
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -3.39291e+07
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -1021.21
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 8.7093e+13
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -8.70928e+13
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -1.07997e+08
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -7672.68
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 6.56531e+13
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -6.56531e+13
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -8.14111e+07
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -5783.89
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 5.57507e+12
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -5.57507e+12
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -6.91319e+06
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -491.151
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.79191e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.7836e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -8240.27
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -67.2006
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.35079e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.34453e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -6211.75
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -50.6577
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 114705
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -114173
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -527.484
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.3017
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -1.17399e+17
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.0336769 V: 1.17399e+17
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.0298535 V: 0.550103
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: 1.03694e-11
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -8.84985e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.0336769 V: 8.84985e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.0298535 V: 0.414683
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: 7.81675e-12
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -7.51504e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.0336769 V: 7.51504e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.0298535 V: 0.0352137
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: 6.63776e-13
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.41258e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.41258e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -2.75228
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -4.43637e-10
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.06484e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.06484e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -2.07474
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -3.34426e-10
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 9.04235e+14
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -9.04235e+14
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -0.176181
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -2.83985e-11
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 6.59817e+11
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -6.5981e+11
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -7.94769e+06
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -2090.69
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 4.97389e+11
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -4.97383e+11
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -5.9912e+06
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -1576.02
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 4.22368e+10
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -4.22363e+10
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -508755
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -133.831
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: 9.24625e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: -9.24625e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: -3.58706e+07
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.033 V: -24.4663
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: 6.97008e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: -6.97008e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: -2.70403e+07
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.033 V: -18.4434
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: 5.91879e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: -5.91879e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: -2.29618e+06
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.033 V: -1.56616
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 9.88551e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -9.88551e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -2206.52
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -5.45081e-06
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 7.45198e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -7.45198e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1663.34
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -4.10898e-06
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 6.32801e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -6.32801e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -141.246
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -3.48923e-07
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 2.5954e+17
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -2.5954e+17
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -3.20566e+06
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -0.300515
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.95648e+17
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.95648e+17
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -2.41652e+06
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -0.226537
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 1.66139e+16
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -1.66139e+16
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -205204
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -0.0192368
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 4.44106e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -4.42754e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -13437.9
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -85.8273
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 3.3478e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -3.33761e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -10129.9
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -64.699
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 284286
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -283420
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -860.199
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -5.49405
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 2.16173e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -2.16173e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -4.50366
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -7.54477e-10
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.62957e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.62957e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -3.39498
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -5.68747e-10
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 1.38379e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -1.38379e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -0.288292
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.82963e-11
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 477475
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -473397
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -4030.75
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -47.0042
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 359934
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -356860
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -3038.5
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -35.4331
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 30564.6
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -30303.5
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -258.02
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -3.00888
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 4.65393e+08
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -4.6523e+08
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -163192
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -299.395
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 3.50827e+08
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -3.50703e+08
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -123019
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -225.693
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 2.97912e+07
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -2.97807e+07
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -10446.4
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -19.1652
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 4.0142e+08
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -4.01269e+08
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -150760
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -287.758
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 3.02602e+08
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -3.02488e+08
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -113647
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -216.92
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 2.56961e+07
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -2.56864e+07
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -9650.58
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -18.4202
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 9.93005e+14
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -9.93005e+14
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -3.89389e+08
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -14257.9
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 7.48555e+14
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -7.48555e+14
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -2.93533e+08
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -10748
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 6.35652e+13
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -6.35651e+13
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -2.49259e+07
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -912.689
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 979807
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -973801
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -5948.06
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -57.093
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 738606
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -734079
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -4483.82
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -43.0384
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 62720.3
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -62335.8
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -380.753
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -3.65469
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: 4.25276e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: -4.25276e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: -5.55706e+09
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.033 V: -108080
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: 3.20585e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: -3.20585e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: -4.18907e+09
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.033 V: -81474
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: 2.72232e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: -2.72232e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: -3.55724e+08
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.033 V: -6918.53
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -4.02026e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: 4.02026e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: 150.929
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.033 V: 1.33602e-07
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -3.03058e+16
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: 3.03058e+16
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: 113.775
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.033 V: 1.00713e-07
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -2.57348e+15
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: 2.57348e+15
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: 9.66141
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.033 V: 8.55225e-09
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.45894e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.4515e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -7375.05
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -63.5739
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.09979e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.09418e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -5559.52
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -47.9238
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 93391.1
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -92914.9
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -472.098
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.06955
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 2.31402e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -2.30449e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -9458.6
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -71.9992
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.74437e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.73719e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -7130.16
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -54.275
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 148127
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -147517
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -605.473
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.60888
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 2.16151e+07
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -2.15835e+07
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -31461.1
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -131.372
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.62941e+07
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.62703e+07
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -23716.3
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -99.0318
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 1.38365e+06
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -1.38163e+06
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -2013.92
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -8.40949
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -1.10565e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: 1.10565e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.034805 V: 129741
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.0330141 V: 0.0118091
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -8.33467e+15
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: 8.33467e+15
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.034805 V: 97802.8
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.0330141 V: 0.00890202
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -7.07756e+14
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: 7.07756e+14
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.034805 V: 8305.13
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.0330141 V: 0.000755933
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.07863e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.07231e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -6265.12
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -58.5948
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 813105
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -808337
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -4722.82
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -44.1704
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 69046.5
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -68641.7
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -401.048
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -3.75082
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -1.26829e+16
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: 1.26829e+16
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: 4.9564e+08
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.0362908 V: 4811.26
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -9.56076e+15
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: 9.56076e+15
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: 3.73628e+08
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.0362908 V: 3626.87
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -8.11872e+14
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: 8.11872e+14
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: 3.17274e+07
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.0362908 V: 307.983
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 8.31921e+08
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -8.31698e+08
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -222770
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -349.836
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 6.27126e+08
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -6.26958e+08
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -167931
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -263.716
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 5.32537e+07
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -5.32394e+07
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -14260.2
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -22.394
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 117119
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -115210
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -1875.47
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -32.0934
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 88287.3
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -86848.9
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1413.78
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -24.1929
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 7497.1
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -7374.96
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -120.054
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -2.05439
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.8674e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.8589e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -8425.74
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -67.9529
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.4077e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.40129e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -6351.56
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -51.2248
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 119537
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -118994
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -539.356
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.34986
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 195364
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -192847
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -2480
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -36.8865
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 147271
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -145373
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1869.49
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -27.8061
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 12505.8
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -12344.7
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -158.752
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -2.36121
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.033 V: -1.59489e+18
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0.033 V: 1.59489e+18
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0.033 V: 4.06228e+08
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0.033 V: 217.469
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.033 V: -1.20227e+18
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0.033 V: 1.20227e+18
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0.033 V: 3.06226e+08
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0.033 V: 163.934
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.033 V: -1.02093e+17
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0.033 V: 1.02093e+17
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0.033 V: 2.60038e+07
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0.033 V: 13.9208
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.52332e+06
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.5157e+06
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -7548.95
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -64.3192
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.14832e+06
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.14258e+06
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -5690.62
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -48.4856
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 97512
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -97024.6
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -483.23
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -4.11726
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 3.32942e+07
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -3.32544e+07
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -39672.7
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -147.539
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 2.50981e+07
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -2.50681e+07
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -29906.4
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -111.219
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 2.13126e+06
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -2.12871e+06
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -2539.56
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -9.44437
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 126933
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -124940
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -1959.86
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -32.8044
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 95685.7
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -94183.1
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1477.4
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -24.7289
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 8125.35
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -7997.76
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -125.457
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -2.09991
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 7.71011e+11
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -7.71002e+11
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -8.63868e+06
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -2179.7
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 5.8121e+11
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -5.81203e+11
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -6.51208e+06
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -1643.12
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 4.93546e+10
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -4.93541e+10
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -552987
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -139.529
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 1.25671e+08
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -1.2559e+08
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -80898.2
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -210.745
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 9.47342e+07
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -9.46731e+07
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -60983.3
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -158.866
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 8.04456e+06
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -8.03936e+06
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -5178.53
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -13.4904
    ## coh: 0 pool: 0 layer: 0 psiSoilM: -0.00368448 V: 2.07474e+12
    ## coh: 0 pool: 0 layer: 1 psiSoilM: -0 V: -2.07473e+12
    ## coh: 0 pool: 0 layer: 2 psiSoilM: -0 V: -1.46736e+07
    ## coh: 0 pool: 0 layer: 3 psiSoilM: -0 V: -2840.73
    ## coh: 0 pool: 1 layer: 0 psiSoilM: -0.00368448 V: 1.564e+12
    ## coh: 0 pool: 1 layer: 1 psiSoilM: -0 V: -1.56399e+12
    ## coh: 0 pool: 1 layer: 2 psiSoilM: -0 V: -1.10613e+07
    ## coh: 0 pool: 1 layer: 3 psiSoilM: -0 V: -2141.43
    ## coh: 0 pool: 2 layer: 0 psiSoilM: -0.00368448 V: 1.3281e+11
    ## coh: 0 pool: 2 layer: 1 psiSoilM: -0 V: -1.32809e+11
    ## coh: 0 pool: 2 layer: 2 psiSoilM: -0 V: -939297
    ## coh: 0 pool: 2 layer: 3 psiSoilM: -0 V: -181.844

and compare the prior prediction uncertainty with the posterior
prediction uncertainty for the same output variables:

``` r

plot(density(unlist(lapply(MS_prior, sf_transp))), main = "Transpiration", 
     xlab = "Total transpiration (mm)",
     xlim = c(100,200), ylim = c(0,6))
lines(density(unlist(lapply(MS, sf_transp))), col = "red")
legend("topleft", legend = c("Prior", "Posterior"), 
       col = c("black", "red"), lty=1, bty="n")
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-50-1.png)

``` r

plot(density(unlist(lapply(MS_prior, sf_stress))), main = "Plant stress", 
     xlab = "Average plant stress",
     xlim = c(0,30), ylim = c(0,2))
lines(density(unlist(lapply(MS, sf_stress))), col = "red")
legend("topleft", legend = c("Prior", "Posterior"), col = c("black", "red"), lty=1, bty="n")
```

![](SensitivityCalibration_files/figure-html/unnamed-chunk-51-1.png)

## References

- Pianosi, F., Beven, K., Freer, J., Hall, J.W., Rougier, J.,
  Stephenson, D.B., Wagener, T., 2016. Sensitivity analysis of
  environmental models: A systematic review with practical workflow.
  Environ. Model. Softw. 79, 214–232.
  <https://doi.org/10.1016/j.envsoft.2016.02.008>
- Bertrand Iooss, Sebastien Da Veiga, Alexandre Janon, Gilles Pujol,
  with contributions from Baptiste Broto, Khalid Boumhaout, Thibault
  Delage, Reda El Amri, Jana Fruth, Laurent Gilquin, Joseph Guillaume,
  Loic Le Gratiet, Paul Lemaitre, Amandine Marrel, Anouar Meynaoui,
  Barry L. Nelson, Filippo Monari, Roelof Oomen, Oldrich Rakovec,
  Bernardo Ramos, Olivier Roustant, Eunhye Song, Jeremy Staum, Roman
  Sueur, Taieb Touati and Frank Weber (2020). sensitivity: Global
  Sensitivity Analysis of Model Outputs. R package version 1.23.1.
  <https://CRAN.R-project.org/package=sensitivity>
- Florian Hartig, Francesco Minunno and Stefan Paul (2019).
  BayesianTools: General-Purpose MCMC and SMC Samplers and Tools for
  Bayesian Statistics. R package version 0.1.7.
  <https://CRAN.R-project.org/package=BayesianTools>
- Saltelli, A., Ratto, M., Andres, T., Campolongo, F., Cariboni, J.,
  Gatelli, D., Saisana, M., Tarantola, S., 2008. Global Sensitivity
  Analysis. The Primer. Wiley.
