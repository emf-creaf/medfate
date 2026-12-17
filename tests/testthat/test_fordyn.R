library(medfate)

data(exampleforest)
data(SpParamsMED)


forest_herbs <- exampleforest
forest_herbs$herbData <- forest_herbs$shrubData

data(examplemeteo)
#Prepare a two-year meteorological data with half precipitation during 
#the second year
meteo2001 <- examplemeteo
meteo2002 <- examplemeteo
meteo2002$Precipitation <- meteo2002$Precipitation/2
meteo2002$dates <- seq(as.Date("2002-01-01"), 
                       as.Date("2002-12-31"), by="day")
meteo_01_02 <- rbind(meteo2001, meteo2002)
meteo_01_02_B <- meteo_01_02
meteo_01_02_B$dates <- as.Date(meteo_01_02_B$dates)
row.names(meteo_01_02_B) <- NULL

#Load example plot plant data
data(exampleforest)

#Default species parameterization
data(SpParamsMED)

#Initialize control parameters
control <- defaultControl("Granier")
control$verbose <- FALSE

#Initialize soil with default soil params (4 layers)
examplesoil <- defaultSoilParams(4)

test_that("fordyn can be run and continued in example, herbs and empty forests",{
  fd <- fordyn(exampleforest, examplesoil, 
               SpParamsMED, meteo_01_02, control,
               latitude = 41.82592, elevation = 100)
  expect_s3_class(fd, "fordyn")
  expect_s3_class(fordyn(fd, examplesoil, 
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100), "fordyn")
  expect_s3_class(fordyn(forest_herbs, examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100), "fordyn")
  expect_s3_class(fordyn(emptyforest(), examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100), "fordyn")
})

test_that("fordyn can be run using species codes",{
  f <- exampleforest
  f$treeData$Species <- c(SpParamsMED$SpIndex[SpParamsMED$Name=="Pinus halepensis"], SpParamsMED$SpIndex[SpParamsMED$Name=="Quercus ilex"])
  f$shrubData$Species <- SpParamsMED$SpIndex[SpParamsMED$Name=="Quercus coccifera"]
  expect_s3_class(fordyn(f, examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100), "fordyn")
})
test_that("fordyn can be run using single soilDomains",{
  control_single <- control
  control_single$soilDomains <- "single"
  expect_s3_class(fordyn(exampleforest, examplesoil,
                         SpParamsMED, meteo_01_02, control_single,
                         latitude = 41.82592, elevation = 100), "fordyn")
})

test_that("fordyn can be run using dual soilDomains",{
  control_dual <- control
  control_dual$soilDomains <- "dual"
  expect_s3_class(fordyn(exampleforest, examplesoil,
                         SpParamsMED, meteo_01_02, control_dual,
                         latitude = 41.82592, elevation = 100), "fordyn")
})

test_that("fordyn can be run using partial rhizosphere overlap",{
  control_partial_overlap <- control
  control_partial_overlap$rhizosphereOverlap <- "partial"
  expect_s3_class(fordyn(exampleforest, examplesoil,
                         SpParamsMED, meteo_01_02, control_partial_overlap,
                         latitude = 41.82592, elevation = 100), "fordyn")
})

test_that("fordyn can be run using different recruitment modes",{
  control_recr <- control
  for(mode in c("annual/stochastic", "annual/deterministic", "daily/stochastic", "daily/deterministic")) {
    control_recr$recruitmentMode <- mode
    expect_s3_class(fordyn(exampleforest, examplesoil,
                           SpParamsMED, meteo_01_02, control_recr,
                           latitude = 41.82592, elevation = 100), "fordyn")
  }
})

test_that("fordyn can be run in example, herbs and empty forests using management",{
  expect_s3_class(fordyn(exampleforest, examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100,
                         management_function = defaultManagementFunction,
                         management_args = defaultManagementArguments()), "fordyn")
  expect_s3_class(fordyn(forest_herbs, examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100,
                         management_function = defaultManagementFunction,
                         management_args = defaultManagementArguments()), "fordyn")
  expect_s3_class(fordyn(emptyforest(), examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100,
                         management_function = defaultManagementFunction,
                         management_args = defaultManagementArguments()), "fordyn")
})
test_that("fordyn can be run with fire hazard results",{
  expect_s3_class(fordyn(exampleforest, examplesoil,
                         SpParamsMED, meteo_01_02, control,
                         latitude = 41.82592, elevation = 100), "fordyn")
})
test_that("fordyn can be run using dates as columns",{
  control_fh <- control
  control_fh$fireHazardResults <- TRUE
  expect_s3_class(fordyn(exampleforest, examplesoil,
                         SpParamsMED, meteo_01_02_B, control_fh,
                         latitude = 41.82592, elevation = 100), "fordyn")
})


test_that("leaf area of cut trees is removed in fordyn management",{
  control_man <- control
  control_man$allowRecruitment <- FALSE
  control_man$allowResprouting <- FALSE
  lai_vars <- c("LAI_live", "LAI_expanded", "LAI_dead", "LAI_nocomp")
  # Cuts a given proportion of each tree cohort
  cut_function <- function(x, args, verbose = FALSE) {
    list(action = "thinning", N_tree_cut = x$treeData$N*args$prop,
         Cover_shrub_cut = rep(0, nrow(x$shrubData)),
         planted_forest = emptyforest(), management_args = args)
  }
  run_cut <- function(prop, ctl = control_man) {
    fordyn(exampleforest, examplesoil, SpParamsMED, meteo_01_02[c(1:10, 366:375),], ctl,
           latitude = 41.82592, elevation = 100,
           management_function = cut_function, management_args = list(prop = prop))
  }
  # Partial cut: LAI decreases as density, so that leaf area per individual is kept
  prop <- c(0.5, 0.2)
  fd <- run_cut(prop)
  before <- fd$GrowthResults[[1]]$growthOutput$above
  after <- fd$GrowthResults[[2]]$growthInput$above
  expect_equal(row.names(after), row.names(before))
  expect_equal(after$N[1:2], before$N[1:2]*(1 - prop))
  for(v in lai_vars) expect_equal(after[[v]][1:2], before[[v]][1:2]*(1 - prop))
  expect_equal(after[3, lai_vars], before[3, lai_vars]) # Shrubs were not cut
  # No cut: LAI is not modified
  fd <- run_cut(c(0, 0))
  expect_equal(fd$GrowthResults[[2]]$growthInput$above[, lai_vars], 
               fd$GrowthResults[[1]]$growthOutput$above[, lai_vars])
  # Complete cut of a cohort that is kept in the simulation
  control_keep <- control_man
  control_keep$removeEmptyCohorts <- FALSE
  fd <- run_cut(c(1, 0), control_keep)
  expect_equal(fd$GrowthResults[[2]]$growthInput$above$LAI_live[1], 0)
  expect_false(anyNA(fd$GrowthResults[[2]]$Stand$LAI))
})

test_that("shrub clearing reduces shrub density and leaf area in fordyn management",{
  control_man <- control
  control_man$allowRecruitment <- FALSE
  control_man$allowResprouting <- FALSE
  shrub_vars <- c("N", "Cover", "LAI_live", "LAI_expanded", "LAI_dead", "LAI_nocomp")
  # Clears a given proportion of shrub cover the first year only
  clear_function <- function(x, args, verbose = FALSE) {
    list(action = "clearing", N_tree_cut = rep(0, nrow(x$treeData)),
         Cover_shrub_cut = x$shrubData$Cover*args$prop,
         planted_forest = emptyforest(), management_args = list(prop = 0))
  }
  run_clear <- function(prop, ctl = control_man) {
    fordyn(exampleforest, examplesoil, SpParamsMED, meteo_01_02[c(1:10, 366:375),], ctl,
           latitude = 41.82592, elevation = 100,
           management_function = clear_function, management_args = list(prop = prop))
  }
  fd <- run_clear(0.6)
  before <- fd$GrowthResults[[1]]$growthOutput$above
  after <- fd$GrowthResults[[2]]$growthInput$above
  for(v in shrub_vars) expect_equal(after[[v]][3], before[[v]][3]*0.4)
  expect_equal(after[1:2, c("N", "LAI_live")], before[1:2, c("N", "LAI_live")]) # Trees were not cut
  # Cover is not recovered the following year
  expect_lt(fd$ShrubTable$Cover[fd$ShrubTable$Step == 2], before$Cover[3]*0.5)
  # Complete clearing of a cohort that is kept in the simulation
  control_keep <- control_man
  control_keep$removeEmptyCohorts <- FALSE
  fd <- run_clear(1, control_keep)
  expect_equal(fd$GrowthResults[[2]]$growthInput$above$LAI_live[3], 0)
  expect_false(anyNA(fd$GrowthResults[[2]]$Stand$LAI))
})

test_that("number of resprouts per stump decreases with shading by remaining plants",{
  stumps_cut <- 50
  resprout <- function(forest, ctl = control) {
    nt <- nrow(forest$treeData)
    n <- nt + nrow(forest$shrubData)
    internalMortality <- data.frame(N_resprouting_stumps = rep(0, n), Cover_resprouting_stumps = rep(0, n))
    management_results <- list(N_tree_cut = rep(stumps_cut, nt), Cover_shrub_cut = rep(0, n - nt))
    regeneration_resprouting(forest, internalMortality, SpParamsMED, ctl, management_results)$treeData
  }
  f_open <- exampleforest
  f_open$treeData$N <- 0
  f_open$shrubData$Cover <- 0
  f_dense <- exampleforest
  f_dense$treeData$N <- f_dense$treeData$N*2
  unshaded <- pi*exampleforest$treeData$DBH[2]*1.82
  # No remaining plants: stumps are not shaded
  expect_equal(resprout(f_open)$NResprouts, unshaded)
  # Remaining plants: proportional to PAR at the ground
  expect_equal(resprout(exampleforest)$NResprouts, 
               unshaded*light_PARground(exampleforest, SpParamsMED)/100)
  expect_lt(resprout(f_dense)$NResprouts, resprout(exampleforest)$NResprouts)
  # The density of stumps does not depend on shading
  expect_equal(resprout(f_dense)$N, resprout(f_open)$N)
  # Shading is applied after the maximum, with at least one resprout per stump
  control_max <- control
  control_max$maxResproutsPerStump <- 10
  expect_equal(resprout(f_open, control_max)$NResprouts, 10)
  expect_equal(resprout(exampleforest, control_max)$NResprouts, 
               max(1, 10*light_PARground(exampleforest, SpParamsMED)/100))
  control_max$maxResproutsPerStump <- 2
  expect_lt(2*light_PARground(f_dense, SpParamsMED)/100, 1)
  expect_equal(resprout(f_dense, control_max)$NResprouts, 1)
})
