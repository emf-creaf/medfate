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
  # Remaining plants: proportional to the square root of PAR at the ground
  expect_equal(resprout(exampleforest)$NResprouts, 
               unshaded*sqrt(light_PARground(exampleforest, SpParamsMED)/100))
  expect_lt(resprout(f_dense)$NResprouts, resprout(exampleforest)$NResprouts)
  # The density of stumps does not depend on shading
  expect_equal(resprout(f_dense)$N, resprout(f_open)$N)
  # Shading is applied after the maximum, with at least one resprout per stump
  control_max <- control
  control_max$maxResproutsPerStump <- 10
  expect_equal(resprout(f_open, control_max)$NResprouts, 10)
  expect_equal(resprout(exampleforest, control_max)$NResprouts, 
               max(1, 10*sqrt(light_PARground(exampleforest, SpParamsMED)/100)))
  control_max$maxResproutsPerStump <- 1.5
  expect_lt(1.5*sqrt(light_PARground(f_dense, SpParamsMED)/100), 1)
  expect_equal(resprout(f_dense, control_max)$NResprouts, 1)
})

# Cuts half of the trees with DBH > 5 cm every year
cut_half_large <- function(x, args, verbose = FALSE) {
  list(action = "thinning", N_tree_cut = ifelse(x$treeData$DBH > 5, x$treeData$N*0.5, 0),
       Cover_shrub_cut = rep(0, nrow(x$shrubData)),
       planted_forest = emptyforest(), management_args = args)
}

test_that("resprouting vigour is the square root of the proportion of light at the creation of resprouting cohorts",{
  control_resp <- control
  control_resp$allowRecruitment <- FALSE
  control_resp$dynamicallyMergeCohorts <- FALSE
  run <- function(ctl) fordyn(exampleforest, examplesoil, SpParamsMED, meteo_01_02[c(1:10, 366:375),], ctl,
                              latitude = 41.82592, elevation = 100, management_function = cut_half_large)
  fd <- run(control_resp)
  # First cut
  x1 <- fd$GrowthResults[[2]]$growthInput
  isResprout <- !is.na(x1$above$DBH_stump)
  expect_equal(sum(isResprout), 1)
  f <- exampleforest
  f$treeData[, c("N", "DBH", "Height")] <- x1$above[1:2, c("N", "DBH", "H")]
  f$shrubData[, c("Cover", "Height")] <- x1$above[nrow(x1$above), c("Cover", "H")]
  expect_equal(x1$internalAllocation$resproutingVigour[isResprout], sqrt(light_PARground(f, SpParamsMED)/100), tolerance = 1e-3)
  expect_true(all(x1$internalAllocation$resproutingVigour[!isResprout] == 1))
  # Second cut: the previous cohort keeps its vigour, the new one has more light
  x2 <- fd$NextInputObject
  resp <- which(!is.na(x2$above$DBH_stump))
  vigour <- x2$internalAllocation$resproutingVigour[resp]
  expect_length(vigour, 2)
  expect_equal(vigour[1], x1$internalAllocation$resproutingVigour[isResprout])
  expect_gt(vigour[2], vigour[1])
  # When resprouting cohorts are merged, vigour is averaged using stump density
  control_resp$dynamicallyMergeCohorts <- TRUE
  x2m <- run(control_resp)$NextInputObject
  respm <- which(!is.na(x2m$above$DBH_stump))
  expect_length(respm, 1)
  expect_equal(x2m$internalAllocation$resproutingVigour[respm], weighted.mean(vigour, x2$above$N[resp]))
  expect_false("ResproutingVigour" %in% names(run(control_resp)$NextForestObject$treeData))
})

test_that("resprouting vigour limits leaf area target and resprout number in growth",{
  f <- emptyforest(ntree = 2, addcolumns = c("DBHStump", "NResprouts"))
  f$treeData$Species <- "Quercus ilex"
  f$treeData$N <- c(300, 500)
  f$treeData$DBH <- c(20, 1)
  f$treeData$Height <- c(900, 160)
  f$treeData$DBHStump <- c(NA, 15)
  f$treeData$NResprouts <- c(NA, 15)
  f$treeData$Z50 <- 300
  f$treeData$Z95 <- 1500
  x <- growthInput(f, examplesoil, SpParamsMED, control)
  expect_equal(x$internalAllocation$resproutingVigour, c(1, 1))
  run <- function(x, days = 1:2) growth(x, examplemeteo[days,], latitude = 41.82592, elevation = 100)$growthOutput
  x_low <- x
  x_low$internalAllocation$resproutingVigour <- c(1, 0.5)
  full <- run(x)
  low <- run(x_low)
  expect_equal(low$internalAllocation$leafAreaTarget[2]/full$internalAllocation$leafAreaTarget[2], 0.5, tolerance = 1e-2)
  expect_equal(low$internalAllocation$leafAreaTarget[1], full$internalAllocation$leafAreaTarget[1], tolerance = 1e-3)
  expect_equal(low$internalAllocation$resproutingVigour, c(1, 0.5))
  # Self-thinning proceeds towards vigour*DBHStump/DBH
  low <- run(x_low, 1:120)
  full <- run(x, 1:120)
  expect_equal(low$above$N_resprouts[2], 0.5*15/low$above$DBH[2], tolerance = 1e-2)
  expect_equal(full$above$N_resprouts[2], 15/full$above$DBH[2], tolerance = 1e-2)
  # Sapwood growth capacity is limited by vigour (first day with growth, with complete foliage in both cases)
  first_SAgrowth <- function(x) {
    x$above$LAI_expanded[2] <- x$above$LAI_live[2] <- 2
    g <- growth(x, examplemeteo[1:150,], latitude = 41.82592, elevation = 100)$GrowthMortality$SAgrowth[,2]
    unname(g[g > 0][1])
  }
  expect_equal(first_SAgrowth(x_low)/first_SAgrowth(x), 0.5, tolerance = 0.05)
  # Vigour is kept when modifying parameters
  x_mod <- modifyInputParams(x_low, c("T1_179/Al2As" = 3000), FALSE)
  expect_equal(x_mod$internalAllocation$resproutingVigour, c(1, 0.5))
  # Input objects without vigour behave as having full vigour, and it is added to those of older versions
  x_old <- x
  x_old$internalAllocation$resproutingVigour <- NULL
  expect_equal(run(x_old)$internalAllocation$leafAreaTarget, run(x)$internalAllocation$leafAreaTarget)
  x_old$version <- "5.2.1"
  ia <- run(x_old)$internalAllocation
  expect_equal(ia$resproutingVigour, c(1, 1))
  expect_equal(row.names(ia), row.names(x$internalAllocation))
})

test_that("resprouting vigour is reset when resprouts become regular trees",{
  f <- emptyforest(ntree = 1, addcolumns = c("DBHStump", "NResprouts"))
  f$treeData$Species <- "Quercus ilex"
  f$treeData$N <- 500
  f$treeData$DBH <- 10
  f$treeData$Height <- 500
  f$treeData$DBHStump <- 10
  f$treeData$NResprouts <- 1
  f$treeData$Z50 <- 300
  f$treeData$Z95 <- 1500
  f <- medfate:::.checkForestColumns(f)
  x <- growthInput(f, examplesoil, SpParamsMED, control)
  x$internalAllocation$resproutingVigour <- 0.5
  conv <- medfate:::.convertMatureResprouts(f, x)
  expect_true(is.na(conv$xo$above$DBH_stump))
  expect_equal(conv$xo$internalAllocation$resproutingVigour, 1)
})

test_that("growth of resprouting trees is consistent between daily and subdaily carbon balance",{
  f <- emptyforest(ntree = 2, addcolumns = c("DBHStump", "NResprouts"))
  f$treeData$Species <- "Quercus ilex"
  f$treeData$N <- c(300, 500)
  f$treeData$DBH <- c(20, 1)
  f$treeData$Height <- c(900, 160)
  f$treeData$DBHStump <- c(NA, 15)
  f$treeData$NResprouts <- c(NA, 15)
  f$treeData$Z50 <- 300
  f$treeData$Z95 <- 1500
  control_sperry <- defaultControl("Sperry")
  control_sperry$verbose <- FALSE
  grow <- function(x, days) growth(x, examplemeteo[days,], latitude = 41.82592, elevation = 100, slope = 0, aspect = 0)
  # State in the growing season, after the expansion of preformed leaves
  x <- grow(growthInput(f, examplesoil, SpParamsMED, control_sperry), 1:150)$growthOutput
  # Growth of resprouts during one day without carbon limitation, given the proportion of potential leaf area
  grow_day <- function(subdaily, vigour = 1, prop_LAI = 0.5) {
    x$control$subdailyCarbonBalance <- subdaily
    x$internalAllocation$resproutingVigour[2] <- vigour
    x$above$LAI_expanded[2] <- prop_LAI*x$above$LAI_live[2]
    x$above$LAI_nocomp[2] <- 1e-6 # So that cambium growth is not limited by the proportion of leaf area
    x$internalAllocation$sapwoodAreaTarget[2] <- 1000
    x$internalCarbon$starchSapwood[2] <- 100
    g <- grow(x, 151)
    list(LA = unname(g$GrowthMortality$LAgrowth[1,2]), SA = unname(g$GrowthMortality$SAgrowth[1,2]),
         LAI_ratio_end = g$growthOutput$above$LAI_expanded[2]/x$above$LAI_live[2])
  }
  daily <- grow_day(FALSE)
  subdaily <- grow_day(TRUE)
  expect_gt(daily$LA, 0)
  expect_gt(daily$SA, 0)
  expect_equal(subdaily$LA, daily$LA, tolerance = 0.05)
  expect_equal(subdaily$SA, daily$SA, tolerance = 0.05)
  # Vigour limits sapwood growth in both cases
  expect_equal(grow_day(TRUE, vigour = 0.5)$SA/subdaily$SA, 0.5, tolerance = 0.05)
  # Leaf area does not grow beyond its potential value during the day
  expect_lte(grow_day(FALSE, prop_LAI = 0.999)$LAI_ratio_end, 1 + 1e-6)
  expect_lte(grow_day(TRUE, prop_LAI = 0.999)$LAI_ratio_end, 1 + 1e-6)
})

test_that("stump reserves support the growth of resprouting trees",{
  # Stump section increases storage capacity of resprouting trees only
  L <- c(1000, 500)
  V <- c(0.7, 0.3)
  capacity <- function(SA, ...) carbon_sapwoodStarchCapacity(SA, 160, L, V, 0.7, 0.2, ...)
  expect_gt(capacity(10, DBH = 1, N_resprouts = 15, DBH_stump = 15), capacity(10, DBH = 1, N_resprouts = 15))
  expect_equal(capacity(10, DBH = 15, DBH_stump = 15), capacity(10))
  # Sapwood area is used when larger than the stump section
  expect_equal(capacity(200, DBH = 5, N_resprouts = 15, DBH_stump = 10), capacity(200, DBH = 5, N_resprouts = 15))
  
  f <- emptyforest(ntree = 2, addcolumns = c("DBHStump", "NResprouts"))
  f$treeData$Species <- "Quercus pubescens"
  f$treeData$N <- 700
  f$treeData$DBH <- c(13, 1)
  f$treeData$Height <- c(700, 160)
  f$treeData$DBHStump <- c(NA, 13)
  f$treeData$NResprouts <- c(NA, 20)
  f$treeData$Z50 <- 300
  f$treeData$Z95 <- 1500
  x <- growthInput(f, examplesoil, SpParamsMED, control)
  x$above$LAI_expanded[2] <- 0
  # Resprouts produce leaves in the second year
  meteo <- rbind(examplemeteo, examplemeteo[1:200,])
  meteo$dates <- seq(as.Date("2001-01-01"), by = "day", length.out = nrow(meteo))
  g <- growth(x, meteo, latitude = 41.82592, elevation = 100)
  expect_gt(g$Plants$LAI[nrow(examplemeteo) + 200, 2], g$Plants$LAI[200, 2])
  
  # Biomass balance is closed when resprouts self-thin (winter days, without growth)
  for(d in 1:5) {
    ini <- carbon_carbonCompartments(x, "g_m2")$TotalBiomass[2]
    n_ini <- x$above$N_resprouts[2]
    gd <- growth_day(x, as.character(examplemeteo$dates[d]), unlist(examplemeteo[d,-1]),
                     latitude = 41.82592, elevation = 100, slope = 0, aspect = 0)
    expect_lt(x$above$N_resprouts[2], n_ini)
    fin <- carbon_carbonCompartments(x, "g_m2")$TotalBiomass[2]
    expect_lt(abs((fin - ini) - gd$PlantBiomassBalance$CohortBiomassBalance[2]), 1e-5)
  }
})
