.checkForestColumns <-function(forest) {
  ntree <- nrow(forest$treeData)
  if(!("Z100" %in% names(forest$treeData))) forest$treeData$Z100 <- as.numeric(rep(NA, ntree))
  if(!("Age" %in% names(forest$treeData))) forest$treeData$Age <- as.numeric(rep(NA, ntree))
  if(!("ObsID" %in% names(forest$treeData))) forest$treeData$ObsID <- as.character(rep(NA, ntree))
  if(!("DBHStump" %in% names(forest$treeData))) forest$treeData$DBHStump <- as.numeric(rep(NA, ntree))
  if(!("NResprouts" %in% names(forest$treeData))) forest$treeData$NResprouts <- as.numeric(rep(NA, ntree))
  forest$treeData <- forest$treeData[,c("Species", "N", "DBH", "DBHStump", "NResprouts", "Height", "Z50", "Z95","Z100", "Age", "ObsID")]
  nshrub <- nrow(forest$shrubData)
  if(!("Z100" %in% names(forest$shrubData))) forest$shrubData$Z100 <- as.numeric(rep(NA, nshrub))
  if(!("Age" %in% names(forest$shrubData))) forest$shrubData$Age <- as.numeric(rep(NA, nshrub))
  if(!("ObsID" %in% names(forest$shrubData))) forest$shrubData$ObsID <- as.character(rep(NA, nshrub))
  forest$shrubData <- forest$shrubData[,c("Species", "Cover", "Height", "Z50", "Z95","Z100", "Age", "ObsID")]
  return(forest)
}

.ageSnagCohorts<-function(xo) {
  oldSnagData <- xo$internalSnags
  if(nrow(oldSnagData)>0) {
    oldSnagData$DeathAge <- oldSnagData$DeathAge + 1
  }
  ## Creates new snags
  newSnagData <- data.frame(Species = xo$cohorts$Name,
                            DBH = xo$above$DBH,
                            Height = xo$above$H,
                            DeathAge = rep(1, nrow(xo$above)),
                            SmallBranches = xo$internalMortality$Snag_smallbranches,
                            LargeWood = xo$internalMortality$Snag_largewood)
  if(nrow(newSnagData)>0) {
    ## Sets missing values for small branches or large wood to zero
    newSnagData$SmallBranches[is.na(newSnagData$SmallBranches)] <-0
    newSnagData$LargeWood[is.na(newSnagData$LargeWood)] <-0
    ## Removes cohorts with zero necromass
    newSnagData <- newSnagData[newSnagData$SmallBranches > 0 | newSnagData$LargeWood > 0, , drop = FALSE]
  }
  
  mergedSnagData <- rbind(oldSnagData, newSnagData)
  row.names(mergedSnagData) <- NULL
  return(mergedSnagData)
}

# TO BE IMPROVED!
.snagFall<-function(snagData, litterData) {
  if(nrow(snagData)>0) {
    for(s in 1:nrow(snagData)) {
      # Determine branch fall and large wood fall
      speciesSnag <- snagData$Species[s]
      dbhSnag <- snagData$DBH[s]
      ageSnag <- snagData$DeathAge[s]
      smallBranchFallAmount <- 0.0
      largeWoodFallAmount <- 0.0
      decayClass <- 1 # Class 1: Standing dead tree with most of its branches intact
      if(ageSnag >= 4  && ageSnag < 10) { # Class 2: Dead tree with  < 50% branch left and loose bark
        decayClass <- 2
        if(ageSnag == 4) smallBranchFallAmount <- snagData$SmallBranches[s]/2 # 50% of branches fall at age 5
      } else if(ageSnag >= 10 && ageSnag < 20) { # Class 3 : dead tree without branches or bark
        decayClass <- 3
        if(ageSnag == 10) smallBranchFallAmount <- snagData$SmallBranches[s] # All branches fall at age 10  
      } else if(ageSnag >= 20 && ageSnag < 30) { # Class 4/5: Broken stem
        decayClass <- 4
        if(ageSnag == 20) largeWoodFallAmount <- snagData$LargeWood[s]/2 # 50% of large wood falls
      } else if(ageSnag >= 30) {
        decayClass <- 5
      }
      if(!is.na(dbhSnag)) {
        p_fall<- decomposition_snagFallProbability(DBH = dbhSnag, decayClass = decayClass)
      } else {
        p_fall <- 0.5
      }
      # To prevent infinite accumulation of snag cohorts
      if(ageSnag > 50) p_fall <- 1.0
      if(runif(1) < p_fall) { # If falls, all remaining wood goes to the ground
        largeWoodFallAmount <- snagData$LargeWood[s]
        smallBranchFallAmount <- snagData$SmallBranches[s]
      }
      # Remove branch fall and large wood fall from snag data
      snagData$SmallBranches[s] = snagData$SmallBranches[s] - smallBranchFallAmount
      snagData$LargeWood[s] = snagData$LargeWood[s] - largeWoodFallAmount
      # Add branch fall and large wood fall to litter data
      if(speciesSnag %in% litterData$Species) {
        row <- which(litterData$Species==speciesSnag)
        litterData$SmallBranches[row] = litterData$SmallBranches[row] + smallBranchFallAmount
        litterData$LargeWood[row] = litterData$LargeWood[row] + largeWoodFallAmount 
      } else { ## Create new row
        litterData <- rbind(litterData,
                            data.frame(Species = speciesSnag, Leaves = 0, Twigs = 0, 
                                       SmallBranches = smallBranchFallAmount,
                                       LargeWood = largeWoodFallAmount, 
                                       CoarseRoots = 0))
      }
    }
    # Remove snags that do not have remaining mass
    snagData <- snagData[snagData$SmallBranches>0 | snagData$LargeWood>0, , drop = FALSE]
  }
  return(list(snagData = snagData, litterData = litterData))
}
# Converts resprouting tree cohorts whose resprouts have reached the stump diameter into regular tree cohorts,
# where density is stem density. Per-individual state variables are rescaled from per stump to per stem.
.convertMatureResprouts <- function(forest, xo) {
  if(!all(c("DBH_stump", "N_resprouts") %in% names(xo$above))) return(list(forest = forest, xo = xo))
  nt <- nrow(forest$treeData)
  if(nt == 0) return(list(forest = forest, xo = xo))
  at <- xo$above[1:nt, , drop = FALSE]
  conv <- !is.na(at$DBH_stump) & !is.na(at$N_resprouts) & !is.na(at$DBH) & (at$DBH >= at$DBH_stump)
  if(sum(conv) == 0) return(list(forest = forest, xo = xo))
  iconv <- which(conv) # Tree cohorts come first in xo, in the same order as forest$treeData
  nr <- xo$above$N_resprouts[iconv]
  # Forest object
  forest$treeData$N[iconv] <- forest$treeData$N[iconv]*nr
  if("DBHStump" %in% names(forest$treeData)) forest$treeData$DBHStump[iconv] <- NA
  if("NResprouts" %in% names(forest$treeData)) forest$treeData$NResprouts[iconv] <- NA
  # Growth input object (densities and per-individual state)
  xo$above$N[iconv] <- xo$above$N[iconv]*nr
  xo$above$DBH_stump[iconv] <- NA
  xo$above$N_resprouts[iconv] <- NA
  xo$above$SA[iconv] <- xo$above$SA[iconv]/nr
  for(v in c("fineRootBiomass", "coarseRootSoilVolume")) {
    if(v %in% names(xo$below)) xo$below[[v]][iconv] <- xo$below[[v]][iconv]/nr
  }
  for(v in c("leafAreaTarget", "leafAreaPreformed", "leafAreaSenescence", "sapwoodAreaTarget", "fineRootBiomassTarget")) {
    if(v %in% names(xo$internalAllocation)) xo$internalAllocation[[v]][iconv] <- xo$internalAllocation[[v]][iconv]/nr
  }
  if("resproutingVigour" %in% names(xo$internalAllocation)) xo$internalAllocation$resproutingVigour[iconv] <- 1
  return(list(forest = forest, xo = xo))
}
.nextYearForest<-function(forest, xo, SpParams, control,
                          planted_forest = emptyforest(addcolumns = c("Z100", "Age", "ObsID")),
                          recr_forest = emptyforest(addcolumns = c("Z100", "Age", "ObsID")),
                          resp_forest = emptyforest(addcolumns = c("Z100", "Age", "ObsID"))) {
  
  #Check completeness of columns in forest objects
  forest <- .checkForestColumns(forest)
  planted_forest <- .checkForestColumns(planted_forest)
  recr_forest <- .checkForestColumns(recr_forest)
  resp_forest <- .checkForestColumns(resp_forest)
  
  #Vigour of new resprouting cohorts: square root of the proportion of PAR reaching the ground under remaining plants
  resprouting_vigour <- 1
  if((nrow(resp_forest$treeData) > 0) && ((nrow(forest$treeData) + nrow(forest$shrubData)) > 0)) {
    resprouting_vigour <- sqrt(light_PARground(forest, SpParams)/100)
  }
  
  #Determine offsets
  treeOffset <- 0
  shrubOffset <- 0
  coh_names <- row.names(xo$cohorts)
  ctype <- .cohortType(coh_names)
  isTree <- ctype=="tree"
  isShrub <- ctype=="shrub"
  if(length(coh_names)>0) {
    coh_numbers <- sapply(strsplit(coh_names, "_"), function(x) {
      as.numeric(substr(x[[1]], 2, nchar(x[[1]])))
    })
    if(sum(isTree)>0) treeOffset <- max(coh_numbers[isTree])
    if(sum(isShrub)>0) shrubOffset <- max(coh_numbers[isShrub])
  } 
  
  # 1. Remove empty cohorts if required
  emptyTrees <- rep(FALSE, nrow(forest$treeData))
  emptyShrubs <- rep(FALSE, nrow(forest$shrubData))
  # print(forest)
  if(control$removeEmptyCohorts) {
    emptyTrees <- (forest$treeData$N < control$minimumTreeCohortDensity)
    if(control$keepCohortsWithObsID) { # Exclude from removal if cohort has non-missing ObsID
      if("ObsID" %in% names(forest$treeData)) {
        emptyTrees[!is.na(forest$treeData$ObsID)] <- FALSE
      }
    }
    if(control$shrubDynamics) {
      emptyShrubs <- (forest$shrubData$Cover < control$minimumShrubCohortCover)
      if(control$keepCohortsWithObsID) { # Exclude from removal if cohort has non-missing ObsID
        if("ObsID" %in% names(forest$shrubData)) {
          emptyShrubs[!is.na(forest$shrubData$ObsID)] <- FALSE
        }
      }
    }
  }
  emptyCohorts <- c(emptyTrees, emptyShrubs)

  # 1.1 Convert resprouting tree cohorts reaching stump diameter into regular tree cohorts
  conv <- .convertMatureResprouts(forest, xo)
  forest <- conv$forest
  xo <- conv$xo

  # print(emptyTrees)
  # print(emptyShrubs)
  if(sum(emptyCohorts)>0) {
    forest$treeData <- forest$treeData[!emptyTrees,, drop=FALSE] 
    forest$shrubData <- forest$shrubData[!emptyShrubs,, drop=FALSE] 
    # Remove from growth input object
    xo$cohorts <- xo$cohorts[!emptyCohorts, , drop=FALSE] 
    xo$above <- xo$above[!emptyCohorts, , drop=FALSE] 
    xo$below <- xo$below[!emptyCohorts, , drop=FALSE] 
    xo$belowLayers$V <- xo$belowLayers$V[!emptyCohorts, , drop=FALSE] 
    xo$belowLayers$L <- xo$belowLayers$L[!emptyCohorts, , drop=FALSE] 
    if(control$transpirationMode!="Granier") {
      xo$belowLayers$VGrhizo_kmax <- xo$belowLayers$VGrhizo_kmax[!emptyCohorts, , drop=FALSE]
      xo$belowLayers$VCroot_kmax <- xo$belowLayers$VCroot_kmax[!emptyCohorts, , drop=FALSE]
      xo$belowLayers$RhizoPsi <- xo$belowLayers$RhizoPsi[!emptyCohorts, , drop=FALSE]
    }
    xo$belowLayers$Wpool <- xo$belowLayers$Wpool[!emptyCohorts, , drop=FALSE]
    xo$paramsPhenology <- xo$paramsPhenology[!emptyCohorts,, drop=FALSE]
    xo$paramsAnatomy <- xo$paramsAnatomy[!emptyCohorts,, drop=FALSE]
    xo$paramsInterception <- xo$paramsInterception[!emptyCohorts,, drop=FALSE]
    xo$paramsTranspiration <- xo$paramsTranspiration[!emptyCohorts,, drop=FALSE]
    xo$paramsWaterStorage <- xo$paramsWaterStorage[!emptyCohorts,, drop=FALSE]
    xo$paramsGrowth <- xo$paramsGrowth[!emptyCohorts,, drop=FALSE]
    xo$paramsAllometries <- xo$paramsAllometries[!emptyCohorts,, drop=FALSE]
    xo$internalPhenology <- xo$internalPhenology[!emptyCohorts,, drop=FALSE]
    xo$internalWater <- xo$internalWater[!emptyCohorts,, drop=FALSE]
    xo$internalCarbon <- xo$internalCarbon[!emptyCohorts,, drop=FALSE]
    xo$internalAllocation <- xo$internalAllocation[!emptyCohorts,, drop=FALSE]
    xo$internalMortality <- xo$internalMortality[!emptyCohorts,, drop=FALSE]
  }
  
  
  # 2.1 Generate above-ground data
  #planted
  planted_above <- forest2aboveground(planted_forest, SpParams, NA, TRUE)
  row.names(planted_above) <- plant_ID(planted_forest, SpParams, treeOffset, shrubOffset)
  treeOffset <- treeOffset + nrow(planted_forest$treeData)
  shrubOffset <- shrubOffset + nrow(planted_forest$shrubData)
  #recruitment
  # print(recr_forest)
  recr_above <- forest2aboveground(recr_forest, SpParams, NA, TRUE)
  row.names(recr_above) <- plant_ID(recr_forest, SpParams, treeOffset, shrubOffset)
  treeOffset <- treeOffset + nrow(recr_forest$treeData)
  shrubOffset <- shrubOffset + nrow(recr_forest$shrubData)
  #resprouting
  # print(resp_forest)
  resp_above <- forest2aboveground(resp_forest, SpParams, NA, TRUE)
  row.names(resp_above) <- plant_ID(resp_forest, SpParams, treeOffset, shrubOffset)
  resp_above$LAI_expanded <- rep(0.0, nrow(resp_above)) ## Replace estimated LAI by zero to force leaf area growth in resprouts
  treeOffset <- treeOffset + nrow(resp_forest$treeData)
  shrubOffset <- shrubOffset + nrow(resp_forest$shrubData)
  #surviving
  forest_above <- forest2aboveground(forest, SpParams, NA, TRUE)
  row.names(forest_above) <- row.names(xo$cohorts)
  forest_above$LAI_live[!is.na(forest_above$DBH)] <- xo$above$LAI_live[!is.na(forest_above$DBH)]
  forest_above$LAI_expanded[!is.na(forest_above$DBH)] <- xo$above$LAI_expanded[!is.na(forest_above$DBH)]
  forest_above$LAI_nocomp[!is.na(forest_above$DBH)] <- xo$above$LAI_nocomp[!is.na(forest_above$DBH)]
  if(control$shrubDynamics) {
    forest_above$LAI_live[is.na(forest_above$DBH)] <- xo$above$LAI_live[is.na(forest_above$DBH)]
    forest_above$LAI_expanded[is.na(forest_above$DBH)] <- xo$above$LAI_expanded[is.na(forest_above$DBH)]
    forest_above$LAI_nocomp[is.na(forest_above$DBH)] <- xo$above$LAI_nocomp[is.na(forest_above$DBH)]
  }

  # 2.2 Merge aboveground data (first trees)
  above_all <- rbind(forest_above[!is.na(forest_above$DBH),, drop = FALSE], 
                     planted_above[!is.na(planted_above$DBH),, drop = FALSE],
                     recr_above[!is.na(recr_above$DBH),, drop = FALSE],
                     resp_above[!is.na(resp_above$DBH),, drop = FALSE],
                     forest_above[is.na(forest_above$DBH),, drop = FALSE],
                     planted_above[is.na(planted_above$DBH),, drop = FALSE],
                     recr_above[is.na(recr_above$DBH),, drop = FALSE],
                     resp_above[is.na(resp_above$DBH),, drop = FALSE])
  
  # 3. Logical vector for replacement
  repl_vec <- c(rep(TRUE, nrow(forest$treeData)),
                rep(FALSE, nrow(planted_forest$treeData)),
                rep(FALSE, nrow(recr_forest$treeData)),
                rep(FALSE, nrow(resp_forest$treeData)),
                rep(control$shrubDynamics, nrow(forest$shrubData)),
                rep(FALSE, nrow(planted_forest$shrubData)),
                rep(FALSE, nrow(recr_forest$shrubData)),
                rep(FALSE, nrow(resp_forest$shrubData)))
  sel_vec <- c(rep(TRUE, nrow(forest$treeData)),
               rep(control$shrubDynamics, nrow(forest$shrubData)))
  
  
  # 4.1 Increase forest age for existing cohorts
  forest$treeData$Age <- forest$treeData$Age + 1
  forest$shrubData$Age <- forest$shrubData$Age + 1
  
  # 4.2 Merge cohorts in forest object
  forest$treeData <- rbind(forest$treeData, planted_forest$treeData, recr_forest$treeData, resp_forest$treeData)
  row.names(forest$treeData) <- NULL
  forest$shrubData <- rbind(forest$shrubData, planted_forest$shrubData, recr_forest$shrubData, resp_forest$shrubData)
  row.names(forest$shrubData) <- NULL

  # 4.3 Copy seedling bank from recr_forest
  if(!is.null(recr_forest$seedlingBank)) {
    forest$seedlingBank <- recr_forest$seedlingBank
  }
  
  # 5.1 Prepare growth input for next year
  FCCSprops = fuel_FCCS(forest, SpParams);
  treeZ50 <- forest$treeData$Z50
  treeZ95 <- forest$treeData$Z95
  treeZ100 <- rep(NA, nrow(forest$treeData))
  if("Z100" %in% names(forest$treeData)) treeZ100 <- forest$treeData$Z100
  shrubZ50 <- forest$shrubData$Z50
  shrubZ95 <- forest$shrubData$Z95
  shrubZ100 <- rep(NA, nrow(forest$shrubData))
  if("Z100" %in% names(forest$shrubData)) shrubZ100 <- forest$shrubData$Z100
  herbZ50 <- numeric(0)
  herbZ95 <- numeric(0)
  herbZ100 <- numeric(0)
  if("herbData" %in% names(forest)) {
    herbZ50 <- forest$herbData$Z50
    herbZ95 <- forest$herbData$Z95
    herbZ100 <- rep(NA, nrow(forest$herbData))
    if("Z100" %in% names(forest$herbData)) herbZ100 <- forest$herbData$Z100
  }
  
  # Add new snag cohorts from mortality and increment snag age
  pooled_snags <- .ageSnagCohorts(xo)
  # Process snag fall and add new litter
  snag_fall <- .snagFall(pooled_snags, xo$internalLitter)
  forest$snagData <- snag_fall$snagData
  forest$litterData <- snag_fall$litterData
  # Add SOC pools to forest
  forest$SOCData <- xo$internalSOC
  
  
  xi <- .growthInput(above = above_all, 
                     Z50 = c(treeZ50, shrubZ50, herbZ50),
                     Z95 = c(treeZ95, shrubZ95, herbZ95),
                     Z100 = c(treeZ100, shrubZ100, herbZ100),
                     xo$soil, forest$snagData, forest$litterData, forest$SOCData, FCCSprops, 
                     SpParams, control)
  if("herbLAI" %in% names(xo)) xi$herbLAI <- xo$herbLAI
  if("herbLAImax" %in% names(xo)) xi$herbLAImax <- xo$herbLAImax
  

  
  # 5.2 Replace previous state for surviving cohorts (except age)
  xi$cohorts[repl_vec,] <- xo$cohorts[sel_vec,, drop=FALSE]
  xi$above[repl_vec, (names(xi$above)!="Age")] <- xo$above[sel_vec,(names(xo$above)!="Age"), drop=FALSE]
  xi$below[repl_vec,] <- xo$below[sel_vec,, drop=FALSE]
  xi$belowLayers$V[repl_vec,] <- xo$belowLayers$V[sel_vec,, drop=FALSE]
  xi$belowLayers$L[repl_vec,] <- xo$belowLayers$L[sel_vec,, drop=FALSE]
  if(control$transpirationMode!="Granier") {
    xi$belowLayers$VGrhizo_kmax[repl_vec,] <- xo$belowLayers$VGrhizo_kmax[sel_vec,, drop=FALSE]
    xi$belowLayers$VCroot_kmax[repl_vec,] <- xo$belowLayers$VCroot_kmax[sel_vec,, drop=FALSE]
    xi$belowLayers$RhizoPsi[repl_vec,] <- xo$belowLayers$RhizoPsi[sel_vec,, drop=FALSE]
  }
  xi$belowLayers$Wpool[repl_vec,] <- xo$belowLayers$Wpool[sel_vec,, drop=FALSE]
  xi$paramsPhenology[repl_vec,] <- xo$paramsPhenology[sel_vec,, drop=FALSE]
  xi$paramsAnatomy[repl_vec,] <- xo$paramsAnatomy[sel_vec,, drop=FALSE]
  xi$paramsInterception[repl_vec,] <- xo$paramsInterception[sel_vec,, drop=FALSE]
  xi$paramsTranspiration[repl_vec,] <- xo$paramsTranspiration[sel_vec,, drop=FALSE]
  xi$paramsWaterStorage[repl_vec,] <- xo$paramsWaterStorage[sel_vec,, drop=FALSE]
  xi$paramsGrowth[repl_vec,] <- xo$paramsGrowth[sel_vec,, drop=FALSE]
  xi$paramsAllometries[repl_vec,] <- xo$paramsAllometries[sel_vec,, drop=FALSE]
  xi$internalPhenology[repl_vec,] <- xo$internalPhenology[sel_vec,, drop=FALSE]
  xi$internalWater[repl_vec,] <- xo$internalWater[sel_vec,, drop=FALSE]
  xi$internalCarbon[repl_vec,] <- xo$internalCarbon[sel_vec,, drop=FALSE]
  xi$internalAllocation[repl_vec,] <- xo$internalAllocation[sel_vec,, drop=FALSE]
  
  # 5.3 Set vigour of new resprouting trees (the last ones among trees)
  ntree <- nrow(forest$treeData)
  if(nrow(resp_forest$treeData) > 0) {
    xi$internalAllocation$resproutingVigour[(ntree - nrow(resp_forest$treeData) + 1):ntree] <- resprouting_vigour
  }
  
  # This causes loss of cohort identity and reinitizalization of vegetation state variables
  # except for cohorts with ObsID when control variable 'keepCohortsWithObsID = TRUE'
  if(control$dynamicallyMergeCohorts) {
    merged_forest <- forest
    merged_forest$treeData$ResproutingVigour <- xi$internalAllocation$resproutingVigour[seq_len(ntree)]
    merged_forest <- forest_mergeTrees(merged_forest, byDBHclass = TRUE, keepCohortsWithObsID = control$keepCohortsWithObsID)
    merged_forest <- forest_mergeShrubs(merged_forest, byHeightclass = TRUE, keepCohortsWithObsID = control$keepCohortsWithObsID)
    merged_vigour <- merged_forest$treeData$ResproutingVigour
    merged_forest$treeData$ResproutingVigour <- NULL
    # Only replace growth input if merging caused a reduction in woody cohorts
    if((nrow(merged_forest$treeData) < nrow(forest$treeData)) || (nrow(merged_forest$shrubData) < nrow(forest$shrubData))) {
      xi_merged <- growthInput(merged_forest, xo$soil, SpParams, control)
      # Resprouting vigour cannot be initialized from the forest object
      xi_merged$internalAllocation$resproutingVigour[seq_along(merged_vigour)] <- merged_vigour
      if(control$keepCohortsWithObsID && ("ObsID" %in% names(xi$above))) { # Try to copy values from spared cohorts into new growth input
        # Determine sel_vec for spared cohorts
        sel_vec <- rep(FALSE, nrow(xi$above))
        sel_vec[!is.na(xi$above$ObsID)] <- TRUE
        repl_vec <- rep(FALSE, nrow(xi_merged$above))
        repl_vec[!is.na(xi_merged$above$ObsID)] <- TRUE
        
        # Replace previous state for spared cohorts
        xi_merged$cohorts[repl_vec,] <- xi$cohorts[sel_vec,, drop=FALSE]
        xi_merged$above[repl_vec,] <- xi$above[sel_vec,, drop=FALSE]
        xi_merged$below[repl_vec,] <- xi$below[sel_vec,, drop=FALSE]
        xi_merged$belowLayers$V[repl_vec,] <- xi$belowLayers$V[sel_vec,, drop=FALSE]
        xi_merged$belowLayers$L[repl_vec,] <- xi$belowLayers$L[sel_vec,, drop=FALSE]
        if(control$transpirationMode!="Granier") {
          xi_merged$belowLayers$VGrhizo_kmax[repl_vec,] <- xi$belowLayers$VGrhizo_kmax[sel_vec,, drop=FALSE]
          xi_merged$belowLayers$VCroot_kmax[repl_vec,] <- xi$belowLayers$VCroot_kmax[sel_vec,, drop=FALSE]
          xi_merged$belowLayers$RhizoPsi[repl_vec,] <- xi$belowLayers$RhizoPsi[sel_vec,, drop=FALSE]
        }
        xi_merged$belowLayers$Wpool[repl_vec,] <- xi$belowLayers$Wpool[sel_vec,, drop=FALSE]
        xi_merged$paramsPhenology[repl_vec,] <- xi$paramsPhenology[sel_vec,, drop=FALSE]
        xi_merged$paramsAnatomy[repl_vec,] <- xi$paramsAnatomy[sel_vec,, drop=FALSE]
        xi_merged$paramsInterception[repl_vec,] <- xi$paramsInterception[sel_vec,, drop=FALSE]
        xi_merged$paramsTranspiration[repl_vec,] <- xi$paramsTranspiration[sel_vec,, drop=FALSE]
        xi_merged$paramsWaterStorage[repl_vec,] <- xi$paramsWaterStorage[sel_vec,, drop=FALSE]
        xi_merged$paramsGrowth[repl_vec,] <- xi$paramsGrowth[sel_vec,, drop=FALSE]
        xi_merged$paramsAllometries[repl_vec,] <- xi$paramsAllometries[sel_vec,, drop=FALSE]
        xi_merged$internalPhenology[repl_vec,] <- xi$internalPhenology[sel_vec,, drop=FALSE]
        xi_merged$internalWater[repl_vec,] <- xi$internalWater[sel_vec,, drop=FALSE]
        xi_merged$internalCarbon[repl_vec,] <- xi$internalCarbon[sel_vec,, drop=FALSE]
        xi_merged$internalAllocation[repl_vec,] <- xi$internalAllocation[sel_vec,, drop=FALSE]
      }
      # Replace growthInput and forest by the one after merging
      forest <- merged_forest
      xi <- xi_merged
    }
  }
  return(list(forest = forest, xi = xi))
}

.summarizeCohorts<-function(step, 
                            treeTableYear, shrubTableYear,
                            deadTreeTableYear, deadShrubTableYear,
                            cutTreeTableYear, cutShrubTableYear) {
  treecohnames = unique(c(treeTableYear$Cohort,deadTreeTableYear$Cohort))
  if(!is.null(cutTreeTableYear)) treecohnames = unique(c(treecohnames, cutTreeTableYear$Cohort))
  shrubcohnames = unique(c(shrubTableYear$Cohort,deadShrubTableYear$Cohort))
  if(!is.null(cutShrubTableYear)) shrubcohnames = unique(c(shrubcohnames, cutShrubTableYear$Cohort))
  cohnames = c(treecohnames, shrubcohnames)
  isTree = c(rep(TRUE, length(treecohnames)), rep(FALSE, length(shrubcohnames)))
  cohortSummary = data.frame("Step" = rep(step, length(cohnames)),
                             "Species" = rep(NA, length(cohnames)),
                             "Cohort" = cohnames,
                             "TreeDensityLive" = rep(0, length(cohnames)),
                             "TreeStemDensityLive" = rep(0, length(cohnames)),
                             "TreeBasalAreaLive"= rep(0, length(cohnames)),
                             "ShrubCoverLive"= rep(0, length(cohnames)),
                             "BasalAreaDead" = rep(0, length(cohnames)),
                             "ShrubCoverDead" = rep(0, length(cohnames)),
                             "BasalAreaCut" = rep(0, length(cohnames)),
                             "ShrubCoverCut" = rep(0, length(cohnames)))
  cohortSummary$ShrubCoverLive[isTree] = NA
  cohortSummary$ShrubCoverDead[isTree] = NA
  cohortSummary$ShrubCoverCut[isTree] = NA
  cohortSummary$TreeDensityLive[!isTree] = NA
  cohortSummary$TreeStemDensityLive[!isTree] = NA
  cohortSummary$TreeBasalAreaLive[!isTree] = NA
  cohortSummary$BasalAreaDead[!isTree] = NA
  cohortSummary$BasalAreaCut[!isTree] = NA
  
  # Stem density (including resprouts) is used for live basal area
  stems_live = .stemDensity(treeTableYear$N, treeTableYear$DBHStump, treeTableYear$NResprouts)
  ba_live = .treeBasalArea(stems_live, treeTableYear$DBH)
  for(i in 1:nrow(treeTableYear)) {
    icoh = which(cohortSummary$Cohort==treeTableYear$Cohort[i])
    cohortSummary$Cohort[icoh] = treeTableYear$Cohort[i]
    cohortSummary$Species[icoh] = treeTableYear$Species[i]
    cohortSummary$TreeDensityLive[icoh] = treeTableYear$N[i]
    cohortSummary$TreeStemDensityLive[icoh] = stems_live[i]
    cohortSummary$TreeBasalAreaLive[icoh] = ba_live[i]
  }
  for(i in 1:nrow(shrubTableYear)) {
    icoh = which(cohortSummary$Cohort==shrubTableYear$Cohort[i])
    cohortSummary$Cohort[icoh] = shrubTableYear$Cohort[i]
    cohortSummary$Species[icoh] = shrubTableYear$Species[i]
    cohortSummary$ShrubCoverLive[icoh] = shrubTableYear$Cover[i]
  }
  ba_dead = .treeBasalArea(deadTreeTableYear$N, deadTreeTableYear$DBH)
  for(i in 1:nrow(deadTreeTableYear)) {
    icoh = which(cohortSummary$Cohort==deadTreeTableYear$Cohort[i])
    cohortSummary$Cohort[icoh] = deadTreeTableYear$Cohort[i]
    cohortSummary$Species[icoh] = deadTreeTableYear$Species[i]
    cohortSummary$BasalAreaDead[icoh] = ba_dead[i]
  }
  for(i in 1:nrow(deadShrubTableYear)) {
    icoh = which(cohortSummary$Cohort==deadShrubTableYear$Cohort[i])
    cohortSummary$Cohort[icoh] = deadShrubTableYear$Cohort[i]
    cohortSummary$Species[icoh] = deadShrubTableYear$Species[i]
    cohortSummary$ShrubCoverDead[icoh] = deadShrubTableYear$Cover[i]
  }
  if(!is.null(cutTreeTableYear)) {
    ba_cut = .treeBasalArea(cutTreeTableYear$N, cutTreeTableYear$DBH)
    for(i in 1:nrow(cutTreeTableYear)) {
      icoh = which(cohortSummary$Cohort==cutTreeTableYear$Cohort[i])
      cohortSummary$Cohort[icoh] = cutTreeTableYear$Cohort[i]
      cohortSummary$Species[icoh] = cutTreeTableYear$Species[i]
      cohortSummary$BasalAreaCut[icoh] = ba_cut[i]
    }
  }
  if(!is.null(cutShrubTableYear)) {
    for(i in 1:nrow(cutShrubTableYear)) {
      icoh = which(cohortSummary$Cohort==cutShrubTableYear$Cohort[i])
      cohortSummary$Cohort[icoh] = cutShrubTableYear$Cohort[i]
      cohortSummary$Species[icoh] = cutShrubTableYear$Species[i]
      cohortSummary$ShrubCoverCut[icoh] = cutShrubTableYear$Cover[i]
    }
  }
  return(cohortSummary)
}
.summarizeSpecies<-function(step, cohSum, x, SpParams) {
  nl_sp = tapply(cohSum$TreeDensityLive, cohSum$Species, sum, na.rm=FALSE)
  nsl_sp = tapply(cohSum$TreeStemDensityLive, cohSum$Species, sum, na.rm=FALSE)
  bal_sp = tapply(cohSum$TreeBasalAreaLive, cohSum$Species, sum, na.rm=FALSE)
  bad_sp = tapply(cohSum$BasalAreaDead, cohSum$Species, sum, na.rm=FALSE)
  bac_sp = tapply(cohSum$BasalAreaCut, cohSum$Species, sum, na.rm=FALSE)
  shl_sp = tapply(cohSum$ShrubCoverLive, cohSum$Species, sum, na.rm=FALSE)
  shd_sp = tapply(cohSum$ShrubCoverDead, cohSum$Species, sum, na.rm=FALSE)
  shc_sp = tapply(cohSum$ShrubCoverCut, cohSum$Species, sum, na.rm=FALSE)
  spSumYear <-data.frame("Step" = rep(step, length(bal_sp)),
                         "Species" = names(bal_sp),
                         "NumCohorts" = as.numeric(table(cohSum$Species)),
                         "TreeDensityLive"= as.numeric(nl_sp),
                         "TreeStemDensityLive"= as.numeric(nsl_sp),
                         "TreeBasalAreaLive"= as.numeric(bal_sp),
                         "ShrubCoverLive"= as.numeric(shl_sp),
                         "BasalAreaDead" = as.numeric(bad_sp),
                         "ShrubCoverDead" = as.numeric(shd_sp),
                         "BasalAreaCut" = as.numeric(bac_sp),
                         "ShrubCoverCut" = as.numeric(shc_sp))
}
.summarizeStand<-function(step, cohSum, x) {
  isTree = !is.na(x$above$DBH)
  HB = .hartBeckingIndex(x$above$N[isTree], x$above$H[isTree], x$above$DBH[isTree])
  domH = .dominantTreeHeight(x$above$N[isTree], x$above$H[isTree], x$above$DBH[isTree])
  domDBH = .dominantTreeDiameter(x$above$N[isTree], x$above$DBH[isTree])
  qmDBH = .quadraticMeanTreeDiameter(x$above$N[isTree], x$above$DBH[isTree])
  standSumYear = data.frame("Step" = step,
                            "NumTreeSpecies" = length(unique(x$above$SP[isTree])),
                            "NumTreeCohorts" = sum(isTree),
                            "NumShrubSpecies" = length(unique(x$above$SP[!isTree])),
                            "NumShrubCohorts" = sum(!isTree),
                            "TreeDensityLive"= sum(cohSum$TreeDensityLive, na.rm = TRUE),
                            "TreeStemDensityLive"= sum(cohSum$TreeStemDensityLive, na.rm = TRUE),
                            "TreeBasalAreaLive"= sum(cohSum$TreeBasalAreaLive, na.rm = TRUE),
                            "DominantTreeHeight"= domH,
                            "DominantTreeDiameter"= domDBH,
                            "QuadraticMeanTreeDiameter"= qmDBH,
                            "HartBeckingIndex"= HB,
                            "ShrubCoverLive"= sum(cohSum$ShrubCoverLive, na.rm=TRUE),
                            "BasalAreaDead" = sum(cohSum$BasalAreaDead, na.rm=TRUE),
                            "ShrubCoverDead" = sum(cohSum$ShrubCoverDead, na.rm=TRUE),
                            "BasalAreaCut" = sum(cohSum$BasalAreaCut, na.rm=TRUE),
                            "ShrubCoverCut" = sum(cohSum$ShrubCoverCut, na.rm=TRUE))
}

.addResproutColumns<-function(tab, x, range) {
  n <- length(range)
  tab$DBHStump <- as.numeric(rep(NA, n))
  tab$NResprouts <- as.numeric(rep(NA, n))
  if(n > 0) {
    if("DBH_stump" %in% names(x$above)) tab$DBHStump <- x$above$DBH_stump[range]
    if("N_resprouts" %in% names(x$above)) tab$NResprouts <- x$above$N_resprouts[range]
  }
  return(tab)
}
.stemDensity<-function(N, DBHStump, NResprouts) {
  isResprout <- !is.na(DBHStump) & !is.na(NResprouts)
  stems <- N
  stems[isResprout] <- N[isResprout]*NResprouts[isResprout]
  return(stems)
}
.createTreeTable<-function(step, year, x) {
  range <- numeric(0)
  ctype  <- .cohortType(row.names(x$cohorts))
  isTree <- ctype=="tree"
  if(sum(isTree)>0) range <- 1:sum(isTree)

  tt<-data.frame(Step = rep(step, length(range)), 
                 Year = rep(year, length(range)),
                 Cohort = row.names(x$cohorts)[range],
                 Species = x$cohorts$Name[range],
                 DBH = x$above$DBH[range],
                 Height = x$above$H[range],
                 N = x$above$N[range],
                 Z50 = x$below$Z50[range],
                 Z95 = x$below$Z95[range],
                 Z100 = x$below$Z100[range])
  tt <- .addResproutColumns(tt, x, range)
  if("Age" %in% names(x$above)) {
    tt$Age <- x$above$Age[range]
  } else {
    tt$Age <- as.numeric(rep(NA, sum(isTree)))
  }
  if("ObsID" %in% names(x$above)) {
    tt$ObsID <- x$above$ObsID[range]
  } else {
    tt$ObsID <- as.character(rep(NA, sum(isTree)))
  }
  tt = tt[tt$N>0,, drop=FALSE]
  return(tt)
}
.createDeadTreeTable<-function(step, year, x) {
  range <- numeric(0)
  ctype  <- .cohortType(row.names(x$cohorts))
  isTree <- ctype=="tree"
  if(sum(isTree)>0) range <- 1:sum(isTree)
  
  dtt<-data.frame(Step = rep(step, length(range)), 
                  Year = rep(year, length(range)),
                  Cohort = row.names(x$cohorts)[range],
                  Species = x$cohorts$Name[range],
                  DBH = x$above$DBH[range],
                  Height = x$above$H[range],
                  N = x$internalMortality$N_dead[range],
                  N_starvation = x$internalMortality$N_starvation[range],
                  N_dessication = x$internalMortality$N_dessication[range],
                  N_burnt = x$internalMortality$N_burnt[range],
                  N_resprouting_stumps = x$internalMortality$N_resprouting_stumps[range],
                  Z50 = x$below$Z50[range],
                  Z95 = x$below$Z95[range],
                  Z100 = x$below$Z100[range])
  if("Age" %in% names(x$above)) {
    dtt$Age <- x$above$Age[range]
  } else {
    dtt$Age <- as.numeric(rep(NA, sum(isTree)))
  }
  if("ObsID" %in% names(x$above)) {
    dtt$ObsID <- x$above$ObsID[range]
  } else {
    dtt$ObsID <- as.character(rep(NA, sum(isTree)))
  }
  dtt = dtt[dtt$N>0,, drop = FALSE]
  return(dtt)
}
.createCutTreeTable<-function(step, year, x, N_cut) {
  ctype  <- .cohortType(row.names(x$cohorts))
  isTree <- ctype=="tree"
  range <- numeric(0)
  if(length(N_cut)>0) range = 1:length(N_cut)
  ctt<-data.frame(Step = rep(step, length(N_cut)), 
                 Year = rep(year, length(N_cut)),
                 Cohort = row.names(x$cohorts)[range],
                 Species = x$cohorts$Name[range],
                 DBH = x$above$DBH[range],
                 Height = x$above$H[range],
                 N = N_cut,
                 Z50 = x$below$Z50[range],
                 Z95 = x$below$Z95[range],
                 Z100 = x$below$Z100[range])
  ctt <- .addResproutColumns(ctt, x, range)
  if("Age" %in% names(x$above)) {
    ctt$Age <- x$above$Age[range]
  } else {
    ctt$Age <- as.numeric(rep(NA, sum(isTree)))
  }
  if("ObsID" %in% names(x$above)) {
    ctt$ObsID <- x$above$ObsID[range]
  } else {
    ctt$ObsID <- as.character(rep(NA, sum(isTree)))
  }
  ctt = ctt[ctt$N>0,, drop=FALSE]
  return(ctt)
}
.createShrubTable<-function(step, year, x) {
  ctype  <- .cohortType(row.names(x$cohorts))
  nt <- sum(ctype=="tree")
  ns <- sum(ctype=="shrub")
  range <- numeric(0)
  if(ns>0) range = (nt+1):(nt+ns)
  st<-data.frame(Step = rep(step, ns), 
                 Year = rep(year, ns),
                 Cohort = row.names(x$cohorts)[range],
                 Species = x$cohorts$Name[range],
                 Cover = x$above$Cover[range],
                 Height = x$above$H[range],
                 Z50 = x$below$Z50[range],
                 Z95 = x$below$Z95[range],
                 Z100 = x$below$Z100[range])
  if("Age" %in% names(x$above)) {
    st$Age <- x$above$Age[range]
  } else {
    st$Age <- as.numeric(rep(NA, ns))
  }
  if("ObsID" %in% names(x$above)) {
    st$ObsID <- x$above$ObsID[range]
  } else {
    st$ObsID <- as.character(rep(NA, ns))
  }
  st = st[st$Cover>0,, drop = FALSE]
  return(st)
}
.createDeadShrubTable<-function(step, year, x) {
  ctype  <- .cohortType(row.names(x$cohorts))
  nt = sum(ctype=="tree")
  ns <- sum( ctype=="shrub")
  range <- numeric(0)
  if(ns>0) range = (nt+1):(nt+ns)
  dst<-data.frame(Step = rep(step, ns), 
                  Year = rep(year, ns),
                  Cohort = row.names(x$cohorts)[range],
                  Species = x$cohorts$Name[range],
                  Cover = x$internalMortality$Cover_dead[range],
                  Cover_starvation = x$internalMortality$Cover_starvation[range],
                  Cover_dessication = x$internalMortality$Cover_dessication[range],
                  Cover_burnt = x$internalMortality$Cover_burnt[range],
                  Cover_resprouting_stumps = x$internalMortality$Cover_resprouting_stumps[range],
                  Height = x$above$H[range],
                  Z50 = x$below$Z50[range],
                  Z95 = x$below$Z95[range],
                  Z100 = x$below$Z100[range])
  if("Age" %in% names(x$above)) {
    dst$Age <- x$above$Age[range]
  } else {
    dst$Age <- as.numeric(rep(NA, ns))
  }
  if("ObsID" %in% names(x$above)) {
    dst$ObsID <- x$above$ObsID[range]
  } else {
    dst$ObsID <- as.character(rep(NA, ns))
  }
  dst = dst[dst$Cover>0,,drop=FALSE]
  return(dst)
}
.createCutShrubTable<-function(step, year, x, Cover_cut) {
  ctype  <- .cohortType(row.names(x$cohorts))
  nt = sum(ctype=="tree")
  ns <- sum( ctype=="shrub")
  range <- numeric(0)
  if(ns>0) range = (nt+1):(nt+ns)
  cst<-data.frame(Step = rep(step, length(range)), 
                 Year = rep(year, length(range)),
                 Cohort = row.names(x$cohorts)[range],
                 Species = x$cohorts$Name[range],
                 Cover = Cover_cut,
                 Height = x$above$H[range],
                 Z50 = x$below$Z50[range],
                 Z95 = x$below$Z95[range],
                 Z100 = x$below$Z100[range])
  if("Age" %in% names(x$above)) {
    cst$Age <- x$above$Age[range]
  } else {
    cst$Age <- as.numeric(rep(NA, ns))
  }
  if("ObsID" %in% names(x$above)) {
    cst$ObsID <- x$above$ObsID[range]
  } else {
    cst$ObsID <- as.character(rep(NA, ns))
  }
  cst = cst[cst$Cover>0,, drop = FALSE]
  return(cst)
}
