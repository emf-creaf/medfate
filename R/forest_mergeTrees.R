#' Forest complexity reduction
#' 
#' Functions \code{forest_mergeTrees}, \code{forest_mergeShrubs} and \code{forest_mergeHerbs} merge cohorts of a \code{\link{forest}} object. 
#' Function \code{forest_reduceToDominant} performs a strongest simplification of plant cohorts (see details).
#' 
#' @param x An object of class \code{\link{forest}}.
#' @param byDBHclass Logical flag to indicate that 5-cm tree DBH classes should be kept separated.
#' @param keepCohortsWithObsID Logical flag to indicate that cohorts with non-missin ObsID should be spared from merging.
#' 
#' @details Tree DBH classes are defined in 5-cm intervals, whereas shrub/herb height classes are defined in 10-cm intervals.
#' If \code{treeData} contains columns \code{DBHStump} and \code{NResprouts}, resprouting tree cohorts (non-missing values in both columns) are 
#' merged separately from the remaining tree cohorts, and their stump diameter (quadratic mean) and number of resprouts per stump are aggregated so that 
#' stump basal area and stem density are preserved.
#' Tree DBH and shrub/herb height classes are defined up to a specific size (i.e. larger plants are not merged) 
#' corresponding to 52.5 cm and 90 cm, respectively.
#' 
#' Function \code{forest_reduceToDominant} simplifies the input forest to the tree cohort of highest LAI, among those of the tree species with highest LAI.
#' The leaf area index of the whole tree layer will be attributed to the chosen cohort. The same is performed for the shrub and herb layers.
#' 
#' @return Another \code{\link{forest}} object with simplified structure/composition, depending on the function.
#' 
#' @author Miquel De \enc{Cáceres}{Caceres} Ainsa, CREAF
#' 
#' @seealso \code{\link{spwb}}, \code{\link{forest}},  \code{\link{forest_mapWoodyTables}}, \code{\link{fordyn}}, \code{\link{summary.forest}}
#' 
#' @name forest_simplification
#' 
#' @examples
#' # Example forest data
#' data("exampleforest")
#'
#' # Reduce to dominant tree and dominant shrub
#' reduced <- forest_reduceToDominant(exampleforest, SpParamsMED)
#' 
#' # Check that overall LAI does not change
#' stand_LAI(exampleforest, SpParamsMED)
#' stand_LAI(reduced, SpParamsMED)
forest_mergeTrees<-function(x, byDBHclass = TRUE, keepCohortsWithObsID = FALSE) {
  if(!inherits(x, "forest")) stop("`x` should be of class `forest`")
  mergeTreesSize<-function(x) {
    ntree <- nrow(x)
    if(ntree>0) {
      BA <- x$N*pi*(x$DBH/200)^2
      BAsp <- tapply(BA, x$Species, FUN = sum)
      Nsp <- as.numeric(tapply(x$N, x$Species, FUN = sum))
      DBHsp <-  2*sqrt(10000*as.numeric(BAsp)/(pi*Nsp))
      y <- data.frame(Species = names(BAsp),
                     row.names = 1:length(BAsp),
                     stringsAsFactors = FALSE)
      y$DBH <- DBHsp 
      y$Height <- as.numeric(tapply(x$Height*BA, x$Species, FUN = sum)/BAsp)
      y$N <- Nsp 
      y$Z50 <- as.numeric(tapply(x$Z50*BA, x$Species, FUN = sum)/BAsp)
      y$Z95 <- as.numeric(tapply(x$Z95*BA, x$Species, FUN = sum)/BAsp)
      if("Z100" %in% names(x)) {
        y$Z100 <- as.numeric(tapply(x$Z100*BA, x$Species, FUN = sum)/BAsp)
      }
      if("LAI" %in% names(x)) {
        y$LAI <- as.numeric(tapply(x$LAI, x$Species, FUN = sum))
      }
      if("FoliarBiomass" %in% names(x)) {
        y$FoliarBiomass <- as.numeric(tapply(x$FoliarBiomass, x$Species, FUN = sum))
      }
      if("LAIMistletoe" %in% names(x)) {
        y$LAIMistletoe <- as.numeric(tapply(x$LAIMistletoe*BA, x$Species, FUN = sum)/BAsp)
      }
      if("FuelLoading" %in% names(x)) {
        y$FuelLoading <- as.numeric(tapply(x$FuelLoading, x$Species, FUN = sum))
      }
      if("Age" %in% names(x)) {
        y$Age <- as.numeric(tapply(x$Age*BA, x$Species, FUN = sum)/BAsp)
      }
      if("ObsID" %in% names(x)) {
        y$ObsID <- rep(as.character(NA), nrow(y)) 
      }
      if("DBHStump" %in% names(x)) { # Quadratic mean (preserves stump basal area)
        y$DBHStump <- sqrt(as.numeric(tapply(x$N*x$DBHStump^2, x$Species, FUN = sum))/Nsp)
      }
      if("NResprouts" %in% names(x)) { # Preserves stem density
        y$NResprouts <- as.numeric(tapply(x$N*x$NResprouts, x$Species, FUN = sum))/Nsp
      }
      if("ResproutingVigour" %in% names(x)) { # Internal use in fordyn
        y$ResproutingVigour <- as.numeric(tapply(x$N*x$ResproutingVigour, x$Species, FUN = sum))/Nsp
      }
      return(y)
    }
    return(x)
  }
  mergeTreesBySizeClass<-function(x) {
    sel0a <- (x$DBH >= 97.5) & (x$DBH < 102.5)
    sel0b <- (x$DBH >= 92.5) & (x$DBH < 97.5)
    sel1a <- (x$DBH >= 87.5) & (x$DBH < 92.5)
    sel1b <- (x$DBH >= 82.5) & (x$DBH < 87.5)
    sel2a <- (x$DBH >= 77.5) & (x$DBH < 82.5)
    sel2b <- (x$DBH >= 72.5) & (x$DBH < 77.5)
    sel3a <- (x$DBH >= 67.5) & (x$DBH < 72.5)
    sel3b <- (x$DBH >= 62.5) & (x$DBH < 67.5)
    sel4a <- (x$DBH >= 57.5) & (x$DBH < 62.5)
    sel4b <- (x$DBH >= 52.5) & (x$DBH < 57.5)
    sel5a <- (x$DBH >= 47.5) & (x$DBH < 52.5)
    sel5b <- (x$DBH >= 42.5) & (x$DBH < 47.5)
    sel6a <- (x$DBH >= 37.5) & (x$DBH < 42.5)
    sel6b <- (x$DBH >= 32.5) & (x$DBH < 37.5)
    sel7a <- (x$DBH >= 27.5) & (x$DBH < 32.5)
    sel7b <- (x$DBH >= 22.5) & (x$DBH < 27.5)
    sel8a <- (x$DBH >= 17.5) & (x$DBH < 22.5)
    sel8b <- (x$DBH >= 12.5) & (x$DBH < 17.5)
    sel9a <- (x$DBH >= 7.5) & (x$DBH < 12.5)
    sel9b <- (x$DBH >= 2.5) & (x$DBH < 7.5)
    sel10 <- (x$DBH < 2.5)
    nosel <- !(sel0a | sel0b | sel1a | sel1b | sel2a| sel2b | sel3a | sel3b | 
               sel4a | sel4b | sel5a | sel5b | sel6a | sel6b | sel7a | sel7b | 
               sel8a | sel8b | sel9a | sel9b | sel10)
    y <- x[nosel, c("Species", "DBH", "Height","N","Z50", "Z95"), drop = FALSE]
    if("Z100" %in% names(x)) y$Z100 <- x$Z100[nosel]
    if("LAI" %in% names(x)) y$LAI <- x$LAI[nosel]
    if("FoliarBiomass" %in% names(x)) y$FoliarBiomass <- x$FoliarBiomass[nosel]
    if("FuelLoading" %in% names(x)) y$FuelLoading <- x$FuelLoading[nosel]
    if("Age" %in% names(x)) y$Age <- x$Age[nosel]
    if("ObsID" %in% names(x)) y$ObsID <- x$ObsID[nosel]
    if("DBHStump" %in% names(x)) y$DBHStump <- x$DBHStump[nosel]
    if("NResprouts" %in% names(x)) y$NResprouts <- x$NResprouts[nosel]
    if("ResproutingVigour" %in% names(x)) y$ResproutingVigour <- x$ResproutingVigour[nosel]
    if(sum(sel0a)>0) y <- rbind(y, mergeTreesSize(x[sel0a,, drop = FALSE]))
    if(sum(sel0b)>0) y <- rbind(y, mergeTreesSize(x[sel0b,, drop = FALSE]))
    if(sum(sel1a)>0) y <- rbind(y, mergeTreesSize(x[sel1a,, drop = FALSE]))
    if(sum(sel1b)>0) y <- rbind(y, mergeTreesSize(x[sel1b,, drop = FALSE]))
    if(sum(sel2a)>0) y <- rbind(y, mergeTreesSize(x[sel2a,, drop = FALSE]))
    if(sum(sel2b)>0) y <- rbind(y, mergeTreesSize(x[sel2b,, drop = FALSE]))
    if(sum(sel3a)>0) y <- rbind(y, mergeTreesSize(x[sel3a,, drop = FALSE]))
    if(sum(sel3b)>0) y <- rbind(y, mergeTreesSize(x[sel3b,, drop = FALSE]))
    if(sum(sel4a)>0) y <- rbind(y, mergeTreesSize(x[sel4a,, drop = FALSE]))
    if(sum(sel4b)>0) y <- rbind(y, mergeTreesSize(x[sel4b,, drop = FALSE]))
    if(sum(sel5a)>0) y <- rbind(y, mergeTreesSize(x[sel5a,, drop = FALSE]))
    if(sum(sel5b)>0) y <- rbind(y, mergeTreesSize(x[sel5b,, drop = FALSE]))
    if(sum(sel6a)>0) y <- rbind(y, mergeTreesSize(x[sel6a,, drop = FALSE]))
    if(sum(sel6b)>0) y <- rbind(y, mergeTreesSize(x[sel6b,, drop = FALSE]))
    if(sum(sel7a)>0) y <- rbind(y, mergeTreesSize(x[sel7a,, drop = FALSE]))
    if(sum(sel7b)>0) y <- rbind(y, mergeTreesSize(x[sel7b,, drop = FALSE]))
    if(sum(sel8a)>0) y <- rbind(y, mergeTreesSize(x[sel8a,, drop = FALSE]))
    if(sum(sel8b)>0) y <- rbind(y, mergeTreesSize(x[sel8b,, drop = FALSE]))
    if(sum(sel9a)>0) y <- rbind(y, mergeTreesSize(x[sel9a,, drop = FALSE]))
    if(sum(sel9b)>0) y <- rbind(y, mergeTreesSize(x[sel9b,, drop = FALSE]))
    if(sum(sel10)>0) y <- rbind(y, mergeTreesSize(x[sel10,, drop = FALSE]))
    return(y)
  }
  td <- x$treeData
  td_spared <- NULL
  if(keepCohortsWithObsID) {
    if("ObsID" %in% names(td)) {
      td_spared <- td[!is.na(td$ObsID), , drop = FALSE]
      td <- td[is.na(td$ObsID), , drop = FALSE]
    }
  }
  mergeTreeGroup <- function(td) {
    if(nrow(td)==0) return(td)
    if(byDBHclass) {
      td_merged <- mergeTreesBySizeClass(td)
    } else {
      BA <- td$N*pi*(td$DBH/200)^2
      BAsp <- tapply(BA, td$Species, FUN = sum)
      Nsp <- as.numeric(tapply(td$N, td$Species, FUN = sum))
      Hsp <- as.numeric(tapply(td$Height*BA, td$Species, FUN = sum)/BAsp)
      DBHsp <-  2*sqrt(10000*as.numeric(BAsp)/(pi*Nsp))
      Z50sp <- as.numeric(tapply(td$Z50*BA, td$Species, FUN = sum)/BAsp)
      Z95sp <- as.numeric(tapply(td$Z95*BA, td$Species, FUN = sum)/BAsp)
      td_merged <- data.frame(Species = names(BAsp), 
                              DBH = DBHsp,
                              Height = Hsp, 
                              N = Nsp, 
                              Z50 = Z50sp, 
                              Z95 = Z95sp, 
                              row.names = 1:length(BAsp), stringsAsFactors = FALSE)
      if("Z100" %in% names(td)) {
        td_merged$Z100 <- as.numeric(tapply(td$Z100*BA, td$Species, FUN = sum)/BAsp)
      }
      if("LAI" %in% names(td)) {
        td_merged$LAI <- as.numeric(tapply(td$LAI, td$Species, FUN = sum))
      }
      if("LAIMistletoe" %in% names(td)) {
        td_merged$LAIMistletoe <- as.numeric(tapply(td$LAIMistletoe, td$Species, FUN = sum))
      }
      if("FoliarBiomass" %in% names(td)) {
        td_merged$FoliarBiomass <- as.numeric(tapply(td$FoliarBiomass, td$Species, FUN = sum))
      }
      if("FuelLoading" %in% names(td)) {
        td_merged$FuelLoading <- as.numeric(tapply(td$FuelLoading, td$Species, FUN = sum))
      }
      if("Age" %in% names(td)) {
        td_merged$Age <- as.numeric(tapply(td$Age*BA, td$Species, FUN = sum)/BAsp)
      }
      if("ObsID" %in% names(td)) {
        td_merged$ObsID <- rep(as.character(NA), nrow(td_merged)) 
      }
      if("DBHStump" %in% names(td)) { # Quadratic mean (preserves stump basal area)
        td_merged$DBHStump <- sqrt(as.numeric(tapply(td$N*td$DBHStump^2, td$Species, FUN = sum))/Nsp)
      }
      if("NResprouts" %in% names(td)) { # Preserves stem density
        td_merged$NResprouts <- as.numeric(tapply(td$N*td$NResprouts, td$Species, FUN = sum))/Nsp
      }
    }
    return(td_merged)
  }
  ntree <- nrow(td)
  x2 <- x
  if(ntree>0) {
    if(any(is.na(td$DBH))) stop("Missing values in DBH")
    if(any(is.na(td$N))) stop("Missing values in N")
    if(all(c("DBHStump", "NResprouts") %in% names(td))) {
      # Resprouting and non-resprouting cohorts are merged separately
      isResprout <- !is.na(td$DBHStump) & !is.na(td$NResprouts)
      groups <- list(td[!isResprout, , drop = FALSE], td[isResprout, , drop = FALSE])
      groups <- groups[sapply(groups, nrow) > 0]
      td_merged <- do.call(rbind, lapply(groups, mergeTreeGroup))
    } else {
      td_merged <- mergeTreeGroup(td)
    }
    if(!is.null(td_spared)) {
      x2$treeData <- rbind(td_spared, td_merged)
    } else {
      x2$treeData <- td_merged
    }
  }
  return(x2)
}

.mergeShrubsHerbsSize<-function(x) {
  nshrub = nrow(x)
  if(nshrub>0) {
    Coversp <- tapply(x$Cover, x$Species, FUN = sum)
    Heightsp <- tapply(x$Height*x$Cover, x$Species, FUN = sum)/Coversp
    Z50sp <- tapply(x$Z50*x$Cover, x$Species, FUN = sum)/Coversp
    Z95sp <- tapply(x$Z95*x$Cover, x$Species, FUN = sum)/Coversp
    y = data.frame(Species = names(Coversp),
                   Cover = as.numeric(Coversp),
                   Height = as.numeric(Heightsp),
                   Z50 = as.numeric(Z50sp),
                   Z95 = as.numeric(Z95sp),
                   row.names = 1:length(Coversp),
                   stringsAsFactors = FALSE)
    if("Z100" %in% names(x)) {
      y$Z100 <- as.numeric(tapply(x$Z100*x$Cover, x$Species, FUN = sum)/Coversp)
    }
    if("ObsID" %in% names(x)) {
      y$ObsID <- rep(as.character(NA), nrow(y)) 
    }
    if("LAI" %in% names(x)) {
      y$LAI <- as.numeric(tapply(x$LAI, x$Species, FUN = sum))
    }
    if("LAIMistletoe" %in% names(x)) {
      y$LAIMistletoe <- as.numeric(tapply(x$LAIMistletoe, x$Species, FUN = sum))
    }
    if("FoliarBiomass" %in% names(x)) {
      y$FoliarBiomass <- as.numeric(tapply(x$FoliarBiomass, x$Species, FUN = sum))
    }
    if("FuelLoading" %in% names(x)) {
      y$FuelLoading <- as.numeric(tapply(x$FuelLoading, x$Species, FUN = sum))
    }
    if("Age" %in% names(x)) {
      y$Age <- as.numeric(tapply(x$Age*x$Cover, x$Species, FUN = sum)/Coversp)
    }
    return(y)
  }
  return(x)
}
.mergeShrubsHerbsBySizeClass<-function(x) {
  sel0a = (x$Height >= 210) & (x$Height < 220)
  sel0b = (x$Height >= 200) & (x$Height < 210)
  sel1a = (x$Height >= 180) & (x$Height < 190)
  sel1b = (x$Height >= 170) & (x$Height < 180)
  sel2a = (x$Height >= 160) & (x$Height < 170)
  sel2b = (x$Height >= 150) & (x$Height < 160)
  sel3a = (x$Height >= 140) & (x$Height < 150)
  sel3b = (x$Height >= 130) & (x$Height < 140)
  sel4b = (x$Height >= 120) & (x$Height < 130)
  sel4a = (x$Height >= 110) & (x$Height < 120)
  sel5a = (x$Height >= 100) & (x$Height < 110)
  sel5b = (x$Height >= 90) & (x$Height < 100)
  sel6a = (x$Height >= 80) & (x$Height < 90)
  sel6b = (x$Height >= 70) & (x$Height < 80)
  sel7a = (x$Height >= 60) & (x$Height < 70)
  sel7b = (x$Height >= 50) & (x$Height < 60)
  sel8a = (x$Height >= 40) & (x$Height < 50)
  sel8b = (x$Height >= 30) & (x$Height < 40)
  sel9a = (x$Height >= 20) & (x$Height < 30)
  sel9b = (x$Height >= 10) & (x$Height < 20)
  sel10 = (x$Height < 10)
  nosel <- !(sel0a | sel0b | sel1a | sel1b | sel2a| sel2b | sel3a | sel3b | 
               sel4a | sel4b | sel5a | sel5b | sel6a | sel6b | sel7a | sel7b | 
               sel8a | sel8b | sel9a | sel9b | sel10)
  y = x[nosel,c("Species", "Height", "Cover", "Z50", "Z95"), drop = FALSE]
  if("Z100" %in% names(x)) y$Z100 <- x$Z100[nosel]
  if("LAI" %in% names(x)) y$LAI <- x$LAI[nosel]
  if("FoliarBiomass" %in% names(x)) y$FoliarBiomass <- x$FoliarBiomass[nosel]
  if("LAIMistletoe" %in% names(x)) y$LAIMistletoe <- x$LAIMistletoe[nosel]
  if("FuelLoading" %in% names(x)) y$FuelLoading <- x$FuelLoading[nosel]
  if("Age" %in% names(x)) y$Age <- x$Age[nosel]
  if("ObsID" %in% names(x)) y$ObsID <- x$ObsID[nosel]
  if(sum(sel0a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel0a,, drop = FALSE]))
  if(sum(sel0b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel0b,, drop = FALSE]))
  if(sum(sel1a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel1a,, drop = FALSE]))
  if(sum(sel1b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel1b,, drop = FALSE]))
  if(sum(sel2a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel2a,, drop = FALSE]))
  if(sum(sel2b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel2b,, drop = FALSE]))
  if(sum(sel3a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel3a,, drop = FALSE]))
  if(sum(sel3b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel3b,, drop = FALSE]))
  if(sum(sel4a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel4a,, drop = FALSE]))
  if(sum(sel4b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel4b,, drop = FALSE]))
  if(sum(sel5a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel5a,, drop = FALSE]))
  if(sum(sel5b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel5b,, drop = FALSE]))
  if(sum(sel6a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel6a,, drop = FALSE]))
  if(sum(sel6b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel6b,, drop = FALSE]))
  if(sum(sel7a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel7a,, drop = FALSE]))
  if(sum(sel7b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel7b,, drop = FALSE]))
  if(sum(sel8a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel8a,, drop = FALSE]))
  if(sum(sel8b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel8b,, drop = FALSE]))
  if(sum(sel9a)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel9a,, drop = FALSE]))
  if(sum(sel9b)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel9b,, drop = FALSE]))
  if(sum(sel10)>0) y <- rbind(y, .mergeShrubsHerbsSize(x[sel10,, drop = FALSE]))
  return(y)
}

#' @rdname forest_simplification
#' 
#' @param byHeightclass Boolean flag to indicate that 10-cm shrub height classes should be kept separated.
#' 
forest_mergeShrubs<-function(x, byHeightclass = TRUE, keepCohortsWithObsID = FALSE) {
  if(!inherits(x, "forest")) stop("`x` should be of class `forest`")

  sd <- x$shrubData
  sd_spared <- NULL
  if(keepCohortsWithObsID) {
    if("ObsID" %in% names(sd)) {
      sd_spared <- sd[!is.na(sd$ObsID), , drop = FALSE]
      sd <- sd[is.na(sd$ObsID), , drop = FALSE]
    }
  }
  nshrub <- nrow(sd)
  x2 <- x
  if(nshrub>0) {
    if(any(is.na(sd$Cover))) stop("Missing values in Cover")
    if(any(is.na(sd$Height))) stop("Missing values in Height")
    if(byHeightclass) {
      sd_merged <- .mergeShrubsHerbsBySizeClass(sd)
    } else {
      sd_merged <- .mergeShrubsHerbsSize(sd)
    }
    if(!is.null(sd_spared)) {
      x2$shrubData <- rbind(sd_spared, sd_merged)
    } else {
      x2$shrubData <- sd_merged
    }
  }
  return(x2)
}

#' @rdname forest_simplification
#' 
#' @param byHeightclass Boolean flag to indicate that 10-cm shrub height classes should be kept separated.
#' 
forest_mergeHerbs<-function(x, byHeightclass = TRUE, keepCohortsWithObsID = FALSE) {
  if(!inherits(x, "forest")) stop("`x` should be of class `forest`")
  if(!("herbData" %in% names(x))) stop("`x` should contain an element `herbData`")
  sd <- x$herbData
  sd_spared <- NULL
  if(keepCohortsWithObsID) {
    if("ObsID" %in% names(sd)) {
      sd_spared <- sd[!is.na(sd$ObsID), , drop = FALSE]
      sd <- sd[is.na(sd$ObsID), , drop = FALSE]
    }
  }
  nshrub <- nrow(sd)
  x2 <- x
  if(nshrub>0) {
    if(any(is.na(sd$Cover))) stop("Missing values in Cover")
    if(any(is.na(sd$Height))) stop("Missing values in Height")
    if(byHeightclass) {
      sd_merged <- .mergeShrubsHerbsBySizeClass(sd)
    } else {
      sd_merged <- .mergeShrubsHerbsSize(sd)
    }
    if(!is.null(sd_spared)) {
      x2$herbData <- rbind(sd_spared, sd_merged)
    } else {
      x2$herbData <- sd_merged
    }
  }
  return(x2)
}

#' @rdname forest_simplification
#' 
#' @param SpParams A data frame with species parameters (see \code{\link{SpParamsDefinition}} and \code{\link{SpParamsMED}}).
#' 
forest_reduceToDominant <- function(x, SpParams) {
  if(!inherits(x, "forest")) stop("`x` should be of class `forest`")
  if(!inherits(SpParams, "data.frame")) stop("Object `SpParams` should be of class `data.frame`")
  ntree <- nrow(x$treeData)
  nshrub <- nrow(x$shrubData)
  nherb <- 0
  if("herbData" %in% names(x)) {
    nherb <- nrow(x$herbData)
  }
  if(sum(ntree+nshrub+nherb)>0) {
    stand_lai <- medfate::stand_LAI(x, SpParams)
    plant_lai <- medfate::plant_LAI(x, SpParams)
    plant_species <- medfate::plant_speciesName(x, SpParams)
    is_tree <- rep(FALSE, sum(ntree+nshrub+nherb))
    is_shrub <- rep(FALSE, sum(ntree+nshrub+nherb))
    is_herb <- rep(FALSE, sum(ntree+nshrub+nherb))
    if(ntree>0) is_tree[1:ntree] <- TRUE
    if(nshrub>0) is_shrub[ntree + (1:nshrub)] <- TRUE
    if(nherb>0) is_herb[ntree+nshrub + (1:nherb)] <- TRUE
    tree_lai <- sum(plant_lai[is_tree])
    shrub_lai <- sum(plant_lai[is_shrub])
    herb_lai <- sum(plant_lai[is_herb])
    if(ntree>0) {
      tree_species_lai <- tapply(plant_lai[is_tree], plant_species[is_tree], FUN = sum)
      max_tree_species_lai <- names(tree_species_lai)[which.max(tree_species_lai)]
      sel_tree_cohort <- (plant_species[is_tree] == max_tree_species_lai)
      sel_tree_cohort[sel_tree_cohort] <- plant_lai[is_tree][sel_tree_cohort]==max(plant_lai[is_tree][sel_tree_cohort])
      tree_cohort <- which(sel_tree_cohort)[1]
      x$treeData <- x$treeData[tree_cohort, , drop=FALSE]
      x$treeData$LAI <- tree_lai
    }
    if(nshrub>0) {
      shrub_species_lai <- tapply(plant_lai[is_shrub], plant_species[is_shrub], FUN = sum)
      max_shrub_species_lai <- names(shrub_species_lai)[which.max(shrub_species_lai)]
      sel_shrub_cohort <- (plant_species[is_shrub] == max_shrub_species_lai)
      sel_shrub_cohort[sel_shrub_cohort] <- plant_lai[is_shrub][sel_shrub_cohort]==max(plant_lai[is_shrub][sel_shrub_cohort])
      shrub_cohort <- which(sel_shrub_cohort)[1]
      x$shrubData <- x$shrubData[shrub_cohort, , drop=FALSE]
      x$shrubData$LAI <- shrub_lai
    }
    if(nherb>0) {
      herb_species_lai <- tapply(plant_lai[is_herb], plant_species[is_herb], FUN = sum)
      max_herb_species_lai <- names(herb_species_lai)[which.max(herb_species_lai)]
      sel_herb_cohort <- (plant_species[is_herb] == max_herb_species_lai)
      sel_herb_cohort[sel_herb_cohort] <- plant_lai[is_herb][sel_herb_cohort]==max(plant_lai[is_herb][sel_herb_cohort])
      herb_cohort <- which(sel_herb_cohort)[1]
      x$herbData <- x$herbData[herb_cohort, , drop=FALSE]
      x$herbData$LAI <- herb_lai
    }
  }
  return(x)
}