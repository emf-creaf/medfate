#' Description of a forest stand.
#' 
#' \code{exampleforest} is an example of forest stand description, whereas \code{exampleforest2} is an alternative forest description where leaf area index and crown ratio are supplied instead of structural (density, DBH and cover) parameters. 
#' 
#' @name forest
#' @aliases exampleforest exampleforest2
#' @docType data
#' 
#' @source DGCN (2005). Tercer Inventario Forestal Nacional (1997-2007): Catalunya. \enc{Dirección}{Direccion} General de \enc{Conservación}{Conservacion} de la Naturaleza, Ministerio de Medio Ambiente, Madrid.
#' @format  An object of class \code{forest} contains the description of the woody (tree or shrub) cohorts of a forest patch.
#' It has the following structure (see additional columns in details):
#' \itemize{
#'   \item{\code{treeData}: A data frame of tree cohorts (in rows) and the following columns:
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name or a non-negative integer for tree species identity (i.e., 0,1,2,...) matching SpParams.}
#'         \item{\code{Height}: Total tree height (in cm).}
#'         \item{\code{DBH}: Tree diameter at breast height (in cm).}
#'         \item{\code{N}: Density (number of individuals/hectare) that the measured tree represents.}
#'         \item{\code{Z50}: Depth (in mm) corresponding to 50% of fine roots.}
#'         \item{\code{Z95}: Depth (in mm) corresponding to 95% of fine roots.}
#'      }
#'   }
#'   \item{\code{shrubData}: A data frame of shrub cohorts (in rows) and the following columns:
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name or a non-negative integer for shrub species identity (i.e., 0,1,2,...) matching SpParams.}
#'         \item{\code{Height}: Average total height of plants (in cm).}
#'         \item{\code{Cover}: Percent cover.}
#'         \item{\code{Z50}: Depth (in mm) corresponding to 50% of fine roots.}
#'         \item{\code{Z95}: Depth (in mm) corresponding to 95% of fine roots.}
#'       }
#'   }
#' }
#' Additionally, it can contain information about other elements: the herbaceous layer, seedling/sapling bank, seed bank, snags, litter or soil carbon:
#' \itemize{
#'    \item{\code{herbData}: A data frame of herbaceous cohorts (in rows) and the following columns (see an alternative way of defining the herbaceous layer in details):
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name or a non-negative integer for herbaceous species identity (i.e., 0,1,2,...) matching SpParams.}
#'         \item{\code{Height}: Average total height of plants (in cm).}
#'         \item{\code{Cover}: Percent cover.}
#'         \item{\code{Z50}: Depth (in mm) corresponding to 50% of fine roots.}
#'         \item{\code{Z95}: Depth (in mm) corresponding to 95% of fine roots.}
#'       }
#'   }
#'   \item{\code{seedlingBank}: An optional data frame containing seedling/sapling information with the following columns:
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name or a non-negative integer for seedling/sapling species identity (i.e., 0,1,2,...) matching SpParams.}
#'         \item{\code{Percent}: Amount of seedling in relation to full seedling bank (in %).}
#'         \item{\code{Age}: A numeric vector indicating age of seedlings/saplings in years.}
#'         \item{\code{Z50}: Depth (in mm) corresponding to 50% of fine roots.}
#'         \item{\code{Z95}: Depth (in mm) corresponding to 95% of fine roots.}
#'      }
#'   }
#'   \item{\code{seedBank}: An optional data frame containing seed bank information with the following columns:
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name or a non-negative integer for seed species identity (i.e., 0,1,2,...) matching SpParams.}
#'         \item{\code{Percent}: Amount of seeds in relation to full seed bank (in %).}
#'      }
#'   }
#'   \item{\code{snagData}: An optional data frame containing information for snag cohorts, with the following columns:
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name.}
#'         \item{\code{DBH}: Diameter at breast height (in cm), for tree snags only.}
#'         \item{\code{Height}: Height of the snag cohort (tree or shrub) (in cm).}
#'         \item{\code{DeathAge}: Years passed since plant death (in yrs).}
#'         \item{\code{SmallBranches}: Mass of (standing) small dead branches (diameters between 0.635 cm and 7.5 cm; 10h and 100h fuels; in g C/m2).}
#'         \item{\code{LargeWood}: Mass of (standing) large dead wood (diameters larger than 7.5 cm; 1000h and 10000h fuels; in g C/m2).}
#'      }
#'   }
#'   \item{\code{litterData}: An optional data frame containing litter information with the following columns:
#'       \itemize{
#'         \item{\code{Species}: String with species (taxon) name.}
#'         \item{\code{Leaves}: Mass of leaf litter (in g C/m2)}
#'         \item{\code{Twigs}: Mass of twig litter (diameters < 0.635 cm; 1h fuels; in g C/m2)}
#'         \item{\code{SmallBranches}: Mass of (downed) small dead branches (diameters between 0.635 cm and 7.5 cm; 10h and 100h fuels; in g C/m2)}
#'         \item{\code{LargeWood}: Mass of (downed) large dead wood (diameters larger than 7.5 cm; 1000h and 10000h fuels; in g C/m2)}
#'         \item{\code{CoarseRoots}: Mass of dead coarse roots (in g C/m2)}
#'         \item{\code{FineRoots}: Mass of fine root litter (in g C/m2)}
#'      }
#'   }
#'   \item{\code{SOCData}: An optional named numeric vector containing CENTURY soil organic carbon pools (normally from previous simulations):
#'       \itemize{
#'         \item{\code{SurfaceMetabolic}: Metabolic carbon in the surface (in g C/m2).}
#'         \item{\code{BelowgroundMetabolic}: Belowground metabolic carbon pool (in g C/m2)}
#'         \item{\code{SurfaceActive}: Active decomposition carbon pool in the surface (in g C/m2)}
#'         \item{\code{BelowgroundActive}: Belowground active decomposition carbon pool (in g C/m2)}
#'         \item{\code{SurfaceSlow}: Slow decomposition carbon pool in the surface (in g C/m2)}
#'         \item{\code{BelowgroundSlow}: Belowground slow decomposition carbon pool (in g C/m2)}
#'         \item{\code{BelowgroundPassive}: Belowground passive decomposition carbon pool (in g C/m2)}
#'      }
#'   }
#' }
#' @details
#' The structure presented above for \code{forest} objects corresponds to the main (required and optional) data elements and their required columns. 
#' A \code{forest} object can contain additional information when this is available. Data frames \code{treeData}, 
#' \code{shrubData} and \code{herbData} can contain additional columns (\code{Z100} is also commonly used for data frame \code{seedlingBank}):
#' \itemize{
#'   \item{\code{Z100}: Depth (in mm) corresponding to 100% of fine roots (to specify a truncated root distribution).}
#'   \item{\code{Age}: A numeric vector indicating age of cohorts in years. Used to track cohort age in simulations with \code{\link{fordyn}}.}
#'   \item{\code{LAI}: Leaf area index (m2/m2).}
#'   \item{\code{LAIMistletoe}: Leaf area index (m2/m2) of hemi-parasitic (mistletoe) plants.}
#'   \item{\code{FoliarBiomass}: Standing dry biomass of leaves (kg/m2).}
#'   \item{\code{FuelLoading}: Fine fuel loading (kg/m2).}
#'   \item{\code{CrownRatio}: The ratio between crown length and total height (between 0 and 1)}
#'   \item{\code{ObsID}: A string identifying plant cohorts at the stage of forest sampling. Used to track the fate of particular plant cohorts through simulations.
#'   In \code{\link{fordyn}}, the use of these identifiers can be combined with the control option \code{keepCohortsWithObsID} so that these cohorts are not merged 
#'   or removed during simulations.}
#' }
#' 
#' Data frame \code{treeData} can also contain the following columns to describe resprouting trees:
#' \itemize{
#'   \item{\code{DBHStump}: Diameter (in cm) of the stump from which resprouts emerge.}
#'   \item{\code{NResprouts}: Number of resprout stems per stump.}
#' }
#' When both are non-missing, an individual corresponds to a stump with \code{NResprouts} stems, where \code{N} is the density of stumps (ind/ha) 
#' and \code{DBH} is the diameter of each resprout. Basal area, crown ratio, foliar biomass and leaf area index are then estimated using stem density 
#' (\code{N} x \code{NResprouts}), and belowground wood is estimated from \code{DBHStump}. In initialized model inputs (e.g. the result of \code{\link{growthInput}}), 
#' these variables appear as columns \code{DBH_stump} and \code{N_resprouts} of data frame \code{above}.
#' 
#' Leaf area index (\code{LAI}), foliar biomass (\code{FoliarBiomass}), fuel loading (\code{FuelLoading}) and \code{CrownRatio} are used to override allometry-based estimates of those variables 
#' when initializing inputs for functions \code{\link{spwb}} or \code{\link{spwb_day}}, but they will have no effect in simulations of \code{\link{growth}}, \code{\link{growth_day}} or \code{\link{fordyn}}. 
#' Note that leaf area index, foliar biomass and fuel loading are related entities, and they are treated as such in medfate. Therefore, users are expected to supply 
#' one or the other, and not all of them at the same time.
#' 
#' Instead of defining \code{herbData}, the herbaceous layer can be defined collectively (avoiding the need to specify species parameters for herbaceous species), 
#' using the following list items:
#' \itemize{
#'   \item{\code{herbCover}: Percent cover of the herb layer.}
#'   \item{\code{herbHeight}: Mean height (in cm) of the herb layer.}
#'   \item{\code{herbLAI}: Leaf area index (m2/m2) of the herb layer.}
#'   \item{\code{herbFoliarBiomass}: Dry biomass (kg/m2) of the herb layer.}
#'   \item{\code{herbFuelLoading}: Fine fuel loading (kg/m2) of the herb layer.}
#' }
#' 
#' 
#' @seealso \code{\link{summary.forest}}, \code{\link{emptyforest}}, \code{\link{plot.forest}}, \code{\link{spwbInput}}
#' @examples
#' data(exampleforest)
#' exampleforest
#' 
#' data(exampleforest2)
#' exampleforest2
#' @keywords data
NULL

#' Example daily meteorology data
#' 
#' Example data set of meteorological input.
#' 
#' @name examplemeteo
#' @docType data
#' 
#' @format
#' A data frame containing daily meteorology of a location in Catalonia (Spain) for year 2001:
#' \describe{
#'   \item{\code{dates}}{Vector of \code{\link{Date}} objects.}
#'    \item{\code{MinTemperature}}{Minimum daily temperature (in degrees Celsius).}
#'    \item{\code{MaxTemperature}}{Maximum daily temperature (in degrees Celsius).}
#'    \item{\code{Precipitation}}{Daily precipitation (in mm of water).}
#'    \item{\code{MinRelativeHumidity}}{Minimum daily relative humidity (in percent).}
#'    \item{\code{MaxRelativeHumidity}}{Maximum daily relative humidity (in percent).}
#'    \item{\code{Radiation}}{Incoming radiation (in MJ/m2).}
#'    \item{\code{WindSpeed}}{Wind speed (in m/s).}
#' }
#' 
#' @source Interpolated from weather station data (Spanish and Catalan meteorology agencies) using package 'meteoland'.
#' 
#' @seealso \code{\link{spwb}}
#' @examples
#'  data(examplemeteo)
#' @keywords data
NULL

#' Data tables with species parameter definitions and values
#' 
#' A data sets of species parameter definition and values, the latter resulting from existing databases, fit to empirical data or expert-based guesses.
#' 
#' @name SpParams
#' @aliases SpParamsDefinition SpParamsMED
#' 
#' @docType data 
#' 
#' @format
#' \itemize{
#'   \item{Data frame \code{SpParamsDefinition} has parameters in rows and columns 'ParameterName', 'ParameterGroup', 'Definition', 'Type', 'Units', 'MinimumValue' and 'MaximumValue'.}
#'   \item{Data frames \code{SpParamsMED} has species or genus as rows and column names equal to parameter names in \code{SpParamsDefinition}.}
#' }
#' @details
#' \code{SpParamsMED} was the official species parameter for package versions up to v.4.0.0, but will not be maintained in the future. Additional 
#' species parameter tables for different countries are distributed via package [traits4models](https://emf-creaf.github.io/traits4models/).
#' 
#' @examples
#' data(SpParamsDefinition)
#' data(SpParamsMED)
#' @keywords data
NULL

#' Example observed data
#'
#' Example (fake) data set of variables measured in a plot. 
#'
#' @name exampleobs
#' @docType data
#' 
#' @format
#' A data frame containing daily 'observed' values for year 2001:
#' \describe{
#'   \item{\code{dates}}{Measurement dates.}
#'   \item{\code{SWC}}{Soil moisture content (in m3/m3).}
#'   \item{\code{ETR}}{Total evapotranspiration (mm).}
#'   \item{\code{E_T1_158}}{Transpiration of Pinus halepensis cohort 'T1_158' (L/m2 of leaf area).}
#'   \item{\code{E_T2_179}}{Transpiration of Quercus ilex cohort 'T2_179' (L/m2 of leaf area).}
#'   \item{\code{FMC_T1_158}}{Fuel moisture content of Pinus halepensis cohort 'T1_158'  (in percent).}
#'   \item{\code{FMC_T2_179}}{Fuel moisture content of Quercus ilex cohort 'T2_179' (in percent).}
#'   \item{\code{BAI_T1_158}}{Basal area increment for Pinus halepensis cohort 'T1_158'  (in cm2).}
#'   \item{\code{BAI_T2_179}}{Basal area increment for Quercus ilex cohort 'T2_179' (in cm2).}
#'   \item{\code{DI_T1_158}}{Diameter increment for Pinus halepensis cohort 'T1_158'  (in cm).}
#'   \item{\code{DI_T2_179}}{Diameter increment for Quercus ilex cohort 'T2_179' (in cm).}
#'  }
#'  
#' @source
#' This data set was actually created by running a simulation and adding some gaussian error to the outputs.
#' 
#' @seealso \code{\link{evaluation}}
#' @examples
#' data(exampleobs)
#' @keywords datasets
NULL

#' Standard fuel models (Albini 1976, Scott & Burgan 2005)
#' 
#' Standard fuel models converted to metric system. Copied from package 'Rothermel' (Giorgio Vacchiano, Davide Ascoli).
#' 
#' @name SFM_metric
#' @docType data
#' @format
#'   A data frame including standard fuel models as in Albini (1976) and Scott and Burgan (2005), to be used as input of \code{\link{fire_Rothermel}} function. All values converted to metric format.
#'  \describe{
#'     \item{\code{Fuel_Model_Type}}{A factor with levels \code{D} (for dynamic) or \code{S} (for static).}
#'     \item{\code{Load_1h}}{Loading of 1h fuel class \[t/ha\].}
#'     \item{\code{Load_10h}}{Loading of 10h fuel class \[t/ha\].}
#'     \item{\code{Load_100h}}{Loading of 100h fuel class \[t/ha\]}
#'     \item{\code{Load_Live_Herb}}{Loading of herbaceous fuels \[t/ha\]}
#'     \item{\code{Load_Live_Woody}}{Loading of woody fuels \[t/ha\]}
#'     \item{\samp{SA/V_1h}}{Surface area to volume ratio of 1h fuel class \[m2/m3\]}
#'     \item{\samp{SA/V_10h}}{Surface area to volume ratio of 10h fuel class \[m2/m3\]}
#'     \item{\samp{SA/V_100h}}{Surface area to volume ratio of 100h fuel class \[m2/m3\]}
#'     \item{\samp{SA/V_Live_Herb}}{Surface area to volume ratio of herbaceous fuels \[m2/m3\]}
#'     \item{\samp{SA/V_Live_Woody}}{Surface area to volume ratio of woody fuels \[m2/m3\]}
#'     \item{\code{Fuel_Bed_Depth}}{Fuel bed depth \[cm\]}
#'     \item{\code{Mx_dead}}{Dead fuel moisture of extinction \[percent\]}
#'     \item{\code{Heat_1h}}{Heat content of 1h fuel class \[kJ/kg\]}
#'     \item{\code{Heat_10h}}{Heat content of 10h fuel class \[kJ/kg\]}
#'     \item{\code{Heat_100h}}{Heat content of 100h fuel class \[kJ/kg\]}
#'     \item{\code{Heat_Live_Herb}}{Heat content of herbaceous fuels \[kJ/kg\]}
#'     \item{\code{Heat_Live_Woody}}{Heat content of woody fuels \[kJ/kg\]}
#'  }
#' @source
#' Albini, F. A. (1976). Computer-based models of wildland fire behavior: A users' manual. Ogden, UT: US Department of Agriculture, Forest Service, Intermountain Forest and Range Experiment Station.
#'
#' Scott, J., and Burgan, R. E. (2005). A new set of standard fire behavior fuel models for use with Rothermel's surface fire spread model. Gen. Tech. Rep. RMRSGTR-153. Fort Collins, CO: US Department of Agriculture, Forest Service, Rocky Mountain Research Station.
#' 
#' @seealso \code{\link{fire_Rothermel}}
#' @examples
#' data(SFM_metric)
#' @keywords data
NULL


#' Example forest inventory data
#'
#' Example data to illustrate the creation of forest objects from inventory data,
#' coming from a forest inventory survey, used to illustrate the general function \code{\link{forest_mapTreeTable}}:
#' \itemize{
#'  \item \code{poblet_trees} - Data frame with example tree plot data from Poblet, Catalonia (717 observations and 4 variables).
#'    \itemize{
#'      \item Plot.Code - Plot ID (character)
#'      \item Indv.Ref - Tree individual (integer)
#'      \item Species - Species name (character)
#'      \item Diameter.cm - Tree diameter at breast height (cm)
#'    }
#' }
#' @name poblet_trees
#' @docType data
#' @source
#' \itemize{
#'   \item{Data table \code{poblet_trees} corresponds to field data sampled by the Catalan Forest Ownership Center (Centre de la Propietat Forestal; CPF).}
#'  }
#' @seealso \code{\link{forest_mapTreeTable}}
#' @keywords data
NULL
