#include "modelInput_c.h"
#include "control_c.h"
#include <RcppArmadillo.h>


AbstractModelInput::AbstractModelInput(Rcpp::List x) {
  // Model input class
  Rcpp::CharacterVector classVector = x.attr("class");
  Rcpp::String s = classVector[0];
  std::string input_classIn = s.get_cstring();
  input_class = input_classIn;
  if(x.containsElementNamed("version")) version = Rcpp::as<std::string>(x["version"]);
  // Rcpp::Rcout<< " Model input:  " << input_classIn <<  " version: "<< version << "\n";
}

void AbstractModelInput::checkInputClass(Rcpp::List x) {
  Rcpp::CharacterVector classVector = x.attr("class");
  Rcpp::String s = classVector[0];
  std::string input_classIn = s.get_cstring();
  // Rcpp::Rcout<<  " Checking: "<<input_class << " vs. " << input_classIn <<"\n";
  if(input_class != input_classIn) throw medfate::MedfateInternalError("Trying to copy to a different model input class.");
}

NonSoilWaterBalanceModelInput::NonSoilWaterBalanceModelInput(Rcpp::List x) : AbstractModelInput(x)  {
  snowpack = x["snowpack"];
  land_cover_type = Rcpp::as<std::string>(x["land_cover_type"]);
}
void NonSoilWaterBalanceModelInput::copyStateToList(Rcpp::List x) {
  checkInputClass(x);
  x["snowpack"] = snowpack;
}

WaterBalanceModelInput::WaterBalanceModelInput(Rcpp::List x) : AbstractModelInput(x) {
  //Control parameters
  Rcpp::List controlList = x["control"];
  control = ControlParameters(controlList);
  
  //Soil
  Rcpp::String soilFunctions = controlList["soilFunctions"];
  soil = Soil(Rcpp::as<Rcpp::DataFrame>(x["soil"]), soilFunctions);
  
  snowpack = Rcpp::as<double>(x["snowpack"]);
}

void WaterBalanceModelInput::copyStateToList(Rcpp::List x) {
  checkInputClass(x);
  //Soil
  Rcpp::DataFrame soilDF = Rcpp::as<Rcpp::DataFrame>(x["soil"]);
  Rcpp::NumericVector W = soilDF["W"];
  Rcpp::NumericVector Temp = soilDF["Temp"];
  int nlayers = W.size();
  for(int l=0;l<nlayers; l++) {
    W[l] = soil.getW(l);
    Temp[l] = soil.getTemp(l);
  }
  if(x.containsElementNamed("snowpack")) x["snowpack"] = snowpack;
}

AgricultureModelInput::AgricultureModelInput(Rcpp::List x) : WaterBalanceModelInput(x){
  
  crop_factor = Rcpp::as<double>(x["crop_factor"]);
}
void AgricultureModelInput::copyStateToList(Rcpp::List x) {
  WaterBalanceModelInput::copyStateToList(x);
}

ModelInput::ModelInput(Rcpp::List x) : WaterBalanceModelInput(x){
  
  herbLAI = Rcpp::as<double>(x["herbLAI"]);
  herbLAImax = Rcpp::as<double>(x["herbLAImax"]);

  //Canopy parameters
  Rcpp::DataFrame canopyDF = Rcpp::as<Rcpp::DataFrame>(x["canopy"]);
  canopy.zlow = Rcpp::as< std::vector<double> >(canopyDF["zlow"]);
  canopy.zmid = Rcpp::as< std::vector<double> >(canopyDF["zmid"]);
  canopy.zup = Rcpp::as< std::vector<double> >(canopyDF["zup"]);
  canopy.LAIlive = Rcpp::as< std::vector<double> >(canopyDF["LAIlive"]);
  canopy.LAIexpanded = Rcpp::as< std::vector<double> >(canopyDF["LAIexpanded"]);
  canopy.LAIdead = Rcpp::as< std::vector<double> >(canopyDF["LAIdead"]);
  if(canopyDF.containsElementNamed("LAImistletoe")) {
    canopy.LAImistletoe = Rcpp::as< std::vector<double> >(canopyDF["LAImistletoe"]);
  } else {
    canopy.LAImistletoe = std::vector<double>(canopyDF.nrows(), 0.0);
  }
  canopy.Tair = Rcpp::as< std::vector<double> >(canopyDF["Tair"]);
  canopy.Cair = Rcpp::as< std::vector<double> >(canopyDF["Cair"]);
  canopy.VPair = Rcpp::as< std::vector<double> >(canopyDF["VPair"]);
  
  //Cohorts
  Rcpp::DataFrame cohortsDF = Rcpp::as<Rcpp::DataFrame>(x["cohorts"]);
  cohorts.SpeciesIndex = Rcpp::as< std::vector<int> >(cohortsDF["SP"]);
  cohorts.SpeciesName = Rcpp::as< std::vector<std::string> >(cohortsDF["Name"]);
  cohorts.CohortCode = Rcpp::as< std::vector<std::string> >(cohortsDF.attr("row.names"));

  //Above
  Rcpp::DataFrame aboveDF = Rcpp::as<Rcpp::DataFrame>(x["above"]);
  above.H = Rcpp::as< std::vector<double> >(aboveDF["H"]);
  above.CR = Rcpp::as< std::vector<double> >(aboveDF["CR"]);
  above.LAI_live = Rcpp::as< std::vector<double> >(aboveDF["LAI_live"]);
  above.LAI_expanded = Rcpp::as< std::vector<double> >(aboveDF["LAI_expanded"]);
  above.LAI_dead = Rcpp::as< std::vector<double> >(aboveDF["LAI_dead"]);
  if(aboveDF.containsElementNamed("LAI_nocomp")) above.LAI_nocomp = Rcpp::as< std::vector<double> >(aboveDF["LAI_nocomp"]);
  if(aboveDF.containsElementNamed("LAI_mistletoe")) {
    above.LAI_mistletoe = Rcpp::as< std::vector<double> >(aboveDF["LAI_mistletoe"]); 
  } else {
    above.LAI_mistletoe = std::vector<double>(aboveDF.nrows(), 0.0);
  }
  if(aboveDF.containsElementNamed("N")) above.N = Rcpp::as< std::vector<double> >(aboveDF["N"]);
  if(aboveDF.containsElementNamed("DBH")) above.DBH = Rcpp::as< std::vector<double> >(aboveDF["DBH"]);
  if(aboveDF.containsElementNamed("DBH_stump")) {
    above.DBH_stump = Rcpp::as< std::vector<double> >(aboveDF["DBH_stump"]);
  } else {
    above.DBH_stump = std::vector<double>(aboveDF.nrows(), medfate::NA_DOUBLE);
  }
  if(aboveDF.containsElementNamed("N_resprouts")) {
    above.N_resprouts = Rcpp::as< std::vector<double> >(aboveDF["N_resprouts"]);
  } else {
    above.N_resprouts = std::vector<double>(aboveDF.nrows(), medfate::NA_DOUBLE);
  }
  if(aboveDF.containsElementNamed("Cover")) above.Cover = Rcpp::as< std::vector<double> >(aboveDF["Cover"]);
  if(aboveDF.containsElementNamed("SA")) above.SA = Rcpp::as< std::vector<double> >(aboveDF["SA"]);
  if(aboveDF.containsElementNamed("Loading")) above.Loading = Rcpp::as< std::vector<double> >(aboveDF["Loading"]);
  if(aboveDF.containsElementNamed("Age")) above.Age = Rcpp::as< std::vector<double> >(aboveDF["Age"]);
  if(aboveDF.containsElementNamed("ObsID")) above.ObsID = Rcpp::as< std::vector<std::string> >(aboveDF["ObsID"]);
  
  //Below
  Rcpp::DataFrame belowDF = Rcpp::as<Rcpp::DataFrame>(x["below"]);
  below.Z50 = Rcpp::as< std::vector<double> >(belowDF["Z50"]);
  below.Z95 = Rcpp::as< std::vector<double> >(belowDF["Z95"]);
  if(belowDF.containsElementNamed("Z100")) below.Z100 = Rcpp::as< std::vector<double> >(belowDF["Z100"]);
  if(belowDF.containsElementNamed("fineRootBiomass")) below.fineRootBiomass = Rcpp::as< std::vector<double> >(belowDF["fineRootBiomass"]);
  if(belowDF.containsElementNamed("coarseRootSoilVolume")) below.coarseRootSoilVolume = Rcpp::as< std::vector<double> >(belowDF["coarseRootSoilVolume"]);
  if(belowDF.containsElementNamed("poolProportions")) below.poolProportions = Rcpp::as< std::vector<double> >(belowDF["poolProportions"]);
  
  //BelowLayers
  Rcpp::List belowLayersList = Rcpp::as<Rcpp::List>(x["belowLayers"]);
  belowLayers.V = Rcpp::as<arma::mat>(belowLayersList["V"]);
  belowLayers.L = Rcpp::as<arma::mat>(belowLayersList["L"]);
  if(belowLayersList.containsElementNamed("Wpool")) belowLayers.Wpool = Rcpp::as<arma::mat>(belowLayersList["Wpool"]);
  if(belowLayersList.containsElementNamed("VCroot_kmax")) belowLayers.VCroot_kmax = Rcpp::as<arma::mat>(belowLayersList["VCroot_kmax"]);
  if(belowLayersList.containsElementNamed("VGrhizo_kmax")) belowLayers.VGrhizo_kmax = Rcpp::as<arma::mat>(belowLayersList["VGrhizo_kmax"]);
  if(belowLayersList.containsElementNamed("RhizoPsi")) belowLayers.RhizoPsi = Rcpp::as<arma::mat>(belowLayersList["RhizoPsi"]);
  if(belowLayersList.containsElementNamed("RHOP")) {
    Rcpp::List RHOPList = belowLayersList["RHOP"];
    belowLayers.RHOP = std::vector<arma::mat>(RHOPList.size());
    for(int c = 0; c < RHOPList.size(); c++) {
      belowLayers.RHOP[c] = Rcpp::as<arma::mat>(RHOPList[c]);
    }
  }
  
  //// PARAMETER TABLES
  
  //Phenology parameters
  Rcpp::DataFrame phenoDF = Rcpp::as<Rcpp::DataFrame>(x["paramsPhenology"]);
  paramsPhenology.phenoType = Rcpp::as< std::vector<std::string> >(phenoDF["PhenologyType"]);
  for(int c = 0; c < phenoDF.nrows(); c++) {
    if(paramsPhenology.phenoType[c]=="oneflush-evergreen" || paramsPhenology.phenoType[c] == "progressive-evergreen")
      paramsPhenology.phenoType[c] = "evergreen";
  }
  if(phenoDF.containsElementNamed("GrowthDeterminacy")) paramsPhenology.growthDeterminacy = Rcpp::as< std::vector<std::string> >(phenoDF["GrowthDeterminacy"]);
  else {
    paramsPhenology.growthDeterminacy = std::vector<std::string>(phenoDF.nrows());
    for(int c = 0; c < phenoDF.nrows(); c++) {
      if(paramsPhenology.phenoType[c]=="winter-deciduous" || paramsPhenology.phenoType[c]=="winter-deciduous") {
        paramsPhenology.growthDeterminacy[c] = "determinate";
      } else {
        paramsPhenology.growthDeterminacy[c] = "intermediate";
      }
    }
  }
  if(phenoDF.containsElementNamed("SenescencePeriod")) paramsPhenology.senescencePeriod = Rcpp::as< std::vector<std::string> >(phenoDF["SenescencePeriod"]);
  else {
    paramsPhenology.senescencePeriod = std::vector<std::string>(phenoDF.nrows());
    for(int c = 0; c < phenoDF.nrows(); c++) {
      if(paramsPhenology.phenoType[c]=="winter-deciduous" || paramsPhenology.phenoType[c]=="winter-deciduous") {
        paramsPhenology.senescencePeriod[c] = "autumn";
      } else {
        paramsPhenology.senescencePeriod[c] = "spring";
      }
    }
  }
  if(phenoDF.containsElementNamed("GrowthPeriod")) paramsPhenology.growthPeriod = Rcpp::as< std::vector<std::string> >(phenoDF["GrowthPeriod"]);
  else {
    paramsPhenology.growthPeriod = std::vector<std::string>(phenoDF.nrows());
    for(int c = 0; c < phenoDF.nrows(); c++) {
      paramsPhenology.growthPeriod[c] = "spring";
    }
  }
  paramsPhenology.leafDuration = Rcpp::as< std::vector<double> >(phenoDF["LeafDuration"]);
  if(phenoDF.containsElementNamed("BudFormationDays")) paramsPhenology.budFormationDays = Rcpp::as< std::vector<int> >(phenoDF["BudFormationDays"]);
  else paramsPhenology.budFormationDays = std::vector<int>(phenoDF.nrows(), 20);
  paramsPhenology.t0gdd = Rcpp::as< std::vector<double> >(phenoDF["t0gdd"]);
  paramsPhenology.Tbgdd = Rcpp::as< std::vector<double> >(phenoDF["Tbgdd"]);
  paramsPhenology.Sgdd = Rcpp::as< std::vector<double> >(phenoDF["Sgdd"]);
  if(phenoDF.containsElementNamed("Ugdd")) paramsPhenology.Ugdd = Rcpp::as< std::vector<double> >(phenoDF["Ugdd"]);
  else {
    paramsPhenology.Ugdd = std::vector<double>(phenoDF.nrows());
    Rcpp::List control = x["control"];
    double unfoldingDD = Rcpp::as<double>(control["unfoldingDD"]);
    for(int c = 0; c < phenoDF.nrows(); c++) {
      paramsPhenology.Ugdd[c] = unfoldingDD;
    }
  }
  paramsPhenology.Ssen = Rcpp::as< std::vector<double> >(phenoDF["Ssen"]);
  paramsPhenology.Phsen = Rcpp::as< std::vector<double> >(phenoDF["Phsen"]);
  paramsPhenology.Tbsen = Rcpp::as< std::vector<double> >(phenoDF["Tbsen"]);
  paramsPhenology.xsen = Rcpp::as< std::vector<double> >(phenoDF["xsen"]);
  paramsPhenology.ysen = Rcpp::as< std::vector<double> >(phenoDF["ysen"]);
  if(phenoDF.containsElementNamed("Fsen")) paramsPhenology.Fsen = Rcpp::as< std::vector<double> >(phenoDF["Fsen"]);
  else {
    paramsPhenology.Fsen = std::vector<double>(phenoDF.nrows());
    for(int c = 0; c < phenoDF.nrows(); c++) {
      paramsPhenology.Fsen[c] = 100.0;
    }
  }
  if(phenoDF.containsElementNamed("LeafPLCCrit")) paramsPhenology.LeafPLCCrit = Rcpp::as< std::vector<double> >(phenoDF["LeafPLCCrit"]);
  else paramsPhenology.LeafPLCCrit = std::vector<double>(phenoDF.nrows(), 0.50);
  if(phenoDF.containsElementNamed("BudPLCCrit")) paramsPhenology.BudPLCCrit = Rcpp::as< std::vector<double> >(phenoDF["BudPLCCrit"]);
  else paramsPhenology.BudPLCCrit = std::vector<double>(phenoDF.nrows(), 0.88);
  if(phenoDF.containsElementNamed("LeafTSCrit")) paramsPhenology.LeafTSCrit = Rcpp::as< std::vector<double> >(phenoDF["LeafTSCrit"]);
  else paramsPhenology.LeafTSCrit = std::vector<double>(phenoDF.nrows(), 50.0);
  
  //Interception parameters
  Rcpp::DataFrame intercDF = Rcpp::as<Rcpp::DataFrame>(x["paramsInterception"]);
  if(intercDF.containsElementNamed("LeafAngle")) paramsInterception.LeafAngle = Rcpp::as< std::vector<double> >(intercDF["LeafAngle"]);
  if(intercDF.containsElementNamed("LeafAngleSD")) paramsInterception.LeafAngleSD = Rcpp::as< std::vector<double> >(intercDF["LeafAngleSD"]);
  if(intercDF.containsElementNamed("Beta_p")) paramsInterception.Beta_p = Rcpp::as< std::vector<double> >(intercDF["Beta_p"]);
  if(intercDF.containsElementNamed("Beta_q")) paramsInterception.Beta_q = Rcpp::as< std::vector<double> >(intercDF["Beta_q"]);
  if(intercDF.containsElementNamed("ClumpingIndex")) paramsInterception.ClumpingIndex = Rcpp::as< std::vector<double> >(intercDF["ClumpingIndex"]);
  if(intercDF.containsElementNamed("kPAR")) paramsInterception.kPAR = Rcpp::as< std::vector<double> >(intercDF["kPAR"]);
  if(intercDF.containsElementNamed("kSWR")) paramsInterception.kSWR = Rcpp::as< std::vector<double> >(intercDF["kSWR"]);
  if(intercDF.containsElementNamed("alphaSWR")) paramsInterception.alphaSWR = Rcpp::as< std::vector<double> >(intercDF["alphaSWR"]);
  if(intercDF.containsElementNamed("gammaSWR")) paramsInterception.gammaSWR = Rcpp::as< std::vector<double> >(intercDF["gammaSWR"]);
  if(intercDF.containsElementNamed("alphaLWR")) paramsInterception.alphaLWR = Rcpp::as< std::vector<double> >(intercDF["alphaLWR"]);
  if(intercDF.containsElementNamed("g")) paramsInterception.g = Rcpp::as< std::vector<double> >(intercDF["g"]);
  
  //Anatomy parameters
  Rcpp::DataFrame anatomyDF = Rcpp::as<Rcpp::DataFrame>(x["paramsAnatomy"]);
  if(anatomyDF.containsElementNamed("Hmax")) paramsAnatomy.Hmax = Rcpp::as< std::vector<double> >(anatomyDF["Hmax"]);
  if(anatomyDF.containsElementNamed("Hmed")) paramsAnatomy.Hmed = Rcpp::as< std::vector<double> >(anatomyDF["Hmed"]);
  paramsAnatomy.Al2As = Rcpp::as< std::vector<double> >(anatomyDF["Al2As"]);
  if(anatomyDF.containsElementNamed("Ar2Al")) paramsAnatomy.Ar2Al = Rcpp::as< std::vector<double> >(anatomyDF["Ar2Al"]);
  paramsAnatomy.SLA = Rcpp::as< std::vector<double> >(anatomyDF["SLA"]);
  if(anatomyDF.containsElementNamed("LeafWidth")) paramsAnatomy.LeafWidth = Rcpp::as< std::vector<double> >(anatomyDF["LeafWidth"]);
  paramsAnatomy.LeafDensity = Rcpp::as< std::vector<double> >(anatomyDF["LeafDensity"]);
  paramsAnatomy.WoodDensity = Rcpp::as< std::vector<double> >(anatomyDF["WoodDensity"]);
  paramsAnatomy.FineRootDensity = Rcpp::as< std::vector<double> >(anatomyDF["FineRootDensity"]);
  if(anatomyDF.containsElementNamed("conduit2sapwood")) paramsAnatomy.conduit2sapwood = Rcpp::as< std::vector<double> >(anatomyDF["conduit2sapwood"]);
  paramsAnatomy.SRL = Rcpp::as< std::vector<double> >(anatomyDF["SRL"]);
  paramsAnatomy.RLD = Rcpp::as< std::vector<double> >(anatomyDF["RLD"]);
  paramsAnatomy.r635 = Rcpp::as< std::vector<double> >(anatomyDF["r635"]);

  //Water storage parameters
  Rcpp::DataFrame waterStorageDF = Rcpp::as<Rcpp::DataFrame>(x["paramsWaterStorage"]);
  paramsWaterStorage.maxFMC = Rcpp::as< std::vector<double> >(waterStorageDF["maxFMC"]);
  if(waterStorageDF.containsElementNamed("maxMCleaf")) paramsWaterStorage.maxMCleaf = Rcpp::as< std::vector<double> >(waterStorageDF["maxMCleaf"]);
  if(waterStorageDF.containsElementNamed("maxMCstem")) paramsWaterStorage.maxMCstem = Rcpp::as< std::vector<double> >(waterStorageDF["maxMCstem"]);
  paramsWaterStorage.LeafPI0 = Rcpp::as< std::vector<double> >(waterStorageDF["LeafPI0"]);
  paramsWaterStorage.LeafEPS = Rcpp::as< std::vector<double> >(waterStorageDF["LeafEPS"]);
  paramsWaterStorage.LeafAF = Rcpp::as< std::vector<double> >(waterStorageDF["LeafAF"]);
  paramsWaterStorage.Vleaf = Rcpp::as< std::vector<double> >(waterStorageDF["Vleaf"]);
  paramsWaterStorage.StemPI0 = Rcpp::as< std::vector<double> >(waterStorageDF["StemPI0"]);
  paramsWaterStorage.StemEPS = Rcpp::as< std::vector<double> >(waterStorageDF["StemEPS"]);
  paramsWaterStorage.StemAF = Rcpp::as< std::vector<double> >(waterStorageDF["StemAF"]);
  paramsWaterStorage.Vsapwood = Rcpp::as< std::vector<double> >(waterStorageDF["Vsapwood"]);
  
  //Transpiration parameters
  Rcpp::DataFrame transpDF = Rcpp::as<Rcpp::DataFrame>(x["paramsTranspiration"]);
  if(transpDF.containsElementNamed("Tmax_LAI")) paramsTranspiration.Tmax_LAI = Rcpp::as< std::vector<double> >(transpDF["Tmax_LAI"]);
  if(transpDF.containsElementNamed("Tmax_LAIsq")) paramsTranspiration.Tmax_LAIsq = Rcpp::as< std::vector<double> >(transpDF["Tmax_LAIsq"]);
  if(transpDF.containsElementNamed("Psi_Extract")) paramsTranspiration.Psi_Extract = Rcpp::as< std::vector<double> >(transpDF["Psi_Extract"]);
  if(transpDF.containsElementNamed("Exp_Extract")) paramsTranspiration.Exp_Extract = Rcpp::as< std::vector<double> >(transpDF["Exp_Extract"]);
  if(transpDF.containsElementNamed("Gswmin")) paramsTranspiration.Gswmin = Rcpp::as< std::vector<double> >(transpDF["Gswmin"]);
  if(transpDF.containsElementNamed("Gswmax")) paramsTranspiration.Gswmax = Rcpp::as< std::vector<double> >(transpDF["Gswmax"]);
  if(transpDF.containsElementNamed("Gs_Toptim")) paramsTranspiration.Gsw_Toptim_Jarvis = Rcpp::as< std::vector<double> >(transpDF["Gs_Toptim"]);
  else if(transpDF.containsElementNamed("Gsw_Toptim_Jarvis")) paramsTranspiration.Gsw_Toptim_Jarvis = Rcpp::as< std::vector<double> >(transpDF["Gsw_Toptim_Jarvis"]);
  if(transpDF.containsElementNamed("Gs_Tsens")) paramsTranspiration.Gsw_Tsens_Jarvis = Rcpp::as< std::vector<double> >(transpDF["Gs_Tsens"]);
  else if(transpDF.containsElementNamed("Gsw_Tsens_Jarvis")) paramsTranspiration.Gsw_Tsens_Jarvis = Rcpp::as< std::vector<double> >(transpDF["Gsw_Tsens_Jarvis"]);
  if(transpDF.containsElementNamed("Gsw_AC_slope")) paramsTranspiration.Gsw_AC_slope_Baldocchi = Rcpp::as< std::vector<double> >(transpDF["Gsw_AC_slope"]);
  else if(transpDF.containsElementNamed("Gsw_AC_slope_Baldocchi")) paramsTranspiration.Gsw_AC_slope_Baldocchi = Rcpp::as< std::vector<double> >(transpDF["Gsw_AC_slope_Baldocchi"]);
  if(transpDF.containsElementNamed("Gs_P50")) paramsTranspiration.Gsw_P50_Baldocchi = Rcpp::as< std::vector<double> >(transpDF["Gs_P50"]);
  else if(transpDF.containsElementNamed("Gsw_P50_Baldocchi")) paramsTranspiration.Gsw_P50_Baldocchi = Rcpp::as< std::vector<double> >(transpDF["Gsw_P50_Baldocchi"]);
  if(transpDF.containsElementNamed("Gs_slope")) paramsTranspiration.Gsw_slope_Baldocchi = Rcpp::as< std::vector<double> >(transpDF["Gs_slope"]);
  else if(transpDF.containsElementNamed("Gsw_slope_Baldocchi")) paramsTranspiration.Gsw_slope_Baldocchi = Rcpp::as< std::vector<double> >(transpDF["Gsw_slope_Baldocchi"]);
  if(transpDF.containsElementNamed("WUE")) paramsTranspiration.WUE = Rcpp::as< std::vector<double> >(transpDF["WUE"]);
  if(transpDF.containsElementNamed("WUE_par")) paramsTranspiration.WUE_par = Rcpp::as< std::vector<double> >(transpDF["WUE_par"]);
  if(transpDF.containsElementNamed("WUE_co2")) paramsTranspiration.WUE_co2 = Rcpp::as< std::vector<double> >(transpDF["WUE_co2"]);
  if(transpDF.containsElementNamed("WUE_vpd")) paramsTranspiration.WUE_vpd = Rcpp::as< std::vector<double> >(transpDF["WUE_vpd"]);
  if(transpDF.containsElementNamed("Vmax298")) paramsTranspiration.Vmax298 = Rcpp::as< std::vector<double> >(transpDF["Vmax298"]);
  if(transpDF.containsElementNamed("Jmax298")) paramsTranspiration.Jmax298 = Rcpp::as< std::vector<double> >(transpDF["Jmax298"]);
  if(transpDF.containsElementNamed("Kmax_stemxylem")) paramsTranspiration.Kmax_stemxylem = Rcpp::as< std::vector<double> >(transpDF["Kmax_stemxylem"]);
  if(transpDF.containsElementNamed("Kmax_rootxylem")) paramsTranspiration.Kmax_rootxylem = Rcpp::as< std::vector<double> >(transpDF["Kmax_rootxylem"]);
  if(transpDF.containsElementNamed("VCleaf_kmax")) paramsTranspiration.VCleaf_kmax = Rcpp::as< std::vector<double> >(transpDF["VCleaf_kmax"]);
  if(transpDF.containsElementNamed("VCleaf_slope")) paramsTranspiration.VCleaf_slope = Rcpp::as< std::vector<double> >(transpDF["VCleaf_slope"]);
  if(transpDF.containsElementNamed("VCleaf_P50")) paramsTranspiration.VCleaf_P50 = Rcpp::as< std::vector<double> >(transpDF["VCleaf_P50"]);
  if(transpDF.containsElementNamed("VCleaf_c")) paramsTranspiration.VCleaf_c = Rcpp::as< std::vector<double> >(transpDF["VCleaf_c"]);
  if(transpDF.containsElementNamed("VCleaf_d")) paramsTranspiration.VCleaf_d = Rcpp::as< std::vector<double> >(transpDF["VCleaf_d"]);
  if(transpDF.containsElementNamed("VCleafapo_kmax")) paramsTranspiration.VCleafapo_kmax = Rcpp::as< std::vector<double> >(transpDF["VCleafapo_kmax"]);
  //Copy if existing. Otherwise copy stem VC values
  if(transpDF.containsElementNamed("VCleafapo_slope")) paramsTranspiration.VCleafapo_slope = Rcpp::as< std::vector<double> >(transpDF["VCleafapo_slope"]);
  else if(transpDF.containsElementNamed("VCstem_slope")) paramsTranspiration.VCleafapo_slope = Rcpp::as< std::vector<double> >(transpDF["VCstem_slope"]);
  if(transpDF.containsElementNamed("VCleafapo_P50")) paramsTranspiration.VCleafapo_P50 = Rcpp::as< std::vector<double> >(transpDF["VCleafapo_P50"]);
  else if(transpDF.containsElementNamed("VCstem_P50")) paramsTranspiration.VCleafapo_P50 = Rcpp::as< std::vector<double> >(transpDF["VCstem_P50"]);
  if(transpDF.containsElementNamed("VCleafapo_c")) paramsTranspiration.VCleafapo_c = Rcpp::as< std::vector<double> >(transpDF["VCleafapo_c"]);
  else if(transpDF.containsElementNamed("VCstem_c")) paramsTranspiration.VCleafapo_c = Rcpp::as< std::vector<double> >(transpDF["VCstem_c"]);
  if(transpDF.containsElementNamed("VCleafapo_d")) paramsTranspiration.VCleafapo_d = Rcpp::as< std::vector<double> >(transpDF["VCleafapo_d"]);
  else if(transpDF.containsElementNamed("VCstem_d")) paramsTranspiration.VCleafapo_d = Rcpp::as< std::vector<double> >(transpDF["VCstem_d"]);
  
  if(transpDF.containsElementNamed("kleaf_symp")) paramsTranspiration.kleaf_symp = Rcpp::as< std::vector<double> >(transpDF["kleaf_symp"]);
  if(transpDF.containsElementNamed("VCstem_kmax")) paramsTranspiration.VCstem_kmax = Rcpp::as< std::vector<double> >(transpDF["VCstem_kmax"]);
  if(transpDF.containsElementNamed("VCstem_slope")) paramsTranspiration.VCstem_slope = Rcpp::as< std::vector<double> >(transpDF["VCstem_slope"]);
  if(transpDF.containsElementNamed("VCstem_P50")) paramsTranspiration.VCstem_P50 = Rcpp::as< std::vector<double> >(transpDF["VCstem_P50"]);
  if(transpDF.containsElementNamed("VCstem_c")) paramsTranspiration.VCstem_c = Rcpp::as< std::vector<double> >(transpDF["VCstem_c"]);
  if(transpDF.containsElementNamed("VCstem_d")) paramsTranspiration.VCstem_d = Rcpp::as< std::vector<double> >(transpDF["VCstem_d"]);
  if(transpDF.containsElementNamed("kstem_xylem")) paramsTranspiration.kstem_xylem = Rcpp::as< std::vector<double> >(transpDF["kstem_xylem"]);
  if(transpDF.containsElementNamed("kstem_symp")) paramsTranspiration.kstem_symp = Rcpp::as< std::vector<double> >(transpDF["kstem_symp"]);
  if(transpDF.containsElementNamed("VCroot_kmax")) paramsTranspiration.VCroot_kmax = Rcpp::as< std::vector<double> >(transpDF["VCroot_kmax"]);
  if(transpDF.containsElementNamed("VCroot_slope")) paramsTranspiration.VCroot_slope = Rcpp::as< std::vector<double> >(transpDF["VCroot_slope"]);
  if(transpDF.containsElementNamed("VCroot_P50")) paramsTranspiration.VCroot_P50 = Rcpp::as< std::vector<double> >(transpDF["VCroot_P50"]);
  if(transpDF.containsElementNamed("VCroot_c")) paramsTranspiration.VCroot_c = Rcpp::as< std::vector<double> >(transpDF["VCroot_c"]);
  if(transpDF.containsElementNamed("VCroot_d")) paramsTranspiration.VCroot_d = Rcpp::as< std::vector<double> >(transpDF["VCroot_d"]);
  if(transpDF.containsElementNamed("VGrhizo_kmax")) paramsTranspiration.VGrhizo_kmax = Rcpp::as< std::vector<double> >(transpDF["VGrhizo_kmax"]);
  if(transpDF.containsElementNamed("Plant_kmax")) paramsTranspiration.Plant_kmax = Rcpp::as< std::vector<double> >(transpDF["Plant_kmax"]);
  if(transpDF.containsElementNamed("FR_leaf")) paramsTranspiration.FR_leaf = Rcpp::as< std::vector<double> >(transpDF["FR_leaf"]);
  if(transpDF.containsElementNamed("FR_stem")) paramsTranspiration.FR_stem = Rcpp::as< std::vector<double> >(transpDF["FR_stem"]);
  if(transpDF.containsElementNamed("FR_root")) paramsTranspiration.FR_root = Rcpp::as< std::vector<double> >(transpDF["FR_root"]);
  
  if(x.containsElementNamed("paramsGrowth")){
    Rcpp::DataFrame growthDF = Rcpp::as<Rcpp::DataFrame>(x["paramsGrowth"]);
    if(growthDF.containsElementNamed("RERleaf")) paramsGrowth.RERleaf = Rcpp::as< std::vector<double> >(growthDF["RERleaf"]);
    if(growthDF.containsElementNamed("RERsapwood")) paramsGrowth.RERsapwood = Rcpp::as< std::vector<double> >(growthDF["RERsapwood"]);
    if(growthDF.containsElementNamed("RERfineroot")) paramsGrowth.RERfineroot = Rcpp::as< std::vector<double> >(growthDF["RERfineroot"]);
    if(growthDF.containsElementNamed("CCleaf")) paramsGrowth.CCleaf = Rcpp::as< std::vector<double> >(growthDF["CCleaf"]);
    if(growthDF.containsElementNamed("CCsapwood")) paramsGrowth.CCsapwood = Rcpp::as< std::vector<double> >(growthDF["CCsapwood"]);
    if(growthDF.containsElementNamed("CCfineroot")) paramsGrowth.CCfineroot = Rcpp::as< std::vector<double> >(growthDF["CCfineroot"]);
    if(growthDF.containsElementNamed("RGRleafmax")) paramsGrowth.RGRleafmax = Rcpp::as< std::vector<double> >(growthDF["RGRleafmax"]);
    if(growthDF.containsElementNamed("RGRsapwoodmax")) paramsGrowth.RGRsapwoodmax = Rcpp::as< std::vector<double> >(growthDF["RGRsapwoodmax"]);
    if(growthDF.containsElementNamed("RGRcambiummax")) paramsGrowth.RGRcambiummax = Rcpp::as< std::vector<double> >(growthDF["RGRcambiummax"]);
    if(growthDF.containsElementNamed("RGRfinerootmax")) paramsGrowth.RGRfinerootmax = Rcpp::as< std::vector<double> >(growthDF["RGRfinerootmax"]);
    if(growthDF.containsElementNamed("RGRbud")) {
      paramsGrowth.RGRbud = Rcpp::as< std::vector<double> >(growthDF["RGRbud"]);
    } else {
      paramsGrowth.RGRbud = std::vector<double>(growthDF.nrows(), 10.0);
    } 
    if(growthDF.containsElementNamed("SRsapwood")) paramsGrowth.SRsapwood = Rcpp::as< std::vector<double> >(growthDF["SRsapwood"]);
    if(growthDF.containsElementNamed("SRfineroot")) paramsGrowth.SRfineroot = Rcpp::as< std::vector<double> >(growthDF["SRfineroot"]);
    if(growthDF.containsElementNamed("RSSG")) paramsGrowth.RSSG = Rcpp::as< std::vector<double> >(growthDF["RSSG"]);
    if(growthDF.containsElementNamed("fHDmin")) paramsGrowth.fHDmin = Rcpp::as< std::vector<double> >(growthDF["fHDmin"]);
    if(growthDF.containsElementNamed("fHDmax")) paramsGrowth.fHDmax = Rcpp::as< std::vector<double> >(growthDF["fHDmax"]);
    if(growthDF.containsElementNamed("WoodC")) paramsGrowth.WoodC = Rcpp::as< std::vector<double> >(growthDF["WoodC"]);
  }
  
  if(x.containsElementNamed("paramsMortalityRegeneration")){
    Rcpp::DataFrame mortDF = Rcpp::as<Rcpp::DataFrame>(x["paramsMortalityRegeneration"]);
    if(mortDF.containsElementNamed("MortalityBaselineRate")) paramsMortalityRegeneration.MortalityBaselineRate = Rcpp::as< std::vector<double> >(mortDF["MortalityBaselineRate"]);
    if(mortDF.containsElementNamed("SurvivalModelStep")) paramsMortalityRegeneration.SurvivalModelStep = Rcpp::as< std::vector<double> >(mortDF["SurvivalModelStep"]);
    if(mortDF.containsElementNamed("SurvivalB0")) paramsMortalityRegeneration.SurvivalB0 = Rcpp::as< std::vector<double> >(mortDF["SurvivalB0"]);
    if(mortDF.containsElementNamed("SurvivalB1")) paramsMortalityRegeneration.SurvivalB1 = Rcpp::as< std::vector<double> >(mortDF["SurvivalB1"]);
    if(mortDF.containsElementNamed("RecrTreeDensity")) paramsMortalityRegeneration.RecrTreeDensity = Rcpp::as< std::vector<double> >(mortDF["RecrTreeDensity"]);
    if(mortDF.containsElementNamed("RecrTreeDBH")) paramsMortalityRegeneration.RecrTreeDBH = Rcpp::as< std::vector<double> >(mortDF["RecrTreeDBH"]);
    if(mortDF.containsElementNamed("IngrowthTreeDensity")) paramsMortalityRegeneration.IngrowthTreeDensity = Rcpp::as< std::vector<double> >(mortDF["IngrowthTreeDensity"]);
    if(mortDF.containsElementNamed("IngrowthTreeDBH")) paramsMortalityRegeneration.IngrowthTreeDBH = Rcpp::as< std::vector<double> >(mortDF["IngrowthTreeDBH"]);
    if(mortDF.containsElementNamed("RespDist")) paramsMortalityRegeneration.RespDist = Rcpp::as< std::vector<double> >(mortDF["RespDist"]);
    if(mortDF.containsElementNamed("RespFire")) paramsMortalityRegeneration.RespFire = Rcpp::as< std::vector<double> >(mortDF["RespFire"]);
  }
  
  if(x.containsElementNamed("paramsAllometries")){
    Rcpp::DataFrame allomDF = Rcpp::as<Rcpp::DataFrame>(x["paramsAllometries"]);
    if(allomDF.containsElementNamed("Afbt")) paramsAllometries.Afbt = Rcpp::as< std::vector<double> >(allomDF["Afbt"]);
    if(allomDF.containsElementNamed("Bfbt")) paramsAllometries.Bfbt = Rcpp::as< std::vector<double> >(allomDF["Bfbt"]);
    if(allomDF.containsElementNamed("Cfbt")) paramsAllometries.Cfbt = Rcpp::as< std::vector<double> >(allomDF["Cfbt"]);
    
    if(allomDF.containsElementNamed("Aash")) paramsAllometries.Aash = Rcpp::as< std::vector<double> >(allomDF["Aash"]);
    if(allomDF.containsElementNamed("Bash")) paramsAllometries.Bash = Rcpp::as< std::vector<double> >(allomDF["Bash"]);
    if(allomDF.containsElementNamed("Absh")) paramsAllometries.Absh = Rcpp::as< std::vector<double> >(allomDF["Absh"]);
    if(allomDF.containsElementNamed("Bbsh")) paramsAllometries.Bbsh = Rcpp::as< std::vector<double> >(allomDF["Bbsh"]);
    if(allomDF.containsElementNamed("BTsh")) paramsAllometries.BTsh = Rcpp::as< std::vector<double> >(allomDF["BTsh"]);
    
    if(allomDF.containsElementNamed("Acr")) paramsAllometries.Acr = Rcpp::as< std::vector<double> >(allomDF["Acr"]);
    if(allomDF.containsElementNamed("B1cr")) paramsAllometries.B1cr = Rcpp::as< std::vector<double> >(allomDF["B1cr"]);
    if(allomDF.containsElementNamed("B2cr")) paramsAllometries.B2cr = Rcpp::as< std::vector<double> >(allomDF["B2cr"]);
    if(allomDF.containsElementNamed("B3cr")) paramsAllometries.B3cr = Rcpp::as< std::vector<double> >(allomDF["B3cr"]);
    if(allomDF.containsElementNamed("C1cr")) paramsAllometries.C1cr = Rcpp::as< std::vector<double> >(allomDF["C1cr"]);
    if(allomDF.containsElementNamed("C2cr")) paramsAllometries.C2cr = Rcpp::as< std::vector<double> >(allomDF["C2cr"]);
    
    if(allomDF.containsElementNamed("Acw")) paramsAllometries.Acw = Rcpp::as< std::vector<double> >(allomDF["Acw"]);
    if(allomDF.containsElementNamed("Bcw")) paramsAllometries.Bcw = Rcpp::as< std::vector<double> >(allomDF["Bcw"]);
    if(allomDF.containsElementNamed("Abt")) paramsAllometries.Abt = Rcpp::as< std::vector<double> >(allomDF["Abt"]);
    if(allomDF.containsElementNamed("Bbt")) paramsAllometries.Bbt = Rcpp::as< std::vector<double> >(allomDF["Bbt"]);
  }
  
  if(x.containsElementNamed("paramsLitterDecomposition")){
    Rcpp::DataFrame litterDF = Rcpp::as<Rcpp::DataFrame>(x["paramsLitterDecomposition"]);
    if(litterDF.containsElementNamed("Species")) paramsLitterDecomposition.Species = Rcpp::as< std::vector<std::string> >(litterDF["Species"]);
    if(litterDF.containsElementNamed("LeafLignin")) paramsLitterDecomposition.LeafLignin = Rcpp::as< std::vector<double> >(litterDF["LeafLignin"]);
    if(litterDF.containsElementNamed("WoodLignin")) paramsLitterDecomposition.WoodLignin = Rcpp::as< std::vector<double> >(litterDF["WoodLignin"]);
    if(litterDF.containsElementNamed("FineRootLignin")) paramsLitterDecomposition.FineRootLignin = Rcpp::as< std::vector<double> >(litterDF["FineRootLignin"]);
    if(litterDF.containsElementNamed("Nleaf")) paramsLitterDecomposition.Nleaf = Rcpp::as< std::vector<double> >(litterDF["Nleaf"]);
    if(litterDF.containsElementNamed("Nsapwood")) paramsLitterDecomposition.Nsapwood = Rcpp::as< std::vector<double> >(litterDF["Nsapwood"]);
    if(litterDF.containsElementNamed("Nfineroot")) paramsLitterDecomposition.Nfineroot = Rcpp::as< std::vector<double> >(litterDF["Nfineroot"]);
  }
  
  
  //// INTERNAL VARIABLES
  
  //Internal phenology variables
  Rcpp::DataFrame internalPhenoDF = Rcpp::as<Rcpp::DataFrame>(x["internalPhenology"]);
  internalPhenology.gdd = Rcpp::as< std::vector<double> >(internalPhenoDF["gdd"]);
  internalPhenology.sen = Rcpp::as< std::vector<double> >(internalPhenoDF["sen"]);
  internalPhenology.budFormation = Rcpp::as< std::vector<bool> >(internalPhenoDF["budFormation"]);
  if(internalPhenoDF.containsElementNamed("leafOrganogenesisDuration")) {
    internalPhenology.leafOrganogenesisDuration = Rcpp::as< std::vector<int> >(internalPhenoDF["leafOrganogenesisDuration"]);
  } else {
    internalPhenology.leafOrganogenesisDuration = std::vector<int>(internalPhenoDF.nrows(), 0.0);
  }
  internalPhenology.leafUnfolding = Rcpp::as< std::vector<bool> >(internalPhenoDF["leafUnfolding"]);
  internalPhenology.leafSenescence = Rcpp::as< std::vector<bool> >(internalPhenoDF["leafSenescence"]);
  if(internalPhenoDF.containsElementNamed("leafDormancy")) {
    internalPhenology.budDormancy = Rcpp::as< std::vector<bool> >(internalPhenoDF["leafDormancy"]);
  } else {
    internalPhenology.budDormancy = Rcpp::as< std::vector<bool> >(internalPhenoDF["budDormancy"]);
  }
  internalPhenology.phi = Rcpp::as< std::vector<double> >(internalPhenoDF["phi"]);
  if(internalPhenoDF.containsElementNamed("phiPrev")) {
    internalPhenology.phiPrev = Rcpp::as< std::vector<double> >(internalPhenoDF["phiPrev"]);
  } else {
    internalPhenology.phiPrev = std::vector<double>(internalPhenoDF.nrows(), 0.0);
  }
  //Internal LAI distribution
  if(x.containsElementNamed("internalLAIDistribution")){
    Rcpp::List intLAIDist = x["internalLAIDistribution"];
    internalLAIDistribution.PrevLAIdead = Rcpp::as< std::vector<double> >(intLAIDist["PrevLAIdead"]);
    internalLAIDistribution.PrevLAIexpanded = Rcpp::as< std::vector<double> >(intLAIDist["PrevLAIexpanded"]);
    internalLAIDistribution.PARcohort = Rcpp::as< std::vector<double> >(intLAIDist["PARcohort"]);
    Rcpp::NumericMatrix liveMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["live"]);
    Rcpp::NumericMatrix expandedMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["expanded"]);
    Rcpp::NumericMatrix deadMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["dead"]);
    internalLAIDistribution.live = Rcpp::as<arma::mat>(liveMat);
    internalLAIDistribution.dead = Rcpp::as<arma::mat>(deadMat);
    internalLAIDistribution.expanded = Rcpp::as<arma::mat>(expandedMat);
    if(intLAIDist.containsElementNamed("PrevLAImistletoe")) {
      internalLAIDistribution.PrevLAImistletoe = Rcpp::as< std::vector<double> >(intLAIDist["PrevLAImistletoe"]);
    } else {
      internalLAIDistribution.PrevLAImistletoe = std::vector<double>(internalLAIDistribution.live.size(), 0.0);
    }
    if(intLAIDist.containsElementNamed("mistletoe")) {
      Rcpp::NumericMatrix mistletoeMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["mistletoe"]);
      internalLAIDistribution.mistletoe = Rcpp::as<arma::mat>(mistletoeMat);
    } else {
      internalLAIDistribution.mistletoe = arma::mat(liveMat.nrow(), liveMat.ncol());
      internalLAIDistribution.mistletoe.fill(0.0);
    }
  }
  //Internal water variables
  if(x.containsElementNamed("internalWater")) {
    Rcpp::DataFrame internalWaterDF = Rcpp::as<Rcpp::DataFrame>(x["internalWater"]);
    if(internalWaterDF.containsElementNamed("Einst")) internalWater.Einst = Rcpp::as< std::vector<double> >(internalWaterDF["Einst"]);
    if(internalWaterDF.containsElementNamed("Emist")) internalWater.Emist = Rcpp::as< std::vector<double> >(internalWaterDF["Emist"]);
    if(internalWaterDF.containsElementNamed("Elim")) internalWater.Elim = Rcpp::as< std::vector<double> >(internalWaterDF["Elim"]);
    if(internalWaterDF.containsElementNamed("Emin_L")) internalWater.Emin_L = Rcpp::as< std::vector<double> >(internalWaterDF["Emin_L"]);
    if(internalWaterDF.containsElementNamed("Emin_S")) internalWater.Emin_S = Rcpp::as< std::vector<double> >(internalWaterDF["Emin_S"]);
    if(internalWaterDF.containsElementNamed("PlantPsi")) internalWater.PlantPsi = Rcpp::as< std::vector<double> >(internalWaterDF["PlantPsi"]);
    if(internalWaterDF.containsElementNamed("RootCrownPsi")) internalWater.RootCrownPsi = Rcpp::as< std::vector<double> >(internalWaterDF["RootCrownPsi"]);
    if(internalWaterDF.containsElementNamed("LeafPsi")) internalWater.LeafPsi = Rcpp::as< std::vector<double> >(internalWaterDF["LeafPsi"]);
    if(internalWaterDF.containsElementNamed("StemPsi")) internalWater.StemPsi = Rcpp::as< std::vector<double> >(internalWaterDF["StemPsi"]);
    if(internalWaterDF.containsElementNamed("LeafSympPsi")) internalWater.LeafSympPsi = Rcpp::as< std::vector<double> >(internalWaterDF["LeafSympPsi"]);
    if(internalWaterDF.containsElementNamed("StemSympPsi")) internalWater.StemSympPsi = Rcpp::as< std::vector<double> >(internalWaterDF["StemSympPsi"]);
    if(internalWaterDF.containsElementNamed("LeafPLC")) internalWater.LeafPLC = Rcpp::as< std::vector<double> >(internalWaterDF["LeafPLC"]);
    if(internalWaterDF.containsElementNamed("StemPLC")) internalWater.StemPLC = Rcpp::as< std::vector<double> >(internalWaterDF["StemPLC"]);
  }
  //Internal carbon variables
  if(x.containsElementNamed("internalCarbon")) {
    Rcpp::DataFrame internalCarbonDF = Rcpp::as<Rcpp::DataFrame>(x["internalCarbon"]);
    internalCarbon.sugarLeaf = Rcpp::as< std::vector<double> >(internalCarbonDF["sugarLeaf"]);
    internalCarbon.starchLeaf = Rcpp::as< std::vector<double> >(internalCarbonDF["starchLeaf"]);
    internalCarbon.sugarSapwood = Rcpp::as< std::vector<double> >(internalCarbonDF["sugarSapwood"]);
    internalCarbon.starchSapwood = Rcpp::as< std::vector<double> >(internalCarbonDF["starchSapwood"]);
  }
  
  //Internal mortality variables
  if(x.containsElementNamed("internalMortality")) {
    Rcpp::DataFrame internalMortalityDF = Rcpp::as<Rcpp::DataFrame>(x["internalMortality"]);
    internalMortality.N_dead = Rcpp::as< std::vector<double> >(internalMortalityDF["N_dead"]);
    internalMortality.N_starvation = Rcpp::as< std::vector<double> >(internalMortalityDF["N_starvation"]);
    internalMortality.N_dessication = Rcpp::as< std::vector<double> >(internalMortalityDF["N_dessication"]);
    internalMortality.N_burnt = Rcpp::as< std::vector<double> >(internalMortalityDF["N_burnt"]);
    internalMortality.Cover_dead = Rcpp::as< std::vector<double> >(internalMortalityDF["Cover_dead"]);
    internalMortality.Cover_starvation = Rcpp::as< std::vector<double> >(internalMortalityDF["Cover_starvation"]);
    internalMortality.Cover_dessication = Rcpp::as< std::vector<double> >(internalMortalityDF["Cover_dessication"]);
    internalMortality.Cover_burnt = Rcpp::as< std::vector<double> >(internalMortalityDF["Cover_burnt"]);
    if(internalMortalityDF.containsElementNamed("N_resprouting_stumps")) internalMortality.N_resprouting_stumps = Rcpp::as< std::vector<double> >(internalMortalityDF["N_resprouting_stumps"]);
    if(internalMortalityDF.containsElementNamed("Cover_resprouting_stumps")) internalMortality.Cover_resprouting_stumps = Rcpp::as< std::vector<double> >(internalMortalityDF["Cover_resprouting_stumps"]);
    if(internalMortalityDF.containsElementNamed("Snag_smallbranches")) internalMortality.Snag_smallbranches = Rcpp::as< std::vector<double> >(internalMortalityDF["Snag_smallbranches"]);
    if(internalMortalityDF.containsElementNamed("Snag_largewood")) internalMortality.Snag_largewood = Rcpp::as< std::vector<double> >(internalMortalityDF["Snag_largewood"]);
  }
  
  //Internal allocation variables
  if(x.containsElementNamed("internalAllocation")) {
    Rcpp::DataFrame internalAllocationDF = Rcpp::as<Rcpp::DataFrame>(x["internalAllocation"]);
    internalAllocation.allocationTarget = Rcpp::as< std::vector<double> >(internalAllocationDF["allocationTarget"]);
    internalAllocation.leafAreaTarget = Rcpp::as< std::vector<double> >(internalAllocationDF["leafAreaTarget"]);
    if(internalAllocationDF.containsElementNamed("leafOrganogenesisEfficiency")) {
      internalAllocation.leafOrganogenesisEfficiency = Rcpp::as< std::vector<double> >(internalAllocationDF["leafOrganogenesisEfficiency"]); 
    } else {
      internalAllocation.leafOrganogenesisEfficiency = std::vector<double>(internalAllocationDF.nrow(), medfate::NA_DOUBLE);
    }
    if(internalAllocationDF.containsElementNamed("leafAreaPreformed")) {
      internalAllocation.leafAreaPreformed = Rcpp::as< std::vector<double> >(internalAllocationDF["leafAreaPreformed"]);
    } else {
      internalAllocation.leafAreaPreformed = std::vector<double>(internalAllocationDF.nrow(), 0.0);
    }
    if(internalAllocationDF.containsElementNamed("leafAreaSenescence")) {
      internalAllocation.leafAreaSenescence = Rcpp::as< std::vector<double> >(internalAllocationDF["leafAreaSenescence"]);
    } else {
      internalAllocation.leafAreaSenescence = std::vector<double>(internalAllocationDF.nrow(), 0.0);
    }
    internalAllocation.sapwoodAreaTarget = Rcpp::as< std::vector<double> >(internalAllocationDF["sapwoodAreaTarget"]);
    internalAllocation.fineRootBiomassTarget = Rcpp::as< std::vector<double> >(internalAllocationDF["fineRootBiomassTarget"]);
    if(internalAllocationDF.containsElementNamed("crownBudPercent")) internalAllocation.crownBudPercent = Rcpp::as< std::vector<double> >(internalAllocationDF["crownBudPercent"]);
    if(internalAllocationDF.containsElementNamed("resproutingVigour")) {
      internalAllocation.resproutingVigour = Rcpp::as< std::vector<double> >(internalAllocationDF["resproutingVigour"]);
    } else {
      internalAllocation.resproutingVigour = std::vector<double>(internalAllocationDF.nrow(), 1.0);
    }
  }
  
  //Internal snag variables
  if(x.containsElementNamed("internalSnags")) {
    Rcpp::DataFrame internalSnagDF = Rcpp::as<Rcpp::DataFrame>(x["internalSnags"]);
    internalSnags.Species = Rcpp::as< std::vector<std::string> >(internalSnagDF["Species"]);
    internalSnags.DBH = Rcpp::as< std::vector<double> >(internalSnagDF["DBH"]);
    internalSnags.Height = Rcpp::as< std::vector<double> >(internalSnagDF["Height"]);
    internalSnags.DeathAge = Rcpp::as< std::vector<double> >(internalSnagDF["DeathAge"]);
    internalSnags.SmallBranches = Rcpp::as< std::vector<double> >(internalSnagDF["SmallBranches"]);
    internalSnags.LargeWood = Rcpp::as< std::vector<double> >(internalSnagDF["LargeWood"]);
  }
  
  //Internal litter variables
  if(x.containsElementNamed("internalLitter")) {
    Rcpp::DataFrame internalLitterDF = Rcpp::as<Rcpp::DataFrame>(x["internalLitter"]);
    internalLitter.Species = Rcpp::as< std::vector<std::string> >(internalLitterDF["Species"]);
    internalLitter.Leaves = Rcpp::as< std::vector<double> >(internalLitterDF["Leaves"]);
    internalLitter.Twigs = Rcpp::as< std::vector<double> >(internalLitterDF["Twigs"]);
    internalLitter.SmallBranches = Rcpp::as< std::vector<double> >(internalLitterDF["SmallBranches"]);
    internalLitter.LargeWood = Rcpp::as< std::vector<double> >(internalLitterDF["LargeWood"]);
    internalLitter.CoarseRoots = Rcpp::as< std::vector<double> >(internalLitterDF["CoarseRoots"]);
    internalLitter.FineRoots = Rcpp::as< std::vector<double> >(internalLitterDF["FineRoots"]);
  }
  //Internal SOC variables
  if(x.containsElementNamed("internalSOC")) {
    Rcpp::NumericVector internalSOCDF = Rcpp::as<Rcpp::NumericVector>(x["internalSOC"]);
    internalSOC.SurfaceMetabolic = Rcpp::as<double>(internalSOCDF["SurfaceMetabolic"]);
    internalSOC.BelowgroundMetabolic = Rcpp::as<double>(internalSOCDF["BelowgroundMetabolic"]);
    internalSOC.SurfaceActive = Rcpp::as<double>(internalSOCDF["SurfaceActive"]);
    internalSOC.BelowgroundActive = Rcpp::as<double>(internalSOCDF["BelowgroundActive"]);
    internalSOC.SurfaceSlow = Rcpp::as<double>(internalSOCDF["SurfaceSlow"]);
    internalSOC.BelowgroundSlow = Rcpp::as<double>(internalSOCDF["BelowgroundSlow"]);
    internalSOC.BelowgroundPassive = Rcpp::as<double>(internalSOCDF["BelowgroundPassive"]);
  }
  
  //Internal FCCS variables
  if(x.containsElementNamed("internalFCCS")) {
    Rcpp::DataFrame fccsDF = Rcpp::as<Rcpp::DataFrame>(x["internalFCCS"]);
    if(fccsDF.nrows()>0) {
      internalFCCS.w = Rcpp::as< std::vector<double> >(fccsDF["w"]);
      internalFCCS.cover = Rcpp::as< std::vector<double> >(fccsDF["cover"]);
      internalFCCS.hbc = Rcpp::as< std::vector<double> >(fccsDF["hbc"]);
      internalFCCS.htc = Rcpp::as< std::vector<double> >(fccsDF["htc"]);
      internalFCCS.habc = Rcpp::as< std::vector<double> >(fccsDF["habc"]);
      internalFCCS.hatc = Rcpp::as< std::vector<double> >(fccsDF["hatc"]);
      internalFCCS.delta = Rcpp::as< std::vector<double> >(fccsDF["delta"]);
      internalFCCS.rhob = Rcpp::as< std::vector<double> >(fccsDF["rhob"]);
      internalFCCS.rhop = Rcpp::as< std::vector<double> >(fccsDF["rhop"]);
      internalFCCS.PV = Rcpp::as< std::vector<double> >(fccsDF["PV"]);
      internalFCCS.beta = Rcpp::as< std::vector<double> >(fccsDF["beta"]);
      internalFCCS.betarel = Rcpp::as< std::vector<double> >(fccsDF["betarel"]);
      internalFCCS.etabetarel = Rcpp::as< std::vector<double> >(fccsDF["etabetarel"]);
      internalFCCS.sigma = Rcpp::as< std::vector<double> >(fccsDF["sigma"]);
      internalFCCS.pDead = Rcpp::as< std::vector<double> >(fccsDF["pDead"]);
      internalFCCS.FAI = Rcpp::as< std::vector<double> >(fccsDF["FAI"]);
      internalFCCS.h = Rcpp::as< std::vector<double> >(fccsDF["h"]);
      internalFCCS.RV = Rcpp::as< std::vector<double> >(fccsDF["RV"]);
      internalFCCS.MinFMC = Rcpp::as< std::vector<double> >(fccsDF["MinFMC"]);
      internalFCCS.MaxFMC = Rcpp::as< std::vector<double> >(fccsDF["MaxFMC"]);
      internalFCCS.ActFMC = Rcpp::as< std::vector<double> >(fccsDF["ActFMC"]);
    }
  }
}

// Creates a data frame with cohort information
Rcpp::DataFrame copyCohorts_c(const Cohorts& cohorts) {
  Rcpp::DataFrame cohortsDF = Rcpp::DataFrame::create(
    Rcpp::Named("SP") = Rcpp::wrap(cohorts.SpeciesIndex),
    Rcpp::Named("Name") = Rcpp::wrap(cohorts.SpeciesName)
  );
  cohortsDF.attr("row.names") = Rcpp::wrap(cohorts.CohortCode);
  return(cohortsDF);
}

// Assumes that x was the original list from which the struct was generated
void ModelInput::copyStateToList(Rcpp::List x) {
  WaterBalanceModelInput::copyStateToList(x);

  if(x.containsElementNamed("herbLAI")) x["herbLAI"] = herbLAI;
  if(x.containsElementNamed("herbLAImax")) x["herbLAImax"] = herbLAImax;
  
  int nlayers = soil.getNlayers();
  
  //Canopy
  // Rcpp::Rcout<< "copy canopy\n";
  Rcpp::DataFrame canopyDF = Rcpp::as<Rcpp::DataFrame>(x["canopy"]);
  int ncanlayers = canopyDF.nrows();
  Rcpp::NumericVector zlow = canopyDF["zlow"];
  Rcpp::NumericVector zmid = canopyDF["zmid"];
  Rcpp::NumericVector zup = canopyDF["zup"];
  Rcpp::NumericVector LAIlive = canopyDF["LAIlive"];
  Rcpp::NumericVector LAIexpanded = canopyDF["LAIexpanded"];
  Rcpp::NumericVector LAIdead = canopyDF["LAIdead"];
  Rcpp::NumericVector Tair = canopyDF["Tair"];
  Rcpp::NumericVector Cair = canopyDF["Cair"];
  Rcpp::NumericVector VPair = canopyDF["VPair"];
  for(int l = 0;l < ncanlayers; l++) {
    zlow[l] = canopy.zlow[l];
    zmid[l] = canopy.zmid[l];
    zup[l] = canopy.zup[l];
    LAIlive[l] = canopy.LAIlive[l];
    LAIdead[l] = canopy.LAIdead[l];
    LAIexpanded[l] = canopy.LAIexpanded[l];
    Tair[l] = canopy.Tair[l];
    Cair[l] = canopy.Cair[l];
    VPair[l] = canopy.VPair[l];
    // Rcpp::Rcout << l << ": " <<  canopy.LAIexpanded[l] << "\n";
  }
  if(canopyDF.containsElementNamed("LAImistletoe")) {
    Rcpp::NumericVector LAImistletoe = canopyDF["LAImistletoe"];
    for(int l = 0;l < ncanlayers; l++) {
      LAImistletoe[l] = canopy.LAImistletoe[l];
    }
  }

  //Cohort definition does not change with spwb/growth simulations

  //Above
  // Rcpp::Rcout<< "copy above\n";
  Rcpp::DataFrame aboveDF = Rcpp::as<Rcpp::DataFrame>(x["above"]);
  int numCohorts = aboveDF.nrows();
  Rcpp::NumericVector H = aboveDF["H"];
  Rcpp::NumericVector CR = aboveDF["CR"];
  Rcpp::NumericVector LAI_live = aboveDF["LAI_live"];
  Rcpp::NumericVector LAI_dead = aboveDF["LAI_dead"];
  Rcpp::NumericVector LAI_expanded = aboveDF["LAI_expanded"];
  for(int c = 0;c < numCohorts; c++) {
    H[c] = above.H[c];
    CR[c] = above.CR[c];
    LAI_live[c] = above.LAI_live[c];
    LAI_dead[c] = above.LAI_dead[c];
    LAI_expanded[c] = above.LAI_expanded[c];
  }
  if(aboveDF.containsElementNamed("LAI_nocomp")) {
    Rcpp::NumericVector LAI_nocomp = aboveDF["LAI_nocomp"];
    for(int c = 0;c < numCohorts; c++) LAI_nocomp[c] = above.LAI_nocomp[c];
  }
  if(aboveDF.containsElementNamed("N")) {
    Rcpp::NumericVector N = aboveDF["N"];
    for(int c = 0;c < numCohorts; c++) N[c] = above.N[c];
  }
  if(aboveDF.containsElementNamed("Cover")) {
    Rcpp::NumericVector Cover = aboveDF["Cover"];
    for(int c = 0;c < numCohorts; c++) Cover[c] = above.Cover[c];
  }
  if(aboveDF.containsElementNamed("DBH")) {
    Rcpp::NumericVector DBH = aboveDF["DBH"];
    for(int c = 0;c < numCohorts; c++) {
      DBH[c] = above.DBH[c];
      // Rcpp::Rcout<< above.DBH[c]<<"\n";
    }
  }
  if(aboveDF.containsElementNamed("DBH_stump")) {
    Rcpp::NumericVector DBH_stump = aboveDF["DBH_stump"];
    for(int c = 0;c < numCohorts; c++) DBH_stump[c] = above.DBH_stump[c];
  }
  if(aboveDF.containsElementNamed("N_resprouts")) {
    Rcpp::NumericVector N_resprouts = aboveDF["N_resprouts"];
    for(int c = 0;c < numCohorts; c++) N_resprouts[c] = above.N_resprouts[c];
  }
  if(aboveDF.containsElementNamed("SA")) {
    Rcpp::NumericVector SA = aboveDF["SA"];
    for(int c = 0;c < numCohorts; c++) SA[c] = above.SA[c];
  }
  if(aboveDF.containsElementNamed("Loading")) {
    Rcpp::NumericVector Loading = aboveDF["Loading"];
    for(int c = 0;c < numCohorts; c++) Loading[c] = above.Loading[c];
  }
  if(aboveDF.containsElementNamed("Age")) {
    Rcpp::NumericVector Age = aboveDF["Age"];
    for(int c = 0;c < numCohorts; c++) Age[c] = above.Age[c];
  }
  if(aboveDF.containsElementNamed("ObsID")) {
    Rcpp::CharacterVector ObsID = aboveDF["ObsID"];
    for(int c = 0;c < numCohorts; c++) ObsID[c] = above.ObsID[c];
  }

  //Below
  // Rcpp::Rcout<< "copy below\n";
  Rcpp::DataFrame belowDF = Rcpp::as<Rcpp::DataFrame>(x["below"]);
  Rcpp::NumericVector Z50 = belowDF["Z50"];
  Rcpp::NumericVector Z95 = belowDF["Z95"];
  for(int c = 0;c < numCohorts; c++) {
    Z50[c] = below.Z50[c];
    Z95[c] = below.Z95[c];
  }
  if(belowDF.containsElementNamed("Z100")) {
    Rcpp::NumericVector Z100 = belowDF["Z100"];
    for(int c = 0;c < numCohorts; c++) Z100[c] = below.Z100[c];
  }
  if(belowDF.containsElementNamed("fineRootBiomass")) {
    Rcpp::NumericVector fineRootBiomass = belowDF["fineRootBiomass"];
    for(int c = 0;c < numCohorts; c++) fineRootBiomass[c] = below.fineRootBiomass[c];
  }
  if(belowDF.containsElementNamed("coarseRootSoilVolume")) {
    Rcpp::NumericVector coarseRootSoilVolume = belowDF["coarseRootSoilVolume"];
    for(int c = 0;c < numCohorts; c++) coarseRootSoilVolume[c] = below.coarseRootSoilVolume[c];
  }
  if(belowDF.containsElementNamed("poolProportions")) {
    Rcpp::NumericVector poolProportions = belowDF["poolProportions"];
    for(int c = 0;c < numCohorts; c++) poolProportions[c] = below.poolProportions[c];
  }

  //BelowLayers
  Rcpp::List belowLayersList = Rcpp::as<Rcpp::List>(x["belowLayers"]);
  Rcpp::NumericMatrix V = belowLayersList["V"];
  Rcpp::NumericMatrix L = belowLayersList["L"];
  for(int c = 0;c < numCohorts; c++) {
    for(int l = 0;l < nlayers; l++) {
      L(c,l) = belowLayers.L(c,l);
      V(c,l) = belowLayers.V(c,l);
    }
  }
  if(belowLayersList.containsElementNamed("Wpool")) {
    Rcpp::NumericMatrix Wpool = belowLayersList["Wpool"];
    for(int c = 0;c < numCohorts; c++) {
      for(int l = 0;l < nlayers; l++) {
        Wpool(c,l) = belowLayers.Wpool(c,l);
      }
    }
  }
  if(belowLayersList.containsElementNamed("VGrhizo_kmax")) {
    Rcpp::NumericMatrix VGrhizo_kmax = belowLayersList["VGrhizo_kmax"];
    for(int c = 0;c < numCohorts; c++) {
      for(int l = 0;l < nlayers; l++) {
        VGrhizo_kmax(c,l) = belowLayers.VGrhizo_kmax(c,l);
      }
    }
  }
  if(belowLayersList.containsElementNamed("RhizoPsi")) {
    Rcpp::NumericMatrix RhizoPsi = belowLayersList["RhizoPsi"];
    for(int c = 0;c < numCohorts; c++) {
      for(int l = 0;l < nlayers; l++) {
        RhizoPsi(c,l) = belowLayers.RhizoPsi(c,l);
      }
    }
  }
  if(belowLayersList.containsElementNamed("RHOP")) {
    Rcpp::List RHOPList = belowLayersList["RHOP"];
    for(int c = 0; c < RHOPList.size(); c++) {
      Rcpp::NumericMatrix RHOP = RHOPList[c];
      for(int c2 = 0;c2 < numCohorts; c2++) {
        for(int l = 0;l < nlayers; l++) {
          RHOP(c2,l) = belowLayers.RHOP[c](c2,l);
        }
      }
    }
  }


  //Internal phenology variables
  // Rcpp::Rcout<< "copy internal pheno\n";
  Rcpp::DataFrame internalPhenoDF = Rcpp::as<Rcpp::DataFrame>(x["internalPhenology"]);
  Rcpp::NumericVector gdd = internalPhenoDF["gdd"];
  Rcpp::NumericVector sen = internalPhenoDF["sen"];
  Rcpp::LogicalVector budFormation = internalPhenoDF["budFormation"];
  Rcpp::LogicalVector leafUnfolding = internalPhenoDF["leafUnfolding"];
  Rcpp::LogicalVector leafSenescence = internalPhenoDF["leafSenescence"];
  Rcpp::LogicalVector budDormancy;
  if(internalPhenoDF.containsElementNamed("leafDormancy")) {
    budDormancy = internalPhenoDF["leafDormancy"];
  } else {
    budDormancy = internalPhenoDF["budDormancy"];
  }
  
  Rcpp::NumericVector phi = internalPhenoDF["phi"];
  for(int c = 0;c < numCohorts; c++) {
    gdd[c] = internalPhenology.gdd[c];
    sen[c] = internalPhenology.sen[c];
    budFormation[c] = internalPhenology.budFormation[c];
    leafUnfolding[c] = internalPhenology.leafUnfolding[c];
    leafSenescence[c] = internalPhenology.leafSenescence[c];
    budDormancy[c] = internalPhenology.budDormancy[c];
    phi[c] = internalPhenology.phi[c];
  }
  if(internalPhenoDF.containsElementNamed("leafOrganogenesisDuration")) {
    Rcpp::IntegerVector leafOrganogenesisDuration = internalPhenoDF["leafOrganogenesisDuration"];
    for(int c = 0;c < numCohorts; c++) {
      leafOrganogenesisDuration[c] = internalPhenology.leafOrganogenesisDuration[c];
    }
  }
  if(internalPhenoDF.containsElementNamed("phiPrev")) {
    Rcpp::NumericVector phiPrev = internalPhenoDF["phiPrev"];
    for(int c = 0;c < numCohorts; c++) {
      phiPrev[c] = internalPhenology.phiPrev[c];
    }
  }
  //Internal LAI distribution
  // Rcpp::Rcout<< "copy internal LAI dist\n";
  if(x.containsElementNamed("internalLAIDistribution")){
    Rcpp::List intLAIDist = x["internalLAIDistribution"];
    Rcpp::NumericVector PrevLAIdead = intLAIDist["PrevLAIdead"];
    Rcpp::NumericVector PrevLAIexpanded = intLAIDist["PrevLAIexpanded"];
    Rcpp::NumericVector PARcohort = intLAIDist["PARcohort"];
    for(int c = 0;c < numCohorts; c++) {
      PrevLAIdead[c] = internalLAIDistribution.PrevLAIdead[c];
      PrevLAIexpanded[c] = internalLAIDistribution.PrevLAIexpanded[c];
      PARcohort[c] = internalLAIDistribution.PARcohort[c];
    }
    Rcpp::NumericMatrix liveMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["live"]);
    Rcpp::NumericMatrix expandedMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["expanded"]);
    Rcpp::NumericMatrix deadMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["dead"]);
    for(int c = 0;c < numCohorts; c++) {
      for(int l = 0;l < ncanlayers; l++) {
        liveMat(l,c) = internalLAIDistribution.live(l,c);
        expandedMat(l,c) = internalLAIDistribution.expanded(l,c);
        deadMat(l,c) = internalLAIDistribution.dead(l,c);
        // Rcpp::Rcout<< "In copy state: "<< l << " " << c << " "<< expandedMat(l,c)<<"\n";
      }
    }
    if(intLAIDist.containsElementNamed("PrevLAIMistletoe")) {
      Rcpp::NumericVector PrevLAIMistletoe = intLAIDist["PrevLAIMistletoe"];
      for(int c = 0;c < numCohorts; c++) {
        PrevLAIMistletoe[c] = internalLAIDistribution.PrevLAImistletoe[c];
      }
    }
    if(intLAIDist.containsElementNamed("mistletoe")) {
      Rcpp::NumericMatrix mistletoeMat = Rcpp::as<Rcpp::NumericMatrix>(intLAIDist["mistletoe"]);
      for(int c = 0;c < numCohorts; c++) {
        for(int l = 0;l < ncanlayers; l++) {
          mistletoeMat(l,c) = internalLAIDistribution.mistletoe(l,c);
        }
      }
    }
  }

  //Internal water variables
  if(x.containsElementNamed("internalWater")) {
    Rcpp::DataFrame internalWaterDF = Rcpp::as<Rcpp::DataFrame>(x["internalWater"]);
    if(internalWaterDF.containsElementNamed("Einst")) {
      Rcpp::NumericVector Einst = internalWaterDF["Einst"];
      for(int c = 0;c < numCohorts; c++) Einst[c] = internalWater.Einst[c];
    }
    if(internalWaterDF.containsElementNamed("Emist")) {
      Rcpp::NumericVector Emist = internalWaterDF["Emist"];
      for(int c = 0;c < numCohorts; c++) Emist[c] = internalWater.Emist[c];
    }
    if(internalWaterDF.containsElementNamed("Elim")) {
      Rcpp::NumericVector Elim = internalWaterDF["Elim"];
      for(int c = 0;c < numCohorts; c++) Elim[c] = internalWater.Elim[c];
    }
    if(internalWaterDF.containsElementNamed("Emin_L")) {
      Rcpp::NumericVector Emin_L = internalWaterDF["Emin_L"];
      for(int c = 0;c < numCohorts; c++) Emin_L[c] = internalWater.Emin_L[c];
    }
    if(internalWaterDF.containsElementNamed("Emin_S")) {
      Rcpp::NumericVector Emin_S = internalWaterDF["Emin_S"];
      for(int c = 0;c < numCohorts; c++) Emin_S[c] = internalWater.Emin_S[c];
    }
    if(internalWaterDF.containsElementNamed("PlantPsi")) {
      Rcpp::NumericVector PlantPsi = internalWaterDF["PlantPsi"];
      for(int c = 0;c < numCohorts; c++) PlantPsi[c] = internalWater.PlantPsi[c];
    }
    if(internalWaterDF.containsElementNamed("RootCrownPsi")) {
      Rcpp::NumericVector RootCrownPsi = internalWaterDF["RootCrownPsi"];
      for(int c = 0;c < numCohorts; c++) RootCrownPsi[c] = internalWater.RootCrownPsi[c];
    }
    if(internalWaterDF.containsElementNamed("LeafPsi")) {
      Rcpp::NumericVector LeafPsi = internalWaterDF["LeafPsi"];
      for(int c = 0;c < numCohorts; c++) LeafPsi[c] = internalWater.LeafPsi[c];
    }
    if(internalWaterDF.containsElementNamed("StemPsi")) {
      Rcpp::NumericVector StemPsi = internalWaterDF["StemPsi"];
      for(int c = 0;c < numCohorts; c++) StemPsi[c] = internalWater.StemPsi[c];
    }
    if(internalWaterDF.containsElementNamed("LeafSympPsi")) {
      Rcpp::NumericVector LeafSympPsi = internalWaterDF["LeafSympPsi"];
      for(int c = 0;c < numCohorts; c++) LeafSympPsi[c] = internalWater.LeafSympPsi[c];
    }
    if(internalWaterDF.containsElementNamed("StemSympPsi")) {
      Rcpp::NumericVector StemSympPsi = internalWaterDF["StemSympPsi"];
      for(int c = 0;c < numCohorts; c++) StemSympPsi[c] = internalWater.StemSympPsi[c];
    }
    if(internalWaterDF.containsElementNamed("LeafPLC")) {
      Rcpp::NumericVector LeafPLC = internalWaterDF["LeafPLC"];
      for(int c = 0;c < numCohorts; c++) LeafPLC[c] = internalWater.LeafPLC[c];
    }
    if(internalWaterDF.containsElementNamed("StemPLC")) {
      Rcpp::NumericVector StemPLC = internalWaterDF["StemPLC"];
      for(int c = 0;c < numCohorts; c++) StemPLC[c] = internalWater.StemPLC[c];
    }
  }

  //Internal carbon variables
  if(x.containsElementNamed("internalCarbon")) {
    Rcpp::DataFrame internalCarbonDF = Rcpp::as<Rcpp::DataFrame>(x["internalCarbon"]);
    Rcpp::NumericVector sugarLeaf = internalCarbonDF["sugarLeaf"];
    Rcpp::NumericVector starchLeaf = internalCarbonDF["starchLeaf"];
    Rcpp::NumericVector sugarSapwood = internalCarbonDF["sugarSapwood"];
    Rcpp::NumericVector starchSapwood = internalCarbonDF["starchSapwood"];
    for(int c = 0;c < numCohorts; c++) {
      sugarLeaf[c] = internalCarbon.sugarLeaf[c];
      starchLeaf[c] = internalCarbon.starchLeaf[c];
      sugarSapwood[c] = internalCarbon.sugarSapwood[c];
      starchSapwood[c] = internalCarbon.starchSapwood[c];
    }
  }

  //Internal mortality variables
  if(x.containsElementNamed("internalMortality")) {
    Rcpp::DataFrame internalMortalityDF = Rcpp::as<Rcpp::DataFrame>(x["internalMortality"]);
    Rcpp::NumericVector N_dead = internalMortalityDF["N_dead"];
    Rcpp::NumericVector N_starvation = internalMortalityDF["N_starvation"];
    Rcpp::NumericVector N_dessication = internalMortalityDF["N_dessication"];
    Rcpp::NumericVector N_burnt = internalMortalityDF["N_burnt"];
    Rcpp::NumericVector Cover_dead = internalMortalityDF["Cover_dead"];
    Rcpp::NumericVector Cover_starvation = internalMortalityDF["Cover_starvation"];
    Rcpp::NumericVector Cover_dessication = internalMortalityDF["Cover_dessication"];
    Rcpp::NumericVector Cover_burnt = internalMortalityDF["Cover_burnt"];
    for(int c = 0;c < numCohorts; c++) {
      N_dead[c] = internalMortality.N_dead[c];
      N_starvation[c] = internalMortality.N_starvation[c];
      N_dessication[c] = internalMortality.N_dessication[c];
      N_burnt[c] = internalMortality.N_burnt[c];
      Cover_dead[c] = internalMortality.Cover_dead[c];
      Cover_starvation[c] = internalMortality.Cover_starvation[c];
      Cover_dessication[c] = internalMortality.Cover_dessication[c];
      Cover_burnt[c] = internalMortality.Cover_burnt[c];
    }
    if(internalMortalityDF.containsElementNamed("N_resprouting_stumps")) {
      Rcpp::NumericVector N_resprouting_stumps = internalMortalityDF["N_resprouting_stumps"];
      for(int c = 0;c < numCohorts; c++) N_resprouting_stumps[c] = internalMortality.N_resprouting_stumps[c];
    }
    if(internalMortalityDF.containsElementNamed("Cover_resprouting_stumps")) {
      Rcpp::NumericVector Cover_resprouting_stumps = internalMortalityDF["Cover_resprouting_stumps"];
      for(int c = 0;c < numCohorts; c++) Cover_resprouting_stumps[c] = internalMortality.Cover_resprouting_stumps[c];
    }
    if(internalMortalityDF.containsElementNamed("Snag_smallbranches")) {
      Rcpp::NumericVector Snag_smallbranches = internalMortalityDF["Snag_smallbranches"];
      for(int c = 0;c < numCohorts; c++) Snag_smallbranches[c] = internalMortality.Snag_smallbranches[c];
    }
    if(internalMortalityDF.containsElementNamed("Snag_largewood")) {
      Rcpp::NumericVector Snag_largewood = internalMortalityDF["Snag_largewood"];
      for(int c = 0;c < numCohorts; c++) Snag_largewood[c] = internalMortality.Snag_largewood[c];
    }
  }

  //Internal allocation variables
  if(x.containsElementNamed("internalAllocation")) {
    Rcpp::DataFrame internalAllocationDF = Rcpp::as<Rcpp::DataFrame>(x["internalAllocation"]);
    Rcpp::NumericVector allocationTarget = internalAllocationDF["allocationTarget"];
    Rcpp::NumericVector leafAreaTarget = internalAllocationDF["leafAreaTarget"];
    Rcpp::NumericVector sapwoodAreaTarget = internalAllocationDF["sapwoodAreaTarget"];
    Rcpp::NumericVector fineRootBiomassTarget = internalAllocationDF["fineRootBiomassTarget"];
    for(int c = 0;c < numCohorts; c++) {
      allocationTarget[c] = internalAllocation.allocationTarget[c];
      leafAreaTarget[c] = internalAllocation.leafAreaTarget[c];
      sapwoodAreaTarget[c] = internalAllocation.sapwoodAreaTarget[c];
      fineRootBiomassTarget[c] = internalAllocation.fineRootBiomassTarget[c];
    }
    if(internalAllocationDF.containsElementNamed("crownBudPercent")) {
      Rcpp::NumericVector crownBudPercent = internalAllocationDF["crownBudPercent"];
      for(int c = 0;c < numCohorts; c++) crownBudPercent[c] = internalAllocation.crownBudPercent[c];
    }
    if(internalAllocationDF.containsElementNamed("leafAreaPreformed")) {
      Rcpp::NumericVector leafAreaPreformed = internalAllocationDF["leafAreaPreformed"];
      for(int c = 0;c < numCohorts; c++) leafAreaPreformed[c] = internalAllocation.leafAreaPreformed[c];
    }
    if(internalAllocationDF.containsElementNamed("leafOrganogenesisEfficiency")) {
      Rcpp::NumericVector leafOrganogenesisEfficiency = internalAllocationDF["leafOrganogenesisEfficiency"];
      for(int c = 0;c < numCohorts; c++) {
        leafOrganogenesisEfficiency[c] = internalAllocation.leafOrganogenesisEfficiency[c];
      }
    }
    if(internalAllocationDF.containsElementNamed("leafAreaSenescence")) {
      Rcpp::NumericVector leafAreaSenescence = internalAllocationDF["leafAreaSenescence"];
      for(int c = 0;c < numCohorts; c++) {
        leafAreaSenescence[c] = internalAllocation.leafAreaSenescence[c];
      }
    }
  }

  //Internal snag variables
  if(x.containsElementNamed("internalSnags")) {
    Rcpp::DataFrame internalSnagDF = Rcpp::as<Rcpp::DataFrame>(x["internalSnags"]);
    Rcpp::CharacterVector Species = internalSnagDF["Species"];
    Rcpp::NumericVector DBH = internalSnagDF["DBH"];
    Rcpp::NumericVector Height = internalSnagDF["Height"];
    Rcpp::NumericVector DeathAge = internalSnagDF["DeathAge"];
    Rcpp::NumericVector SmallBranches = internalSnagDF["SmallBranches"];
    Rcpp::NumericVector LargeWood = internalSnagDF["LargeWood"];
    for(int c = 0;c < Species.size(); c++) {
      Species[c] = internalSnags.Species[c];
      DBH[c] = internalSnags.DBH[c];
      Height[c] = internalSnags.Height[c];
      DeathAge[c] = internalSnags.DeathAge[c];
      SmallBranches[c] = internalSnags.SmallBranches[c];
      LargeWood[c] = internalSnags.LargeWood[c];
    }
  }

  //Internal litter variables
  if(x.containsElementNamed("internalLitter")) {
    Rcpp::DataFrame internalLitterDF = Rcpp::as<Rcpp::DataFrame>(x["internalLitter"]);
    Rcpp::CharacterVector Species = internalLitterDF["Species"];
    Rcpp::NumericVector Leaves = internalLitterDF["Leaves"];
    Rcpp::NumericVector Twigs = internalLitterDF["Twigs"];
    Rcpp::NumericVector SmallBranches = internalLitterDF["SmallBranches"];
    Rcpp::NumericVector LargeWood = internalLitterDF["LargeWood"];
    Rcpp::NumericVector CoarseRoots = internalLitterDF["CoarseRoots"];
    Rcpp::NumericVector FineRoots = internalLitterDF["FineRoots"];
    for(int c = 0;c < Species.size(); c++) {
      Species[c] = internalLitter.Species[c];
      Leaves[c] = internalLitter.Leaves[c];
      Twigs[c] = internalLitter.Twigs[c];
      SmallBranches[c] = internalLitter.SmallBranches[c];
      LargeWood[c] = internalLitter.LargeWood[c];
      CoarseRoots[c] = internalLitter.CoarseRoots[c];
      FineRoots[c] = internalLitter.FineRoots[c];
    }
  }

  //Internal SOC variables
  if(x.containsElementNamed("internalSOC")) {
    Rcpp::NumericVector internalSOCDF = Rcpp::as<Rcpp::NumericVector>(x["internalSOC"]);
    internalSOCDF["SurfaceMetabolic"] = internalSOC.SurfaceMetabolic;
    internalSOCDF["BelowgroundMetabolic"] = internalSOC.BelowgroundMetabolic;
    internalSOCDF["SurfaceActive"] = internalSOC.SurfaceActive;
    internalSOCDF["BelowgroundActive"] = internalSOC.BelowgroundActive;
    internalSOCDF["SurfaceSlow"] = internalSOC.SurfaceSlow;
    internalSOCDF["BelowgroundSlow"] = internalSOC.BelowgroundSlow;
    internalSOCDF["BelowgroundPassive"] = internalSOC.BelowgroundPassive;
  }

  //Internal FCCS variables
  // Rcpp::Rcout<< "copy internal FCCS\n";
  if(x.containsElementNamed("internalFCCS")) {
    Rcpp::DataFrame fccsDF = Rcpp::as<Rcpp::DataFrame>(x["internalFCCS"]);
    if(fccsDF.nrows()>0) {
      Rcpp::NumericVector w = fccsDF["w"];
      Rcpp::NumericVector cover = fccsDF["cover"];
      Rcpp::NumericVector hbc = fccsDF["hbc"];
      Rcpp::NumericVector htc = fccsDF["htc"];
      Rcpp::NumericVector habc = fccsDF["habc"];
      Rcpp::NumericVector hatc = fccsDF["hatc"];
      Rcpp::NumericVector delta = fccsDF["delta"];
      Rcpp::NumericVector rhob = fccsDF["rhob"];
      Rcpp::NumericVector rhop = fccsDF["rhop"];
      Rcpp::NumericVector PV = fccsDF["PV"];
      Rcpp::NumericVector beta = fccsDF["beta"];
      Rcpp::NumericVector betarel = fccsDF["betarel"];
      Rcpp::NumericVector etabetarel = fccsDF["etabetarel"];
      Rcpp::NumericVector sigma = fccsDF["sigma"];
      Rcpp::NumericVector pDead = fccsDF["pDead"];
      Rcpp::NumericVector FAI = fccsDF["FAI"];
      Rcpp::NumericVector h = fccsDF["h"];
      Rcpp::NumericVector RV = fccsDF["RV"];
      Rcpp::NumericVector MinFMC = fccsDF["MinFMC"];
      Rcpp::NumericVector MaxFMC = fccsDF["MaxFMC"];
      Rcpp::NumericVector ActFMC = fccsDF["ActFMC"];
      for(int c = 0;c < fccsDF.nrows(); c++) {
        w[c] = internalFCCS.w[c];
        cover[c] = internalFCCS.cover[c];
        hbc[c] = internalFCCS.hbc[c];
        htc[c] = internalFCCS.htc[c];
        habc[c] = internalFCCS.habc[c];
        hatc[c] = internalFCCS.hatc[c];
        delta[c] = internalFCCS.delta[c];
        rhob[c] = internalFCCS.rhob[c];
        rhop[c] = internalFCCS.rhop[c];
        PV[c] = internalFCCS.PV[c];
        beta[c] = internalFCCS.beta[c];
        betarel[c] = internalFCCS.betarel[c];
        etabetarel[c] = internalFCCS.etabetarel[c];
        sigma[c] = internalFCCS.sigma[c];
        pDead[c] = internalFCCS.pDead[c];
        FAI[c] = internalFCCS.FAI[c];
        h[c] = internalFCCS.h[c];
        RV[c] = internalFCCS.RV[c];
        MinFMC[c] = internalFCCS.MinFMC[c];
        MaxFMC[c] = internalFCCS.MaxFMC[c];
        ActFMC[c] = internalFCCS.ActFMC[c];
      }
    }
  }
  
  
  // Rcpp::Rcout<< "copy done\n";
}
