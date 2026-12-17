#include "RcppArmadillo.h"
#include "medfate.h"
#include "control_c.h"
#include "soil_c.h"

#ifndef MODELINPUT_C_H
#define MODELINPUT_C_H


struct Cohorts {
  std::vector<int> SpeciesIndex;
  std::vector<std::string> SpeciesName;
  std::vector<std::string> CohortCode;
};
Rcpp::DataFrame copyCohorts_c(const Cohorts& cohorts);

struct Above {
  std::vector<double> N;
  std::vector<double> DBH;
  std::vector<double> DBH_stump; // Stump diameter of resprouting trees (NA otherwise)
  std::vector<double> N_resprouts; // Number of resprout stems per stump (NA otherwise)
  std::vector<double> Cover;
  std::vector<double> H;
  std::vector<double> CR;
  std::vector<double> SA;
  std::vector<double> LAI_live;
  std::vector<double> LAI_expanded;
  std::vector<double> LAI_dead;
  std::vector<double> LAI_nocomp;
  std::vector<double> LAI_mistletoe;
  std::vector<double> Loading;
  std::vector<double> Age;
  std::vector<std::string> ObsID;
};

struct Below {
  std::vector<double> Z50;
  std::vector<double> Z95;
  std::vector<double> Z100;
  std::vector<double> fineRootBiomass;
  std::vector<double> coarseRootSoilVolume;
  std::vector<double> poolProportions;
};

struct BelowLayers {
  arma::mat V;
  arma::mat L;
  arma::mat VGrhizo_kmax;
  arma::mat VCroot_kmax;
  arma::mat Wpool;
  arma::mat RhizoPsi;
  std::vector<arma::mat> RHOP;
};

struct CanopyParams {
  std::vector<double> zlow;
  std::vector<double> zmid;
  std::vector<double> zup;
  std::vector<double> LAIlive;
  std::vector<double> LAIexpanded;
  std::vector<double> LAIdead;
  std::vector<double> LAImistletoe;
  std::vector<double> Tair;
  std::vector<double> Cair;
  std::vector<double> VPair;
};
struct PhenologyParams {
  std::vector<std::string> phenoType;
  std::vector<std::string> senescencePeriod;
  std::vector<std::string> growthPeriod;
  std::vector<std::string> growthDeterminacy;
  std::vector<double> leafDuration;
  std::vector<int> budFormationDays;
  std::vector<double> t0gdd;
  std::vector<double> Tbgdd;
  std::vector<double> Sgdd;
  std::vector<double> Ugdd;
  std::vector<double> Ssen;
  std::vector<double> Phsen;
  std::vector<double> Tbsen;
  std::vector<double> xsen;
  std::vector<double> ysen;
  std::vector<double> Fsen;
  std::vector<double> LeafPLCCrit;
  std::vector<double> BudPLCCrit;
  std::vector<double> LeafTSCrit;
};

struct InterceptionParams {
  std::vector<double> LeafAngle;
  std::vector<double> LeafAngleSD;
  std::vector<double> Beta_p;
  std::vector<double> Beta_q;
  std::vector<double> ClumpingIndex;
  std::vector<double> kPAR;
  std::vector<double> kSWR;
  std::vector<double> alphaSWR;
  std::vector<double> gammaSWR;
  std::vector<double> alphaLWR;
  std::vector<double> g;
};
struct AnatomyParams {
  std::vector<double> Hmax;
  std::vector<double> Hmed;
  std::vector<double> Al2As;
  std::vector<double> Ar2Al;
  std::vector<double> SLA;
  std::vector<double> LeafWidth;
  std::vector<double> LeafDensity;
  std::vector<double> WoodDensity;
  std::vector<double> FineRootDensity;
  std::vector<double> conduit2sapwood;
  std::vector<double> SRL;
  std::vector<double> RLD;
  std::vector<double> r635;
};
struct WaterStorageParams {
  std::vector<double> maxFMC;
  std::vector<double> maxMCleaf;
  std::vector<double> maxMCstem;
  std::vector<double> LeafPI0;
  std::vector<double> LeafEPS;
  std::vector<double> LeafAF;
  std::vector<double> Vleaf;
  std::vector<double> StemPI0;
  std::vector<double> StemEPS;
  std::vector<double> StemAF;
  std::vector<double> Vsapwood;  
};

/**
 * Transpiration parameters structure, including Granier, Sperry and Sureau parameters
 */
struct TranspirationParams {
  std::vector<double> Tmax_LAI;
  std::vector<double> Tmax_LAIsq;
  std::vector<double> Psi_Extract;
  std::vector<double> Exp_Extract;
  std::vector<double> Gswmin;
  std::vector<double> Gswmax;
  std::vector<double> Gsw_Toptim_Jarvis;
  std::vector<double> Gsw_Tsens_Jarvis;
  std::vector<double> Gsw_AC_slope_Baldocchi;
  std::vector<double> Gsw_P50_Baldocchi;
  std::vector<double> Gsw_slope_Baldocchi;
  std::vector<double> WUE;
  std::vector<double> WUE_par;
  std::vector<double> WUE_co2;
  std::vector<double> WUE_vpd;
  std::vector<double> Vmax298;
  std::vector<double> Jmax298;
  std::vector<double> Kmax_stemxylem;
  std::vector<double> Kmax_rootxylem;
  std::vector<double> VCleaf_kmax;
  std::vector<double> VCleaf_slope;
  std::vector<double> VCleaf_P50;
  std::vector<double> VCleaf_c;
  std::vector<double> VCleaf_d;
  std::vector<double> VCleafapo_kmax;
  std::vector<double> VCleafapo_slope;
  std::vector<double> VCleafapo_P50;
  std::vector<double> VCleafapo_c;
  std::vector<double> VCleafapo_d;
  std::vector<double> kleaf_symp;
  std::vector<double> VCstem_kmax;
  std::vector<double> VCstem_slope;
  std::vector<double> VCstem_P50;
  std::vector<double> VCstem_c;
  std::vector<double> VCstem_d;
  std::vector<double> kstem_xylem;
  std::vector<double> kstem_symp;
  std::vector<double> VCroot_kmax;
  std::vector<double> VCroot_slope;
  std::vector<double> VCroot_P50;
  std::vector<double> VCroot_c;
  std::vector<double> VCroot_d;
  std::vector<double> VGrhizo_kmax;
  std::vector<double> Plant_kmax;
  std::vector<double> FR_leaf;
  std::vector<double> FR_stem;
  std::vector<double> FR_root;
  
};

struct GrowthParams {
  std::vector<double> RERleaf;
  std::vector<double> RERsapwood;
  std::vector<double> RERfineroot;
  std::vector<double> CCleaf;
  std::vector<double> CCsapwood;
  std::vector<double> CCfineroot;
  std::vector<double> RGRleafmax;
  std::vector<double> RGRsapwoodmax;
  std::vector<double> RGRcambiummax;
  std::vector<double> RGRfinerootmax;
  std::vector<double> RGRbud;
  std::vector<double> SRsapwood;
  std::vector<double> SRfineroot;
  std::vector<double> RSSG;
  std::vector<double> fHDmin;
  std::vector<double> fHDmax;
  std::vector<double> WoodC;
};

struct MortalityRegenerationParams {
  std::vector<double> MortalityBaselineRate;
  std::vector<double> SurvivalModelStep;
  std::vector<double> SurvivalB0;
  std::vector<double> SurvivalB1;
  std::vector<double> RecrTreeDensity;
  std::vector<double> RecrTreeDBH;
  std::vector<double> IngrowthTreeDensity;
  std::vector<double> IngrowthTreeDBH;
  std::vector<double> RespDist;
  std::vector<double> RespFire;
};

struct AllometryParams {
  std::vector<double> Afbt;
  std::vector<double> Bfbt;
  std::vector<double> Cfbt;
  std::vector<double> Aash;
  std::vector<double> Bash;
  std::vector<double> Absh;
  std::vector<double> Bbsh;
  std::vector<double> BTsh;
  std::vector<double> Acr;
  std::vector<double> B1cr;
  std::vector<double> B2cr;
  std::vector<double> B3cr;
  std::vector<double> C1cr;
  std::vector<double> C2cr;
  std::vector<double> Acw;
  std::vector<double> Bcw;
  std::vector<double> Abt;
  std::vector<double> Bbt;  
};

struct LitterDecompositionParams {
  std::vector<std::string> Species;
  std::vector<double> LeafLignin;
  std::vector<double> WoodLignin;
  std::vector<double> FineRootLignin;
  std::vector<double> Nleaf;
  std::vector<double> Nsapwood;
  std::vector<double> Nfineroot;  
};


struct InternalPhenology {
  std::vector<double> gdd;
  std::vector<double> sen;
  std::vector<bool> budFormation;
  std::vector<int> leafOrganogenesisDuration;
  std::vector<bool> leafUnfolding;
  std::vector<bool> leafSenescence;
  std::vector<bool> budDormancy;
  std::vector<double> phi;
  std::vector<double> phiPrev;
};

struct InternalWater {
  std::vector<double> Einst;
  std::vector<double> Emist;
  std::vector<double> Elim;
  std::vector<double> Emin_L;
  std::vector<double> Emin_S;
  std::vector<double> PlantPsi;
  std::vector<double> RootCrownPsi;
  std::vector<double> LeafPsi;
  std::vector<double> StemPsi;
  std::vector<double> LeafSympPsi;
  std::vector<double> StemSympPsi;
  std::vector<double> LeafPLC;
  std::vector<double> StemPLC;
};

struct InternalCarbon {
  std::vector<double> sugarLeaf;
  std::vector<double> starchLeaf;
  std::vector<double> sugarSapwood;
  std::vector<double> starchSapwood;
};

struct InternalMortality {
  std::vector<double> N_dead;
  std::vector<double> N_starvation;
  std::vector<double> N_dessication;
  std::vector<double> N_burnt;
  std::vector<double> N_resprouting_stumps;
  std::vector<double> Cover_dead;
  std::vector<double> Cover_starvation;
  std::vector<double> Cover_dessication;
  std::vector<double> Cover_burnt;
  std::vector<double> Cover_resprouting_stumps;
  std::vector<double> Snag_smallbranches;
  std::vector<double> Snag_largewood;
};



struct InternalAllocation {
  std::vector<double> allocationTarget;
  std::vector<double> leafAreaTarget;
  std::vector<double> leafOrganogenesisEfficiency;
  std::vector<double> leafAreaPreformed;
  std::vector<double> leafAreaSenescence;
  std::vector<double> sapwoodAreaTarget;
  std::vector<double> fineRootBiomassTarget;
  std::vector<double> crownBudPercent;
  std::vector<double> resproutingVigour;
};

struct InternalSnags {
  std::vector<std::string> Species;
  std::vector<double> DBH;
  std::vector<double> Height;
  std::vector<double> DeathAge;
  std::vector<double> SmallBranches;
  std::vector<double> LargeWood;
};

struct InternalLitter {
  std::vector<std::string> Species;
  std::vector<double> Leaves;
  std::vector<double> Twigs;
  std::vector<double> SmallBranches;
  std::vector<double> LargeWood;
  std::vector<double> CoarseRoots;
  std::vector<double> FineRoots;
};

struct InternalSOC {
  double SurfaceMetabolic;
  double BelowgroundMetabolic;
  double SurfaceActive;
  double BelowgroundActive;
  double SurfaceSlow;
  double BelowgroundSlow;
  double BelowgroundPassive;
};

struct InternalLAIDistribution{
  std::vector<double> PrevLAIexpanded;
  std::vector<double> PrevLAIdead;
  std::vector<double> PrevLAImistletoe;
  std::vector<double> PARcohort;
  arma::mat live;
  arma::mat expanded;
  arma::mat dead;
  arma::mat mistletoe;
};

struct InternalFCCS {
  std::vector<double> w;
  std::vector<double> cover;
  std::vector<double> hbc;
  std::vector<double> htc;
  std::vector<double> habc;
  std::vector<double> hatc;
  std::vector<double> delta;
  std::vector<double> rhob;
  std::vector<double> rhop;
  std::vector<double> PV;
  std::vector<double> beta;
  std::vector<double> betarel;
  std::vector<double> etabetarel;
  std::vector<double> sigma;
  std::vector<double> pDead;
  std::vector<double> FAI;
  std::vector<double> h;
  std::vector<double> RV;
  std::vector<double> MinFMC;
  std::vector<double> MaxFMC;
  std::vector<double> ActFMC;
};

class NonSoilWaterBalanceModelInput : public AbstractModelInput {
public:
  std::string land_cover_type;
  double snowpack;
  
  NonSoilWaterBalanceModelInput(Rcpp::List x);
  void copyStateToList(Rcpp::List x);
  std::string getInputClass() {return(input_class);}
};

class WaterBalanceModelInput : public AbstractModelInput {
public:
  ControlParameters control;
  Soil soil;
  double snowpack;

  WaterBalanceModelInput(Rcpp::List x);
  void copyStateToList(Rcpp::List x);
  std::string getInputClass() {return(input_class);}
  virtual ~WaterBalanceModelInput() = default;
  
};

class AgricultureModelInput : public WaterBalanceModelInput {
public:
  double crop_factor;
  
  AgricultureModelInput(Rcpp::List x);
  void copyStateToList(Rcpp::List x);
};

/**
 * Internal C++ representation of the model input data structure
 */
class ModelInput : public WaterBalanceModelInput {
  public:
    
    CanopyParams canopy;
    double herbLAI;
    double herbLAImax;

    Cohorts cohorts;
    Above above;
    Below below;
    BelowLayers belowLayers;
    
    //Parameters
    PhenologyParams paramsPhenology;
    AnatomyParams paramsAnatomy;
    InterceptionParams paramsInterception;
    TranspirationParams paramsTranspiration;
    WaterStorageParams paramsWaterStorage;
    GrowthParams paramsGrowth;
    MortalityRegenerationParams paramsMortalityRegeneration;
    AllometryParams paramsAllometries;
    LitterDecompositionParams paramsLitterDecomposition;
    
    //Internal state variables
    InternalPhenology internalPhenology;
    InternalWater internalWater;
    InternalCarbon internalCarbon;
    InternalMortality internalMortality;
    InternalAllocation internalAllocation;
    InternalSnags internalSnags;
    InternalLitter internalLitter;
    InternalSOC internalSOC;
    InternalLAIDistribution internalLAIDistribution;
    InternalFCCS internalFCCS;
    
    
    ModelInput(Rcpp::List x);
    void copyStateToList(Rcpp::List x);
};

#endif
