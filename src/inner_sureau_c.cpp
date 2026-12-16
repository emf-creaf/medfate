#define STRICT_R_HEADERS
#include <RcppArmadillo.h>
#include <cmath>
#include "medfate.h"
#include "inner_sureau_c.h"
#include "biophysicsutils_c.h"
#include "meteoland/utils_c.hpp"
#include "photosynthesis_c.h"
#include "hydraulics_c.h"
#include "modelInput_c.h"
#include "soil_c.h"
#include "tissuemoisture_c.h"
#include "transpiration_advanced_c.h"


double PLC_derivative_c(double plc, double slope) {
  return(-1.0*slope/25.0 * plc/100 * (1.0 - plc/100));
}
double PLC_c(double Pmin, double slope, double P50){
  return (100.0 / (1.0 + exp(slope / 25.0 * (Pmin - P50))));
}
double invPLC_c(double plc, double slope, double P50){
  return(P50 + log((100.0/plc)-1.0)*(25.0/slope));
}

double RWC_c(double PiFT, double Esymp, double Pmin) {
  double A = std::max((-1.0 * (Pmin + PiFT - Esymp) - sqrt(pow(Pmin + PiFT - Esymp, 2.0) + 4.0 * (Pmin * Esymp))) / (2.0 * Esymp), 1.0 - PiFT / Pmin);
  return(A);
}

double Emin_c(double gmin, double gBL, double gCrown, 
            double VPD, double airPressure) {
  double gmintot = 1.0/(1.0/gmin+ 1.0/gBL + 1.0/gCrown);
  return(gmintot * VPD /airPressure); 
}
double Turgor_c(double PiFT, double Esymp, double Rstemp) {
  return(-1.0*PiFT - Esymp * Rstemp);
}


// # Update plant conductances
void update_conductances_c(SureauNetwork &network) {
  
  double* k_RCApoInit = network.params.k_RCApoInit;
  double k_CSApoInit = network.params.k_CSApoInit;
  double k_SLApoInit = network.params.k_SLApoInit;
  double k_LSym = network.k_LSym;
  double plc_leaf = network.PLC_Leaf;
  double plc_stem = network.PLC_Stem;
  
  double*  k_RSApo = network.k_RSApo;
  double*  k_SoilToStem = network.k_SoilToStem;
  double*  k_Soil = network.k_Soil;
  double*  k_RCApo = new double[network.params.npools];
  
  double k_SLApo = k_SLApoInit * (1.0 - (plc_leaf/100.0)); //Conductance from stem apo to leaf apo
  network.k_SLApo  = k_SLApo;
  double k_CSApo = k_CSApoInit * (1.0 - (plc_stem/100.0)); //conductance from root crown to stem apo
  network.k_CSApo = k_CSApo;
  double sum_k_RCApo = 0.0;
  //# calculate k_SoilToStem and k_RSApo with cavitation
  for(int i = 0;i<network.params.npools;i++) {
    k_RCApo[i] = k_RCApoInit[i] * (1.0 - (plc_stem/100.0)); // conductance from root surface to root crown
    k_RSApo[i] = 1.0/((1.0/k_RCApo[i]) + (1.0/k_CSApo)); // conductance from root surface to stem
    //# Root from root length
    k_SoilToStem[i] = 1.0/((1.0/k_Soil[i]) + (1.0/k_RSApo[i])); // # conductance from soil to stem
    sum_k_RCApo += k_RCApo[i];
  }
  delete[] k_RCApo;
  
  // Compute k_plant (from root to leaf) for diagnostic only
  // Rcout << " PLCstem "<< ((double) network["PLC_Stem"]) << " PLCleaf "<< ((double) network["PLC_Leaf"]) << " "<< sum(k_RSApo) << " Leaf " << k_SLApoInit << "/"<<k_SLApo << " " << k_LSym<<"\n";
  network.k_Plant =  1.0/ (1.0 /sum_k_RCApo + 1.0/k_CSApo + 1.0/k_SLApo + 1.0/k_LSym);
}

// # update symplasmic plant capacitances for Trunk and leaves
void update_capacitances_c(SureauNetwork &network) {
  SureauParams params = network.params;
  double dbxmin = 1.0e-100; //# NM minimal double to avoid-INF
  
  double LAI = network.LAI;
  double Psi_SSym = network.Psi_SSym;
  double Psi_LSym = network.Psi_LSym;
  double Q_LSym_sat_mmol_perLeafArea = network.Q_LSym_sat_mmol_perLeafArea;
  // double Q_SSym_sat_mmol_perLeafArea = network["Q_SSym_sat_mmol_perLeafArea"]; //not used
  
  double epsilonSym_Leaf = params.epsilonSym_Leaf;
  double PiFullTurgor_Leaf = params.PiFullTurgor_Leaf;
  double epsilonSym_Stem = params.epsilonSym_Stem;
  double PiFullTurgor_Stem = params.PiFullTurgor_Stem;
  double PsiTLP_Leaf = turgorLossPoint_c(PiFullTurgor_Leaf, epsilonSym_Leaf);
  double PsiTLP_Stem = turgorLossPoint_c(PiFullTurgor_Stem, epsilonSym_Stem);
  
  //#----Compute the relative water content of the symplasm----
  double RWC_LSym = 1.0 - RWC_c(PiFullTurgor_Leaf, epsilonSym_Leaf, Psi_LSym - dbxmin);
  //#----Compute the derivative of the relative water content of the symplasm----
  double RWC_LSym_prime;
  if(Psi_LSym > PsiTLP_Leaf) { //# FP derivative of -Pi0- Eps(1-RWC)+Pi0/RWC
    RWC_LSym_prime = RWC_LSym / (-1.0*PiFullTurgor_Leaf - Psi_LSym - epsilonSym_Leaf + 2.0 * epsilonSym_Leaf * RWC_LSym);
  } else {
    RWC_LSym_prime = -1.0*PiFullTurgor_Leaf / pow(Psi_LSym, 2.0);// # FP derivative of Pi0/Psi
  }
  //# Compute the leaf capacitance (mmol/MPa/m2_sol)
  if (LAI==0.0){
    network.C_LSym = 0.0;
  } else {
    network.C_LSym = Q_LSym_sat_mmol_perLeafArea * RWC_LSym_prime;
  } //# changed 25/10/2021 by NM
  
  
  //#----Stem symplasmic canopy water content----
  double RWC_SSym = 1.0 - RWC_c(PiFullTurgor_Stem, epsilonSym_Stem, Psi_SSym - dbxmin);
  
  //#----Compute the derivative of the relative water content of the symplasm----
  double RWC_SSym_prime;
  if (Psi_SSym > PsiTLP_Stem) {
    RWC_SSym_prime = RWC_SSym / (-1.0* PiFullTurgor_Stem - Psi_SSym - epsilonSym_Stem + 2.0 * epsilonSym_Stem * RWC_SSym);
  } else {
    RWC_SSym_prime = -1.0* PiFullTurgor_Stem / pow(Psi_SSym, 2.0);
  }
  //# Compute the capacitance (mmol/MPa/m2_leaf)
  network.C_SSym = Q_LSym_sat_mmol_perLeafArea * RWC_SSym_prime; // #  changed 25/10/2021 by NM. --> Stem capacitance per leaf area can only decrease with LAI (cannot increase when LAI<1 )
  // Rcout << "update "<< Psi_SSym <<  " " << Q_LSym_sat_mmol_perLeafArea << " " << RWC_SSym_prime << " C_SSym: " << network.C_SSym<<"\n";
  // MIQUEL - we could use instead: network["C_SSym"] = Q_SSym_sat_mmol_perLeafArea * RWC_SSym_prime; 
  network.C_SApo = params.C_SApoInit; //MIQUEL: Why are these not scaled?
  network.C_LApo = params.C_LApoInit;
}


//# stomatal conductance calculation with Jarvis type formulations
double gsJarvis_c(SureauParams &params, double PAR, double Temp, int option){
  double JarvisPAR = params.JarvisPAR;
  double gsMax = params.gsMax;
  double gsNight = params.gsNight;
  double Tgs_optim = params.Tgs_optim;
  double Tgs_sens = params.Tgs_sens;
  double gsMax2, gsNight2;
  if (option == 1) { //# temperature effect on gs
    double tempEff = 1.0/(1.0 + pow((Temp - Tgs_optim)/Tgs_sens, 2.0));
    gsMax2    = std::max(0.0, gsMax * tempEff);
    gsNight2  = std::max(0.0, gsNight * tempEff);
  } else {
    gsMax2    = std::max(0.0, gsMax);
    gsNight2  = std::max(0.0, gsNight);
  }
  double Q = irradianceToPhotonFlux_c(PAR, defaultLambda); //From W m-2 to micromol s-1 m-2
  double gs_bound = gsNight2 + (gsMax2 - gsNight2) * (1.0 - exp(-1.0*JarvisPAR*Q));
  return(gs_bound);
}


void semi_implicit_integration_inner_c(SureauNetwork& network,
                                       double dt, 
                                       const SureauOpt& opt, 
                                       const std::string& stemCavitationRecovery, 
                                       const std::string& leafCavitationRecovery) {
  
  const SureauParams& params = network.params;
  double* PsiSoil = network.PsiSoil;
  
  // Step 1. Initializing current time step according to computation options (FP)
  double dbxmin = 1.0e-100; // FP minimal double to avoid 0/0
  double Psi_LApo_n = network.Psi_LApo;
  double Psi_SApo_n = network.Psi_SApo;
  double Psi_LSym_n = network.Psi_LSym;
  double Psi_SSym_n = network.Psi_SSym;
  double Psi_LApo_cav = network.Psi_LApo_cav;
  double Psi_SApo_cav = network.Psi_SApo_cav;
  
  //Conductances
  double K_SL = network.k_SLApo;
  double k_SSym = network.k_SSym;
  double k_LSym = network.k_LSym;
  double c_LSym = network.C_LSym;
  double c_SSym = network.C_SSym;
  double c_LApo = network.C_LApo;
  double c_SApo = network.C_SApo;
  double PLC_Leaf = network.PLC_Leaf;
  double PLC_Stem = network.PLC_Stem;
  double Q_LApo_sat_mmol_perLeafArea = network.Q_LApo_sat_mmol_perLeafArea;
  double Q_SApo_sat_mmol_perLeafArea = network.Q_SApo_sat_mmol_perLeafArea;
  

  //Apply modifiers
  double K_LSym = opt.Lsym * k_LSym;   
  double K_SSym = opt.Ssym * k_SSym;   
  double C_LSym = opt.Lsym * c_LSym;   
  double C_SSym = opt.Ssym * c_SSym;   
  double C_LApo = opt.CLapo * c_LApo; 
  double C_SApo = opt.CTapo * c_SApo; 
  
  double E_nph = network.Elim; // Leaf stomatal transpiration
  double Emin_L_nph = network.Emin_L; //Leaf cuticular transpiration
  double Emin_S_nph = network.Emin_S; //Stem cuticular transpiration
  // //Mistletoe transpiration (adds to stem cuticular transpiration)
  // //expressed in leaf area units of the cohort
  // double Emist = network.Emist * (network.LAImistletoe/network.LAI); 
  
  
  
  
  double VCleafapo_slope = params.VCleafapo_slope;
  double VCleafapo_P50 = params.VCleafapo_P50;
  double VCstem_slope = params.VCstem_slope;
  double VCstem_P50 = params.VCstem_P50;
  
  //Compute K_L_Cav et K_S_Cav
  double PLC_prime_L = PLC_derivative_c(PLC_Leaf, VCleafapo_slope);
  double K_L_Cav = -1.0 * opt.Lcav * Q_LApo_sat_mmol_perLeafArea * PLC_prime_L / dt;  // avec WBveg$Q_LSym_sat en l/m2 sol # changed by NM (25/10/2021)
  double PLC_prime_S = PLC_derivative_c(PLC_Stem, VCstem_slope);
  double K_S_Cav = -1.0 * opt.Scav * Q_SApo_sat_mmol_perLeafArea * PLC_prime_S / dt;  // opt$Scav * WBveg$K_S_Cav #FP corrected a bug sign herehanged by NM (25/10/2021)
  // Rcout<< "0 "<< PLC_prime_L << " "<<K_L_Cav<<" "<<PLC_prime_S<< " "<< K_S_Cav<<"\n";
  
  // Step 2. While loop in order to decide if cavitation or not :
  //  In order to account for the cavitation that occurs only when potentials go below their lowest value "cav" (formerly called "mem" in an earlier version)
  // the following computations are done trying sequentially the resolutions of LApo and TApo eventually activating
  // the appropriate cavitation events when needed (starting assuming no cavit at all...)
  // in case of computational problem, the last case assume no cavitation flux
  bool LcavitWellComputed = false; //initialized to false
  bool ScavitWellComputed = false;
  
  std::vector<double> delta_L_cavs, delta_S_cavs;
  if ((opt.Lcav==0.0) && (opt.Scav==0.0)) { // no cavitation flux computed
    delta_L_cavs = {0.0};
    delta_S_cavs = {0.0};
  } else if ((opt.Lcav==0.0) && (opt.Scav==1.0)) {// Scav only
    delta_L_cavs= {0.0,0.0,0.0};
    delta_S_cavs= {0.0,1.0,0.0};
  } else if ((opt.Lcav==1.0) && (opt.Scav==0.0)) {// Lcav only
    delta_L_cavs= {0.0,1.0,0.0};
    delta_S_cavs={0.0,0.0,0.0};
  } else { //#Lcav=1 and Scav=1
    delta_L_cavs= {0.0,1.0,0.0,1.0,0.0}; // the fifth case is here in case no solution with others...
    delta_S_cavs= {0.0,0.0,1.0,1.0,0.0};
  }
  
  double k_CSApo = network.k_CSApo;
  double* k_SoilToStem = network.k_SoilToStem;
  
  double alpha, Psi_td, Psi_LApo_np1, Psi_SApo_np1, Psi_LSym_np1, Psi_SSym_np1;
  double psirefL, psirefS;
  
  double Psi_RCApo_np1 = 0.0;
  int nwhilecomp = 0; // # count the number of step in while loop (if more than 4 no solution and warning)
  while (((!LcavitWellComputed)||(!ScavitWellComputed)) && (nwhilecomp< ((int) delta_L_cavs.size()))) {
    double delta_L_cav = delta_L_cavs[nwhilecomp];
    double delta_S_cav = delta_S_cavs[nwhilecomp];
    
    //# 2.1 LApo
    alpha = exp(-1.0*(K_SL+K_LSym+delta_L_cav*K_L_Cav)/C_LApo*dt);
    Psi_td = (K_SL*Psi_SApo_n + K_LSym*Psi_LSym_n + delta_L_cav*K_L_Cav*Psi_LApo_cav)/(K_SL + K_LSym+delta_L_cav*K_L_Cav + dbxmin);// # dbxmin to avoid 0/0
    Psi_LApo_np1 = alpha * Psi_LApo_n + (1.0 - alpha) * Psi_td;
    
    //# 2.2. SApo
    double k_sum = 0.0, kpsi_sum = 0.0;
    for(int l=0;l<params.npools;l++) {
      k_sum +=k_SoilToStem[l];
      kpsi_sum += (k_SoilToStem[l] * PsiSoil[l]);
    }
    alpha = exp(-1.0*(K_SL+K_SSym + k_sum +delta_S_cav*K_S_Cav)/C_SApo*dt);
    Psi_td = (K_SL*Psi_LApo_n + K_SSym*Psi_SSym_n + kpsi_sum + delta_S_cav*K_S_Cav*Psi_SApo_cav)/(K_SL + K_SSym + k_sum + delta_S_cav*K_S_Cav + dbxmin);// # dbxmin to avoid 0/0
    Psi_SApo_np1 = alpha * Psi_SApo_n + (1.0 - alpha) * Psi_td;
    
    //Update Psi_RCApo from flow and conductance
    double fluxSoilToStem_mmolm2s = 0.0;
    for(int cl=0;cl<params.npools;cl++) fluxSoilToStem_mmolm2s += k_SoilToStem[cl]*(PsiSoil[cl] - Psi_SApo_np1);
    Psi_RCApo_np1 = Psi_SApo_np1 + fluxSoilToStem_mmolm2s/k_CSApo;
    
    // Rcout<< kpsi_sum<<" "<< k_sum << " " << alpha << " " << Psi_td << "\n";
    //# 2.3 Compute Psi_SApo_np1 (Explicit approach only)
    //# 2.4 check if cavitation is well computed according to delta_cav, np1 and "cav"
    LcavitWellComputed = (delta_L_cav==(Psi_LApo_np1 < Psi_LApo_cav)) || (opt.Lcav==0.0);
    ScavitWellComputed = (delta_S_cav==(Psi_SApo_np1 < Psi_SApo_cav)) || (opt.Scav==0.0);
    
    nwhilecomp = nwhilecomp + 1;
    
    // Rcout<< nwhilecomp << " "<< Psi_LApo_np1 << " "<<Psi_LApo_cav<<" "<<Psi_SApo_np1<< " "<< Psi_SApo_cav<<"\n";
    
    if ((delta_L_cavs.size() > 1) && (nwhilecomp== ((int) delta_L_cavs.size()))) { //# we tried the normal cases and the computation is still not ok so we have done a last one desactivating cavitation water source (delta_cav=0)
      //TO DO: HANDLE IN ITS CALL
      // Rcerr << "water flux due to Cavitation ignored with time step, no solution from the implicit solver="<<dt<<"\n";
    }
  } //# end of the while loop with check on cavitation options
  
  network.Diag_nwhile_cavit = nwhilecomp;  // # Diagnostic step to track cavit event and eventual errors (corresponding to nwhilecomp==5)
  
  //# Step 3. Compute Psi_Symp_np1 (L and S)
  alpha = exp(-1.0*K_LSym/C_LSym*dt);
  Psi_td = (K_LSym*Psi_LApo_n - (E_nph + Emin_L_nph))/(K_LSym + dbxmin);// # dbxmin to avoid 0/0
  Psi_LSym_np1 = alpha * Psi_LSym_n +(1.0 - alpha) * Psi_td;
  alpha = exp(-1.0*K_SSym/C_SSym*dt);
  Psi_td = (K_SSym*Psi_SApo_n - Emin_S_nph)/(K_SSym + dbxmin); // # dbxmin to avoid 0/0
  Psi_SSym_np1 = alpha * Psi_SSym_n +(1.0 - alpha) * Psi_td;
  // Rcout<< "integr. "<< Psi_td << " C_SSym:"<< C_SSym<< "  K_SSym: "<< K_SSym<<" alpha: "<<alpha << " "<< Psi_SSym_np1<<"\n";
  
  //#Step 4 : set computed values in network and update Psi_cav, PLC and Psi_AllSoil
  network.Psi_LApo = std::min(-0.00001, Psi_LApo_np1);
  network.Psi_SApo = std::min(-0.00001,Psi_SApo_np1);
  network.Psi_RCApo = std::min(-0.00001,Psi_RCApo_np1);
  network.Psi_LSym = std::min(-0.00001,Psi_LSym_np1);
  network.Psi_SSym = std::min(-0.00001,Psi_SSym_np1);
  
  //# Cavitation
  psirefL = network.Psi_LApo;  //# the reference is at current time step for other modes  (implicit, explicit)
  psirefS = network.Psi_SApo;  //# The reference is at current time step for other modes (implicit, explicit)
  if(stemCavitationRecovery!="total") {
    if (psirefS < Psi_SApo_cav) {
      network.Psi_SApo_cav = psirefS;
      network.PLC_Stem = PLC_c(psirefS, VCstem_slope, VCstem_P50);
    }
  } else { //Immediate refilling
    network.Psi_SApo_cav = psirefS;
    network.PLC_Stem = PLC_c(psirefS, VCstem_slope, VCstem_P50);
  }
  if(leafCavitationRecovery!="total") {
    if(psirefL < Psi_LApo_cav) {
      network.Psi_LApo_cav = psirefL;
      network.PLC_Leaf = PLC_c(psirefL, VCleafapo_slope, VCleafapo_P50);
    }
  } else { //Immediate refilling
    network.Psi_LApo_cav = psirefL;
    network.PLC_Leaf = PLC_c(psirefL, VCleafapo_slope, VCleafapo_P50);
  }
}


//Function to clone SureauParams object
void copyParams_c(SureauParams& params, SureauParams& sinkParams) {
  sinkParams.npools = params.npools;
  sinkParams.TPhase_gmin = params.TPhase_gmin;
  sinkParams.Q10_1_gmin = params.Q10_1_gmin;
  sinkParams.Q10_2_gmin = params.Q10_2_gmin;
  sinkParams.Gsw_AC_slope = params.Gsw_AC_slope;
  sinkParams.fTRBToLeaf = params.fTRBToLeaf;
  sinkParams.C_SApoInit = params.C_SApoInit;
  sinkParams.C_LApoInit = params.C_LApoInit;
  sinkParams.k_SLApoInit = params.k_SLApoInit;
  sinkParams.k_CSApoInit = params.k_CSApoInit;
  
  for(int i=0;i<params.npools;i++) {
    sinkParams.k_RCApoInit[i] = params.k_RCApoInit[i];
    sinkParams.VGrhizo_kmax[i] = params.VGrhizo_kmax[i];
  }
  
  sinkParams.slope_gs = params.slope_gs;
  sinkParams.P50_gs = params.P50_gs;
  sinkParams.Tgs_optim = params.Tgs_optim;
  sinkParams.Tgs_sens = params.Tgs_sens;
  sinkParams.JarvisPAR = params.JarvisPAR;
  
  sinkParams.gmin20 = params.gmin20;
  sinkParams.gsMax = params.gsMax;
  sinkParams.gmin_S = params.gmin_S;
  sinkParams.gsNight = params.gsNight;
  
  sinkParams.VCleafapo_P50 = params.VCleafapo_P50; 
  sinkParams.VCleafapo_slope = params.VCleafapo_slope; 
  sinkParams.VCstem_P50 = params.VCstem_P50; 
  sinkParams.VCstem_slope = params.VCstem_slope; 
  sinkParams.VCroot_P50 = params.VCroot_P50; 
  sinkParams.VCroot_slope = params.VCroot_slope; 
  sinkParams.PiFullTurgor_Leaf = params.PiFullTurgor_Leaf; 
  sinkParams.epsilonSym_Leaf = params.epsilonSym_Leaf;
  sinkParams.PiFullTurgor_Stem = params.PiFullTurgor_Stem; 
  sinkParams.epsilonSym_Stem = params.epsilonSym_Stem;
}

//Function to copy SureauNetwork object
void copyNetwork_c(SureauNetwork& network, SureauNetwork& sinkNetwork) {
  copyParams_c(network.params, sinkNetwork.params);
  sinkNetwork.LAI = network.LAI;
  sinkNetwork.Psi_LApo = network.Psi_LApo;
  sinkNetwork.Psi_LSym = network.Psi_LSym;
  sinkNetwork.Psi_RCApo = network.Psi_RCApo;
  sinkNetwork.Psi_SApo = network.Psi_SApo;
  sinkNetwork.Psi_SSym = network.Psi_SSym;
  sinkNetwork.Psi_SApo_cav = network.Psi_SApo_cav;
  sinkNetwork.Psi_LApo_cav = network.Psi_LApo_cav;
  sinkNetwork.PLC_Stem = network.PLC_Stem;
  sinkNetwork.PLC_Leaf = network.PLC_Leaf;                   
  sinkNetwork.C_SApo = network.C_SApo;
  sinkNetwork.C_LApo = network.C_LApo;
  sinkNetwork.C_SSym = network.C_SSym;
  sinkNetwork.C_LSym = network.C_LSym;
  sinkNetwork.k_SLApo = network.k_SLApo;                     
  sinkNetwork.k_CSApo = network.k_CSApo;
  sinkNetwork.k_SSym = network.k_SSym;
  sinkNetwork.k_LSym = network.k_LSym;
  for(int i=0;i<network.params.npools;i++) {
    sinkNetwork.k_RSApo[i] = network.k_RSApo[i];
    sinkNetwork.k_SoilToStem[i] = network.k_SoilToStem[i];
    sinkNetwork.k_Soil[i] = network.k_Soil[i];
    sinkNetwork.PsiSoil[i] = network.PsiSoil[i];
  }
  
  sinkNetwork.k_Plant = network.k_Plant;
  
  //Water content (mmol m-2)
  sinkNetwork.Q_SApo_sat_mmol_perLeafArea = network.Q_SApo_sat_mmol_perLeafArea;
  sinkNetwork.Q_LApo_sat_mmol_perLeafArea = network.Q_LApo_sat_mmol_perLeafArea;
  sinkNetwork.Q_SSym_sat_mmol_perLeafArea = network.Q_SSym_sat_mmol_perLeafArea;
  sinkNetwork.Q_LSym_sat_mmol_perLeafArea = network.Q_LSym_sat_mmol_perLeafArea;
  
  sinkNetwork.Einst = network.Einst;
  sinkNetwork.Einst_SL = network.Einst_SL;
  sinkNetwork.Einst_SH = network.Einst_SH;
  sinkNetwork.Elim = network.Elim;
  sinkNetwork.Elim_SL = network.Elim_SL;
  sinkNetwork.Elim_SH = network.Elim_SH;
  sinkNetwork.Emin_L = network.Emin_L;
  sinkNetwork.Emin_L_SL = network.Emin_L_SL;
  sinkNetwork.Emin_L_SH = network.Emin_L_SH;
  sinkNetwork.Emin_S = network.Emin_S;
  sinkNetwork.Emist = network.Emist;
  sinkNetwork.Diag_nwhile_cavit = network.Diag_nwhile_cavit;
  sinkNetwork.Diag_deltaRegulMax = network.Diag_deltaRegulMax;
  sinkNetwork.Diag_deltaPLCMax = network.Diag_deltaPLCMax;
  sinkNetwork.Diag_timeStepInSeconds = network.Diag_timeStepInSeconds;
}

//Function to delete pointers
void deleteSureauNetworkPointers_c(SureauNetwork &network) {
  delete[] network.params.k_RCApoInit;
  delete[] network.params.VGrhizo_kmax;
  delete[] network.k_Soil;
  delete[] network.PsiSoil;
  delete[] network.k_RSApo;
  delete[] network.k_SoilToStem;
}



void initSureauParams_inner_c(SureauParams& params, int c,
                              InternalWater& internalWater, 
                              TranspirationParams& paramsTranspiration, 
                              WaterStorageParams& paramsWaterStorage,
                              std::vector<double>& VCroot_kmax, 
                              std::vector<double>& VGrhizo_kmax,
                              ControlParameters& control, 
                              double sapFluidityDay) {

  //This will change depending on the layers connected
  params.npools = VCroot_kmax.size();
  params.TPhase_gmin = control.advancedWB.TPhase_gmin;
  params.Q10_1_gmin = control.advancedWB.Q10_1_gmin;
  params.Q10_2_gmin = control.advancedWB.Q10_2_gmin;
  if(control.sureau.stomatalSubmodel=="Jarvis") {
    params.Tgs_optim = paramsTranspiration.Gsw_Toptim_Jarvis[c];
    params.Tgs_sens = paramsTranspiration.Gsw_Tsens_Jarvis[c];
    params.JarvisPAR = control.sureau.JarvisPAR;
  } else {
    params.Gsw_AC_slope = paramsTranspiration.Gsw_AC_slope_Baldocchi[c];
  }
  params.fTRBToLeaf = control.sureau.fTRBToLeaf;//ratio of bark area to leaf area
  params.C_SApoInit = control.sureau.C_SApoInit; //Maximum capacitance of the stem apoplasm
  params.C_LApoInit = control.sureau.C_LApoInit; //Maximum capacitance of the leaf apoplasm
  params.k_SLApoInit = sapFluidityDay*paramsTranspiration.VCleafapo_kmax[c]; //Maximum conductance from trunk apoplasm to leaf apoplasm
  params.k_CSApoInit = sapFluidityDay*paramsTranspiration.VCstem_kmax[c]; //Maximum conductance from root crown to stem apoplasm
  // Rcout << "par init "<< c<< " VCstem_kmax[c]: "<<VCstem_kmax[c] << " sapfluidity: "<< sapFluidityDay<<" k_CSApoInit: " << params.k_CSApoInit<< "\n";
  params.k_RCApoInit = new double [params.npools];
  params.VGrhizo_kmax = new double [params.npools];
  for(int l = 0;l<params.npools;l++)  {
    params.k_RCApoInit[l] = sapFluidityDay*VCroot_kmax[l];
    params.VGrhizo_kmax[l] = VGrhizo_kmax[l];
  }
  params.slope_gs = paramsTranspiration.Gsw_slope_Baldocchi[c];
  params.P50_gs = paramsTranspiration.Gsw_P50_Baldocchi[c];
  
  //PLANT RELATED PARAMETERS
  double gmin20 = paramsTranspiration.Gswmin[c]*1000.0; //Leaf cuticular transpiration
  bool leafCuticularTranspiration = control.sureau.leafCuticularTranspiration;
  if(!leafCuticularTranspiration) gmin20 = 0.0;
  params.gmin20 = gmin20; //mol to mmol 
  params.gsMax = paramsTranspiration.Gswmax[c]*1000.0; //mol to mmol 
  bool stemCuticularTranspiration = control.sureau.stemCuticularTranspiration;
  double gmin_S = paramsTranspiration.Gswmin[c]*1000.0;  // gmin for stem equal to leaf gmin, in mmol
  if(!stemCuticularTranspiration) gmin_S = 0.0;
  params.gmin_S = gmin_S;
  double gs_NightFrac = control.sureau.gs_NightFrac;
  params.gsNight = gs_NightFrac*paramsTranspiration.Gswmax[c]*1000.0; 
  
  params.VCleafapo_P50 = paramsTranspiration.VCleafapo_P50[c]; 
  params.VCleafapo_slope = paramsTranspiration.VCleafapo_slope[c]; 
  params.VCstem_P50 = paramsTranspiration.VCstem_P50[c]; 
  params.VCstem_slope = paramsTranspiration.VCstem_slope[c]; 
  params.VCroot_P50 = paramsTranspiration.VCroot_P50[c]; 
  params.VCroot_slope = paramsTranspiration.VCroot_slope[c]; 
  params.PiFullTurgor_Leaf = paramsWaterStorage.LeafPI0[c]; 
  params.epsilonSym_Leaf = paramsWaterStorage.LeafEPS[c]; 
  params.PiFullTurgor_Stem = paramsWaterStorage.StemPI0[c]; 
  params.epsilonSym_Stem = paramsWaterStorage.StemEPS[c]; 
  
}

void initSureauNetwork_inner_c(SureauNetwork& network, int c, 
                               std::vector<double>& LAIphe, std::vector<double>& LAImistletoe,
                               InternalWater& internalWater, 
                               AnatomyParams& paramsAnatomy, 
                               TranspirationParams& paramsTranspiration, 
                               WaterStorageParams& paramsWaterStorage,
                               std::vector<double>& VCroot_kmax, std::vector<double>& VGrhizo_kmax,
                               std::vector<double>& PsiSoil, std::vector<double>& VG_n, std::vector<double>& VG_alpha,
                               ControlParameters& control, double sapFluidityDay) {
  
  //Params
  initSureauParams_inner_c(network.params, c, internalWater, 
                           paramsTranspiration, paramsWaterStorage,
                           VCroot_kmax, VGrhizo_kmax,
                           control, sapFluidityDay);
  
  //LAI
  network.LAI = LAIphe[c];
  network.LAImistletoe = LAImistletoe[c];
  
  //Water potentials
  network.Psi_LApo = internalWater.LeafPsi[c]; 
  network.Psi_LSym = internalWater.LeafSympPsi[c];
  network.Psi_RCApo = internalWater.RootCrownPsi[c];
  
  network.Psi_SApo = internalWater.StemPsi[c]; 
  network.Psi_SSym = internalWater.StemSympPsi[c];
  network.Psi_SApo_cav = std::min(0.0, invPLC_c(internalWater.StemPLC[c]*100.0, paramsTranspiration.VCstem_slope[c], paramsTranspiration.VCstem_P50[c])); //Sureau operates with %
  network.Psi_LApo_cav = std::min(0.0, invPLC_c(internalWater.LeafPLC[c]*100.0, paramsTranspiration.VCleafapo_slope[c], paramsTranspiration.VCleafapo_P50[c])); //Sureau operates with %
  
  //PLC levels
  network.PLC_Stem = internalWater.StemPLC[c]*100.0; //Sureau operates with %
  network.PLC_Leaf = internalWater.LeafPLC[c]*100.0; //Sureau operates with %
  //Capacitances (mmol m-2 MPa-1)
  network.C_SApo = medfate::NA_DOUBLE; //Capacitance of the stem apoplasm
  network.C_LApo = medfate::NA_DOUBLE; //Capacitance of the leaf apoplasm
  network.C_SSym = medfate::NA_DOUBLE; //Capacitance of the stem symplasm (HOW TO ESTIMATE THEM?)
  network.C_LSym = medfate::NA_DOUBLE; //Capacitance of the leaf symplasm (HOW TO ESTIMATE THEM?)
  //Conductances (mmol m-2 MPa-1 s-1)
  network.k_SLApo = medfate::NA_DOUBLE; //Conductance from trunk apoplasm to leaf apoplasm
  network.k_CSApo = medfate::NA_DOUBLE; //Conductance from root crown to trunk apoplasm
  network.k_SSym = sapFluidityDay*paramsTranspiration.kstem_symp[c]; //Conductance from trunk apoplasm to trunk symplasm (CONTROL PARAMETER?)
  network.k_LSym = sapFluidityDay*paramsTranspiration.kleaf_symp[c]; //Conductance from leaf apoplasm to leaf symplasm
  
  network.k_RSApo = new double[network.params.npools];
  network.k_SoilToStem = new double[network.params.npools];
  network.k_Soil = new double[network.params.npools];
  network.PsiSoil = new double[network.params.npools];
  for(int l=0;l < network.params.npools; l++) {
    network.PsiSoil[l] = PsiSoil[l]; // Copies external soil Psi
    network.k_SoilToStem[l] = medfate::NA_DOUBLE; //Conductance from soil to trunk apoplasm
    network.k_RSApo[l] = medfate::NA_DOUBLE; //Conductance from rhizosphere surface to trunk apoplasm
    network.k_Soil[l] = vanGenuchtenConductance_c(PsiSoil[l],
                                                  VGrhizo_kmax[l], 
                                                  VG_n[l], VG_alpha[l]); 
  }
  network.k_Plant = medfate::NA_DOUBLE; //Whole-plant conductance  = Plant_kmax
  
  //Water content (mmol m-2)
  double l2mmol = 1.0e6/18.0;
  network.Q_SApo_sat_mmol_perLeafArea = paramsWaterStorage.Vsapwood[c]*paramsWaterStorage.StemAF[c]*l2mmol; //Water content in stem apoplasm
  network.Q_LApo_sat_mmol_perLeafArea = paramsWaterStorage.Vleaf[c]*paramsWaterStorage.LeafAF[c]*l2mmol; //Water content in leaf apoplasm
  network.Q_SSym_sat_mmol_perLeafArea = paramsWaterStorage.Vsapwood[c]*(1.0 - paramsWaterStorage.StemAF[c])*l2mmol; //Water content in stem symplasm
  network.Q_LSym_sat_mmol_perLeafArea = paramsWaterStorage.Vleaf[c]*(1.0 - paramsWaterStorage.LeafAF[c])*l2mmol; //Water content in leaf symplasm
  
  //Flows (mmol m-2 s-1)
  network.Einst = internalWater.Einst[c]; //Total transpiration
  network.Einst_SL = medfate::NA_DOUBLE; //Total transpiration (sunlit leaves)
  network.Einst_SH = medfate::NA_DOUBLE; //Total transpiration (shade leaves)
  network.Elim = internalWater.Elim[c]; //Stomatal transpiration
  network.Elim_SL = medfate::NA_DOUBLE; //Stomatal transpiration (sunlit leaves)
  network.Elim_SH = medfate::NA_DOUBLE; //Stomatal transpiration (shade leaves)
  network.Emin_L = internalWater.Emin_L[c]; //Leaf cuticular transpiration
  network.Emin_L_SL = medfate::NA_DOUBLE; //Leaf cuticular transpiration (sunlit leaves)
  network.Emin_L_SH = medfate::NA_DOUBLE; //Leaf cuticular transpiration (shade leaves)
  network.Emin_S = internalWater.Emin_S[c]; //Stem cuticular transpiration
  network.Emist = internalWater.Emist[c]; //Mistletoe transpiration
  network.Emist_SL = medfate::NA_DOUBLE; //Mistletoe transpiration (sunlit leaves)
  network.Emist_SH = medfate::NA_DOUBLE; //Mistletoe transpiration (shade leaves)
  
  //Diagnostics
  network.Diag_nwhile_cavit = medfate::NA_INTEGER;
  network.Diag_deltaRegulMax = medfate::NA_DOUBLE;
  network.Diag_deltaPLCMax = medfate::NA_DOUBLE;
  network.Diag_timeStepInSeconds = medfate::NA_DOUBLE;
  
  // Update plant conductances and capacitances according to network status
  update_conductances_c(network);
  update_capacitances_c(network);
}

double averagePsiSigmoid_c(const std::vector<double>& psi, 
                           const std::vector<double>& v, double slope, double P50) {
  int nlayers = psi.size();
  double sumKv = 0.0;
  for(int l=0;l<nlayers;l++) {
    sumKv += (v[l]*PLC_c(psi[l], slope, P50));
  } 
  double psires =  invPLC_c(sumKv, slope, P50);
  psires = std::max(psires, -40.0); //Limits plant water potential to -40 MPa
  return(psires);
}
void calculateRhizoPsi_inner_c(int c, int nlayers,
                               SureauNetwork network, 
                               arma::mat& RhizoPsiMAT,
                               const arma::Mat<uint8_t>& layerConnected, 
                               const std::vector<arma::mat>& RHOP, 
                               const std::vector<arma::Mat<uint8_t>>& layerConnectedPools,
                               bool plantWaterPools) {
  int numCohorts = layerConnected.n_rows;
  double* k_SoilToStem = network.k_SoilToStem;
  double* k_Soil = network.k_Soil;
  double* PsiSoil = network.PsiSoil;
  SureauParams params = network.params;
  double VCroot_slope = params.VCroot_slope;
  double VCroot_P50 = params.VCroot_P50;
  
  double Psi_SApo = network.Psi_SApo;
  if(!plantWaterPools) {
    int cl = 0;
    for(int l=0;l<nlayers;l++) {
      if(layerConnected(c,l)==1) {
        double fluxSoilToStem_mmolm2s = k_SoilToStem[cl]*(PsiSoil[cl] - Psi_SApo);
        RhizoPsiMAT(c,l) = PsiSoil[cl] - fluxSoilToStem_mmolm2s/k_Soil[cl];
        // Rcout<< c << l <<" "<< fluxSoilToStem_mmolm2s<<" " << PsiSoil[cl]<< " "<< RhizoPsiMAT(c,l)<<"\n";
        cl++;
      } 
    }
  } else {
    const arma::mat& RHOPcoh = RHOP[c];
    const arma::Mat<uint8_t>& layerConnectedCoh = layerConnectedPools[c];
    std::vector<double> rplv(numCohorts);
    std::vector<double> vplv(numCohorts);
    int cl = 0;
    for(int l=0;l<nlayers;l++) {
      int clj = 0;
      for(int j=0;j<numCohorts;j++) {
        if(layerConnectedCoh(j,l)==1) {
          double fluxSoilToStem_mmolm2s = k_SoilToStem[cl]*(PsiSoil[cl] - Psi_SApo);
          rplv[clj] = PsiSoil[cl] - fluxSoilToStem_mmolm2s/k_Soil[cl];
          vplv[clj] = RHOPcoh(j,l);
          cl++;
          clj++;
        }
      }
      std::vector<double> pv(clj);
      std::vector<double> vv(clj,NA_REAL);
      for(int j=0;j<clj;j++) {
        pv[j] = rplv[j];
        vv[j] = vplv[j];
      }
      RhizoPsiMAT(c,l) = averagePsiSigmoid_c(pv, vv, VCroot_slope, VCroot_P50);
    }
  }
}


void innerSureau_c(ModelInput& x, 
                   SureauNetwork* networks, 
                   InnerTranspirationInput_COMM& input, 
                   AdvancedTranspiration_RESULT& output, 
                   int n, double tstep) {
  
  // Communication structures
  BaldocchiPhoto PB_SL, PB_SH;
  Photo LP_SL, LP_SH;
  
  std::vector<int> nsmalltimesteps = {6,12, 24, 60};

  SureauOpt opt_c;
  opt_c.Lsym = 1.0;
  opt_c.Ssym = 1.0;
  opt_c.Eord = 1.0;
  opt_c.Lcav = 1.0;
  opt_c.Scav = 1.0;
  opt_c.CLapo = 1.0;
  opt_c.CTapo = 1.0;

  // Extract control variables
  std::string stemCavitationRecovery = x.control.commonWB.stemCavitationRecovery;
  std::string leafCavitationRecovery = x.control.commonWB.leafCavitationRecovery;
  std::string rhizosphereOverlap =  x.control.rhizosphereOverlap;
  bool plantWaterPools = (rhizosphereOverlap!="total");
  bool plantCapacitance = x.control.sureau.plantCapacitance;
  bool cavitationFlux = x.control.sureau.cavitationFlux;
  std::string stomatalSubmodel = x.control.sureau.stomatalSubmodel;
  bool sunlitShade = x.control.advancedWB.sunlitShade;
  if(!cavitationFlux) {
    opt_c.Lcav = 0.0;
    opt_c.Scav = 0.0;
  }
  if(!plantCapacitance) {
    opt_c.CLapo = 0.0;
    opt_c.CTapo = 0.0;
    opt_c.Lsym = 0.0;
    opt_c.Ssym = 0.0;
  }

  int numCohorts = x.cohorts.CohortCode.size();
  int nlayers = x.soil.getNlayers();
  
  const std::vector<double>& VG_n = x.soil.getVG_n();
  const std::vector<double>& VG_alpha = x.soil.getVG_alpha();
  const std::vector<double>& VG_theta_sat = x.soil.getVG_theta_sat();
  const std::vector<double>& VG_theta_res = x.soil.getVG_theta_res();
  const std::vector<double>& widths = x.soil.getWidths();
  const std::vector<double>& rfc = x.soil.getRFC();

  const std::vector<double>& LAIphe = x.above.LAI_expanded;
  const std::vector<double>& LAIlive = x.above.LAI_live;
  const std::vector<double>& LAImistletoe = x.above.LAI_mistletoe;
  
  // Extract parameters
  const std::vector<double>& Tair = x.canopy.Tair;
  const std::vector<double>& VPair = x.canopy.VPair;
  const std::vector<double>& Cair = x.canopy.Cair;
  
  //Extract output to be filled
  arma::mat& Temp_SH = output.shade_inst.Temp;
  arma::mat& Temp_SL = output.sunlit_inst.Temp;
  arma::mat& VPD_SH = output.shade_inst.VPD;
  arma::mat& VPD_SL = output.sunlit_inst.VPD;
  arma::mat& GSW_SH = output.shade_inst.Gsw;
  arma::mat& GSW_SL = output.sunlit_inst.Gsw;
  arma::mat& Ag_SH = output.shade_inst.Ag;
  arma::mat& Ag_SL = output.sunlit_inst.Ag;
  arma::mat& An_SH = output.shade_inst.An;
  arma::mat& An_SL = output.sunlit_inst.An;
  arma::mat& Ci_SH = output.shade_inst.Ci;
  arma::mat& Ci_SL = output.sunlit_inst.Ci;
  
  //Extract output to be queried
  const arma::mat& LAI_SL = output.sunlit_inst.LAI;
  const arma::mat& SWR_SL = output.sunlit_inst.Abs_SWR;
  const arma::mat& PAR_SL = output.sunlit_inst.Abs_PAR;
  const arma::mat& LWR_SL = output.sunlit_inst.Net_LWR;
  const arma::mat& LAI_SH = output.shade_inst.LAI;
  const arma::mat& SWR_SH = output.shade_inst.Abs_SWR;
  const arma::mat& PAR_SH = output.shade_inst.Abs_PAR;
  const arma::mat& LWR_SH = output.shade_inst.Net_LWR;
  
  const arma::mat& Vmax298_SL = output.sunlit_inst.Vmax298;
  const arma::mat& Jmax298_SL = output.sunlit_inst.Jmax298;
  const arma::mat& Vmax298_SH = output.shade_inst.Vmax298;
  const arma::mat& Jmax298_SH = output.shade_inst.Jmax298;
  
  //Extract input
  std::vector<double>& zWind = input.zWind;
  double Patm = input.Patm;
  double f_dry = input.f_dry;

  std::vector<double> innerSoilExtraction(nlayers, 0.0);
  arma::mat innerSoilPoolExtraction(numCohorts, nlayers);
  innerSoilPoolExtraction.fill(0.0);

  for(int c=0;c<numCohorts;c++) { //Plant cohort loop
    // Rcout << "\n*** HOUR STEP " << n << " cohort " << c << "***\n";
    if(LAIphe[c]>0.0 && x.internalWater.LeafPLC[c] < 0.999) {
      //Init temporary variables
      SureauNetwork network_n;
      network_n.params.VGrhizo_kmax = new double[networks[c].params.npools];
      network_n.params.k_RCApoInit = new double[networks[c].params.npools];
      network_n.k_RSApo = new double[networks[c].params.npools];
      network_n.k_SoilToStem = new double[networks[c].params.npools];
      network_n.k_Soil = new double[networks[c].params.npools];
      network_n.PsiSoil = new double[networks[c].params.npools];
      
      // std::vector<double> ElayersVEC(networks[c].params.npools,0.0); //Instantaneous flow rate
      std::vector<double> fluxSoilToStem_mm(networks[c].params.npools, 0.0); //Cummulative flow
      std::vector<double> fluxSoilToMistletoe_mm(networks[c].params.npools, 0.0); //Cummulative flow
      
      // # A. LOOP ON THE IMPLICIT SOLVER IN PSI, trying different time steps until results are OK
      bool regulationWellComputed = false;
      bool cavitationWellComputed = false;

      double gmin_S = networks[c].params.gmin_S;
      double gmin20 = networks[c].params.gmin20;
      double TPhase_gmin = networks[c].params.TPhase_gmin;
      double Q10_1_gmin = networks[c].params.Q10_1_gmin;
      double Q10_2_gmin = networks[c].params.Q10_2_gmin;
      double fTRBToLeaf = networks[c].params.fTRBToLeaf;
      double Gsw_AC_slope = networks[c].params.Gsw_AC_slope;
      double gsNight = networks[c].params.gsNight;
      double gsMax = networks[c].params.gsMax;
      //Use P12 as P50 for baldocchi model
      //And a relationship with between P50 and slope
      double P50_gs_B = networks[c].params.P50_gs;
      double slope_gs_B = networks[c].params.slope_gs;
      
      // P12 as P50 for baldocchi model for mistletoe
      double mist_P50_gs_B = x.control.mistletoe.Gsw_P50_Baldocchi;
      double mist_slope_gs_B = x.control.mistletoe.Gsw_slope_Baldocchi;
      
      // if(LAI_SL(c,n) > 0.0 && c==16) Rcpp::Rcout << " IS - " << n << " c "<< c <<" LAI_SL: "<< LAI_SL(c,n)<<" LAI_SH: "<< LAI_SH(c,n) <<" Abs_SWR: " <<SWR_SL(c,n) <<"\n";
      
      double LAI = LAI_SL(c,n) + LAI_SH(c,n);

      int nwhilecomp = 0;

      double Agsum = 0.0, Ansum = 0.0;

      while ((!regulationWellComputed || !cavitationWellComputed) && (nwhilecomp< ((int) nsmalltimesteps.size()))) { //# LOOP TO TRY DIFFERENT TIME STEPS
        //Copy values to temporary network
        copyNetwork_c(networks[c], network_n);

        regulationWellComputed = false;
        cavitationWellComputed = false;
        double deltaRegulMax = 1.0e-100;
        double deltaPLCMax = 1.0e-100;

        //Reset output fluxes to zero
        Agsum = 0.0;
        Ansum = 0.0;
        x.internalWater.Einst[c] = 0.0;
        x.internalWater.Emist[c] = 0.0;
        x.internalWater.Elim[c] = 0.0;
        x.internalWater.Emin_L[c] = 0.0;
        x.internalWater.Emin_S[c] = 0.0;
        for(int i=0;i < networks[c].params.npools;i++) {
          // ElayersVEC[i] = 0.0;
          fluxSoilToStem_mm[i] = 0.0;
          fluxSoilToMistletoe_mm[i] = 0.0;
        }

        int nts = nsmalltimesteps[nwhilecomp];// # number of small time steps
        double dt = tstep / ((double) nts); //Determine number of seconds of small time steps
        // Rcout<< " Attempt #" << nwhilecomp<<" nts "<< nts << " dt " << dt << "\n";
        for(int its = 1; its <= nts; its++) { //#INTERNAL LOOP ON SMALL TIME STEPS
          //Current leaf water potential (same for sunlit and shade leaves)
          double Psi_LSym = network_n.Psi_LSym;
          // Current stomatal regulation ("Sigmoid")
          double regul_ini = 1.0 - (1.0 / (1.0 + exp(slope_gs_B / 25.0 * (Psi_LSym - P50_gs_B))));

          //Leaf temperature for sunlit and shade leaves
          double Elim_SL = network_n.Elim_SL;
          double Elim_SH = network_n.Elim_SH;
          double Elim = network_n.Elim;
          if(std::isnan(Elim_SL)) Elim_SL = Elim * (LAI_SL(c,n)/LAI);
          if(std::isnan(Elim_SH)) Elim_SH = Elim * (LAI_SH(c,n)/LAI);
          if(LAI==0.0) {
            Elim_SL = 0.0;
            Elim_SH = 0.0;
          }
          if(!sunlitShade) Elim_SH = Elim_SL;

          //Avoid overestimation due to small LAI
          Temp_SL(c,n) = leafTemperature2_c(SWR_SL(c,n)/LAI_SL(c,n), LWR_SL(c,n)/LAI_SL(c,n),
                                            Tair[input.iLayerSunlit[c]], zWind[input.iLayerSunlit[c]],
                                            Elim_SL,  x.paramsAnatomy.LeafWidth[c]);
          Temp_SH(c,n) = leafTemperature2_c(SWR_SH(c,n)/LAI_SH(c,n), LWR_SH(c,n)/LAI_SH(c,n),
                                            Tair[input.iLayerShade[c]], zWind[input.iLayerShade[c]],
                                            Elim_SH,  x.paramsAnatomy.LeafWidth[c]);
          if(!sunlitShade) Temp_SH(c,n) = Temp_SL(c,n);

          //VPD
          double VPD_air = saturationVapourPressure_c(Tair[input.iLayerCohort[c]]) - VPair[input.iLayerCohort[c]];
          VPD_SL(c,n) = std::max(0.0,leafVapourPressure_c(Temp_SL(c,n), Psi_LSym) - VPair[input.iLayerSunlit[c]]);
          VPD_SH(c,n) = std::max(0.0,leafVapourPressure_c(Temp_SH(c,n), Psi_LSym) - VPair[input.iLayerShade[c]]);
          if(!sunlitShade) VPD_SH(c,n) = VPD_SL(c,n);
          // Rcout<< "  AirT "<< Tair[iLayerCohort[c]] << " LT_SL "<< Temp_SL(c,n)<< " LT_SH "<< Temp_SH(c,n)<<"\n";
          // Rcout<< "  VPD_air "<< VPD_air << " VPD_SL "<< VPD_SL(c,n)<< " VPD_SH "<< VPD_SH(c,n)<<"\n";

          //gCR = g Crown
          double gCR = 1000.0*gCrown_c(zWind[input.iLayerCohort[c]]);
          //Assumes well coupled canopy (for compatibility with Sperry and leaf temperature balance)
          //gBL = g Boundary Layer
          double gBL = 1000.0*gLeafBoundary_c(zWind[input.iLayerCohort[c]], x.paramsAnatomy.LeafWidth[c]); // mmol boundary layer conductance

          //# Leaf cuticular conductances and cuticular transpiration
          double gmin_SL = gmin_c(Temp_SL(c,n), gmin20, TPhase_gmin, Q10_1_gmin, Q10_2_gmin);
          double gmin_SH = gmin_c(Temp_SH(c,n), gmin20, TPhase_gmin, Q10_1_gmin, Q10_2_gmin);
          double Emin_L_SL = Emin_c(gmin_SL, gBL, gCR, VPD_SL(c,n), Patm)*f_dry; //Add f_dry to decrease transpiration in rainy days
          double Emin_L_SH = Emin_c(gmin_SH, gBL, gCR, VPD_SH(c,n), Patm)*f_dry;
          double Emin_L = ((Emin_L_SL*LAI_SL(c,n)) + (Emin_L_SH*LAI_SH(c,n)))/LAI;
          if(LAI == 0.0) Emin_L = 0.0;
          network_n.Emin_L = Emin_L;

          //Compute stem cuticular transpiration
          double Emin_S = fTRBToLeaf * Emin_c(gmin_S, gBL, gCR, VPD_air, Patm);
          network_n.Emin_S =  Emin_S*f_dry; //Add f_dry to decrease transpiration in rainy days
          // Rcout<< "  Emin_S "<< Emin_S<<" Emin_L_SL "<< Emin_L_SL<<" Emin_L_SH "<< Emin_L_SH<<" Emin_L "<< Emin_L<<"\n";

          // Current stomatal regulation ("Sigmoid")
          double regul = 1.0 - (1.0 / (1.0 + exp(slope_gs_B / 25.0 * (Psi_LSym - P50_gs_B))));

          double gs_SL, gs_SH;
          if(stomatalSubmodel=="Jarvis") {
            gs_SL = gsJarvis_c(networks[c].params, PAR_SL(c,n), Temp_SL(c,n));
            gs_SH = gsJarvis_c(networks[c].params, PAR_SH(c,n), Temp_SH(c,n));
            //Rcout<< "  PAR_SL "<< PAR_SL(c,n)<<"  gs_SL "<< gs_SL<<"  PAR_SH "<< PAR_SH(c,n)<<" gs_SH "<< gs_SH<<"\n";
            gs_SL = gs_SL * regul;
            gs_SH = gs_SH * regul;
          } else {
            photosynthesisBaldocchi_inner_c(PB_SL,
                                            irradianceToPhotonFlux_c(PAR_SL(c,n), defaultLambda)/LAI_SL(c,n),
                                            Cair[input.iLayerSunlit[c]],
                                            std::max(0.0,Temp_SL(c,n)),
                                            zWind[input.iLayerCohort[c]],
                                            Vmax298_SL(c,n)/LAI_SL(c,n),
                                            Jmax298_SL(c,n)/LAI_SL(c,n),
                                            x.paramsAnatomy.LeafWidth[c],
                                            Gsw_AC_slope,
                                            gsNight/1000.0,
                                            x.control.advancedWB.tempGamma, x.control.advancedWB.tempKc, x.control.advancedWB.tempKo, 
                                            x.control.advancedWB.tempVmax, x.control.advancedWB.tempJmax, x.control.advancedWB.tempWUEBald);
            gs_SL = PB_SL.Gsw*1000.0; //From mmol to mol
            gs_SL = std::min(gsMax,std::max(gsNight, gs_SL)*regul);
            
            // Rcout<<c << " "<<n << " Bald gs: "<< PB_SL.Gsw << " regul: "<< regul << " gs_SL: "<< gs_SL<<"\n";
            photosynthesisBaldocchi_inner_c(PB_SH,
                                            irradianceToPhotonFlux_c(PAR_SH(c,n), defaultLambda)/LAI_SH(c,n),
                                            Cair[input.iLayerSunlit[c]],
                                            std::max(0.0,Temp_SH(c,n)),
                                            zWind[input.iLayerCohort[c]],
                                            Vmax298_SH(c,n)/LAI_SH(c,n),
                                            Jmax298_SH(c,n)/LAI_SH(c,n),
                                            x.paramsAnatomy.LeafWidth[c],
                                            Gsw_AC_slope,
                                            gsNight/1000.0,
                                            x.control.advancedWB.tempGamma, x.control.advancedWB.tempKc, x.control.advancedWB.tempKo, 
                                            x.control.advancedWB.tempVmax, x.control.advancedWB.tempJmax, x.control.advancedWB.tempWUEBald);
            gs_SH = PB_SH.Gsw*1000.0; //From mmol to mol
            gs_SH = std::min(gsMax,std::max(gsNight, gs_SH)*regul);
          }
          if(!sunlitShade) gs_SH = gs_SL;

          // Store stomatal conductance
          GSW_SL(c,n) = gs_SL/1000.0; // From mmol to mol
          GSW_SH(c,n) = gs_SH/1000.0; // From mmol to mol
          // Stomatal transpiration
          double Gwdiff_SL = 1.0/(1.0/gCR + 1.0/gs_SL + 1.0/gBL);
          double Gwdiff_SH = 1.0/(1.0/gCR + 1.0/gs_SH + 1.0/gBL);
          Elim_SL = Gwdiff_SL * (VPD_SL(c,n)/Patm)*f_dry; //Add f_dry to decrease transpiration in rainy days
          Elim_SH = Gwdiff_SH * (VPD_SH(c,n)/Patm)*f_dry;

          //Photosynthesis
          double Gwdiff_all_SL = 1.0/(1.0/gCR + 1.0/(gs_SL + gmin_SL) + 1.0/gBL);
          double Gwdiff_all_SH = 1.0/(1.0/gCR + 1.0/(gs_SH + gmin_SH) + 1.0/gBL);
          leafphotosynthesis_inner_c(LP_SL, irradianceToPhotonFlux_c(PAR_SL(c,n), defaultLambda)/LAI_SL(c,n),
                                     Cair[input.iLayerSunlit[c]], Gwdiff_all_SL/(1000.0*1.6), //From mmol to mol
                                     std::max(0.0,Temp_SL(c,n)),
                                     Vmax298_SL(c,n)/LAI_SL(c,n), Jmax298_SL(c,n)/LAI_SL(c,n),
                                     x.control.advancedWB.tempGamma, x.control.advancedWB.tempKc, x.control.advancedWB.tempKo, 
                                     x.control.advancedWB.tempVmax, x.control.advancedWB.tempJmax);
          leafphotosynthesis_inner_c(LP_SH, irradianceToPhotonFlux_c(PAR_SH(c,n), defaultLambda)/LAI_SH(c,n),
                                     Cair[input.iLayerShade[c]], Gwdiff_all_SH/(1000.0*1.6), //From mmol to mol
                                     std::max(0.0,Temp_SH(c,n)),
                                     Vmax298_SH(c,n)/LAI_SH(c,n), Jmax298_SH(c,n)/LAI_SH(c,n),
                                     x.control.advancedWB.tempGamma, x.control.advancedWB.tempKc, x.control.advancedWB.tempKo, 
                                     x.control.advancedWB.tempVmax, x.control.advancedWB.tempJmax);
          if(!sunlitShade) LP_SH = LP_SL;
          Ci_SL(c,n) = LP_SL.Ci;
          Ci_SH(c,n) = LP_SH.Ci;
          Ag_SL(c,n) = LP_SL.A;
          Ag_SH(c,n) = LP_SH.A;
          An_SL(c,n) = Ag_SL(c,n) - 0.015*VmaxTemp_c(Vmax298_SL(c,n)/LAI_SL(c,n), Temp_SL(c,n));
          An_SH(c,n) = Ag_SH(c,n) - 0.015*VmaxTemp_c(Vmax298_SH(c,n)/LAI_SH(c,n), Temp_SH(c,n));

          Agsum += Ag_SL(c,n)*LAI_SL(c,n) + Ag_SH(c,n)*LAI_SH(c,n);
          Ansum += An_SL(c,n)*LAI_SL(c,n) + An_SH(c,n)*LAI_SH(c,n);

          network_n.Elim_SL = Elim_SL;
          network_n.Elim_SH = Elim_SH;
          Elim = ((Elim_SL*LAI_SL(c,n)) + (Elim_SH*LAI_SH(c,n)))/LAI;
          if(LAI==0.0) Elim = 0.0;
          network_n.Elim = Elim;
          // Rcout<< "  Elim_SL "<< Elim_SL<<"  Elim_SH "<< Elim_SH<<"  Elim "<< Elim<<"\n";

          // Mistletoe transpiration
          double Emist_SL = 0.0, Emist_SH = 0.0;
          if(LAImistletoe[c]>0.0) {
            double Emist = network_n.Emist;
            Emist_SL = network_n.Emist_SL;
            Emist_SH = network_n.Emist_SH;
            if(std::isnan(Emist_SL)) Emist_SL = Emist * (LAI_SL(c,n)/LAI);
            if(std::isnan(Emist_SH)) Emist_SH = Emist * (LAI_SH(c,n)/LAI);
            if(LAI==0.0) {
              Emist_SL = 0.0;
              Emist_SH = 0.0;
            }
            //Mistletoe sunlit/shade leaf temperature
            double Temp_SL_mist = leafTemperature2_c(SWR_SL(c,n)/LAI_SL(c,n), LWR_SL(c,n)/LAI_SL(c,n),
                                                     Tair[input.iLayerSunlit[c]], zWind[input.iLayerSunlit[c]],
                                                     Emist_SL,  x.control.mistletoe.LeafWidth);
            double Temp_SH_mist = leafTemperature2_c(SWR_SH(c,n)/LAI_SH(c,n), LWR_SH(c,n)/LAI_SH(c,n),
                                                     Tair[input.iLayerShade[c]], zWind[input.iLayerShade[c]],
                                                     Emist_SH,  x.control.mistletoe.LeafWidth);
            if(!sunlitShade) Temp_SH_mist = Temp_SL_mist;
            //Mistletoe leaf VPD
            double VPD_SL_mist = std::max(0.0,leafVapourPressure_c(Temp_SL_mist, Psi_LSym) - VPair[input.iLayerSunlit[c]]);
            double VPD_SH_mist = std::max(0.0,leafVapourPressure_c(Temp_SH_mist, Psi_LSym) - VPair[input.iLayerShade[c]]);
            //Mistletoe photosynthesis and stomatal conductance
            // Current stomatal regulation ("Sigmoid")
            double regul_mist = 1.0 - (1.0 / (1.0 + exp(mist_slope_gs_B / 25.0 * (Psi_LSym - mist_P50_gs_B))));
            photosynthesisBaldocchi_inner_c(PB_SL,
                                            irradianceToPhotonFlux_c(PAR_SL(c,n), defaultLambda)/LAI_SL(c,n),
                                            Cair[input.iLayerSunlit[c]],
                                            std::max(0.0,Temp_SL_mist),
                                            zWind[input.iLayerCohort[c]],
                                            x.control.mistletoe.Vmax298,
                                            x.control.mistletoe.Jmax298,
                                            x.control.mistletoe.LeafWidth,
                                            x.control.mistletoe.Gsw_AC_slope_Baldocchi,
                                            gsNight/1000.0,
                                            x.control.advancedWB.tempGamma, x.control.advancedWB.tempKc, x.control.advancedWB.tempKo, 
                                            x.control.advancedWB.tempVmax, x.control.advancedWB.tempJmax, x.control.advancedWB.tempWUEBald);
            double gs_SL_mist = PB_SL.Gsw*1000.0; //From mmol to mol
            gs_SL_mist = std::max(gsNight, gs_SL_mist)*regul_mist;
            // Rcout<<c << " "<<n << " Bald gs: "<< PB_SL.Gsw << " regul: "<< regul << " gs_SL: "<< gs_SL<<"\n";
            photosynthesisBaldocchi_inner_c(PB_SH,
                                            irradianceToPhotonFlux_c(PAR_SH(c,n), defaultLambda)/LAI_SH(c,n),
                                            Cair[input.iLayerSunlit[c]],
                                            std::max(0.0,Temp_SH_mist),
                                            zWind[input.iLayerCohort[c]],
                                            x.control.mistletoe.Vmax298,
                                            x.control.mistletoe.Jmax298,
                                            x.control.mistletoe.LeafWidth,
                                            x.control.mistletoe.Gsw_AC_slope_Baldocchi,
                                            gsNight/1000.0,
                                            x.control.advancedWB.tempGamma, x.control.advancedWB.tempKc, x.control.advancedWB.tempKo, 
                                            x.control.advancedWB.tempVmax, x.control.advancedWB.tempJmax, x.control.advancedWB.tempWUEBald);
            double gs_SH_mist = PB_SH.Gsw*1000.0; //From mmol to mol
            gs_SH_mist = std::max(gsNight, gs_SH_mist)*regul_mist;
            
            //Assumes well coupled canopy (for compatibility with Sperry and leaf temperature balance)
            //gBL = g Boundary Layer
            double gBL_mist = 1000.0*gLeafBoundary_c(zWind[input.iLayerCohort[c]], x.control.mistletoe.LeafWidth); // mmol boundary layer conductance
            
            // Stomatal transpiration
            double Gwdiff_SL_mist = 1.0/(1.0/gCR + 1.0/gs_SL_mist + 1.0/gBL_mist);
            double Gwdiff_SH_mist = 1.0/(1.0/gCR + 1.0/gs_SH_mist + 1.0/gBL_mist);
            Emist_SL = Gwdiff_SL_mist * (VPD_SL_mist/Patm)*f_dry; //Add f_dry to decrease transpiration in rainy days
            Emist_SH = Gwdiff_SH_mist * (VPD_SH_mist/Patm)*f_dry;
          }
          
          //Add transpiration sources
          network_n.Einst = Elim + Emin_S + Emin_L;
          network_n.Einst_SL = Elim_SL + Emin_L_SL; //For sunlit photosynthesis/transpiration
          network_n.Einst_SH = Elim_SH + Emin_L_SH; //For shade photosynthesis/transpiration
          network_n.Emist = (Emist_SL*LAI_SL(c,n) + Emist_SH*LAI_SH(c,n))/LAI; // For mistletoe transpiration
          if(LAI==0.0) network_n.Emist = 0.0;

          //Effects on water potentials and flows
          // Rcout<< "Entering semi-implicit\n";
          semi_implicit_integration_inner_c(network_n,
                                            dt, opt_c,
                                            stemCavitationRecovery, leafCavitationRecovery);
          // Rcout<< "After semi-implicit\n";
          update_conductances_c(network_n);
          update_capacitances_c(network_n);
          // Rcout<< "After update\n";

          // # QUANTITIES TO CHECK IF THE RESOLUTION IS OK
          // # 1. delta regulation between n and np1 (MIQUEL: Only Psi_LSym changes between the two calculations, params should be the same)
          deltaRegulMax = std::max(deltaRegulMax,std::abs(regul - regul_ini));

          // # 2. PLC at n and np1
          deltaPLCMax = std::max(deltaPLCMax, network_n.PLC_Leaf - network_n.PLC_Leaf);
          deltaPLCMax = std::max(deltaPLCMax, network_n.PLC_Stem - network_n.PLC_Stem);

          // # 3. update of soil on small time step (done by FP in version 16)
          double Psi_SApo = network_n.Psi_SApo;
          double* k_SoilToStem = network_n.k_SoilToStem;
          double* PsiSoilNetwork = network_n.PsiSoil;
          std::vector<double> fluxSoilToStem_mmolm2s(networks[c].params.npools);
          double fluxSoilToStem_mmolm2s_sum = 0.0;
          for(int l=0;l < networks[c].params.npools;l++) {
            fluxSoilToStem_mmolm2s[l] = k_SoilToStem[l]*(PsiSoilNetwork[l] - Psi_SApo);
            fluxSoilToStem_mmolm2s_sum += fluxSoilToStem_mmolm2s[l];
            // ElayersVEC[l] += fluxSoilToStem_mmolm2s;
            fluxSoilToStem_mm[l] += (fluxSoilToStem_mmolm2s[l]*0.001*0.01802*LAIphe[c]*dt);
          }
          if(LAImistletoe[c]>0.0) {
            for(int l=0;l < networks[c].params.npools;l++) {
              double fluxSoilToMistletoe_mmolm2s = network_n.Emist*(fluxSoilToStem_mmolm2s[l]/fluxSoilToStem_mmolm2s_sum);
              fluxSoilToMistletoe_mm[l] += (fluxSoilToMistletoe_mmolm2s*0.001*0.01802*LAImistletoe[c]*dt);
            }
          }
          //MIQUEL (27/04/2024): Changed network to network_n
          x.internalWater.Einst[c] += network_n.Einst;
          x.internalWater.Elim[c] += network_n.Elim;
          x.internalWater.Emin_L[c] += network_n.Emin_L;
          x.internalWater.Emin_S[c] += network_n.Emin_S;
          x.internalWater.Emist[c] += network_n.Emist;

        } //# end loop small time step

        //Divide average fluxes by time steps
        // for(int l=0;l < networks[c].params.npools;l++) ElayersVEC[l] = ElayersVEC[l]/((double) nts);
        x.internalWater.Einst[c] = x.internalWater.Einst[c]/((double) nts);
        x.internalWater.Elim[c] = x.internalWater.Elim[c]/((double) nts);
        x.internalWater.Emin_L[c] = x.internalWater.Emin_L[c]/((double) nts);
        x.internalWater.Emin_S[c] = x.internalWater.Emin_S[c]/((double) nts);
        x.internalWater.Emist[c] = x.internalWater.Emist[c]/((double) nts);
        Agsum = Agsum/((double) nts);
        Ansum = Ansum/((double) nts);

        // # TESTS ON RESOLUTION
        network_n.Diag_deltaRegulMax = deltaRegulMax;
        regulationWellComputed = (deltaRegulMax<0.05);
        network_n.Diag_deltaPLCMax = deltaPLCMax;
        cavitationWellComputed = (deltaPLCMax<1.0);// # 1%
        network_n.Diag_timeStepInSeconds = dt;
        nwhilecomp = nwhilecomp + 1;
      } //# end while
      // Rcout<<"End while\n";

      // # B. SAVING SOLUTION AT NEXT TIME STEP IN ORIGINAL NETWORK
      copyNetwork_c(network_n, networks[c]);

      //Store instantaneous leaf values (final substep)
      output.sunlit_inst.E(c,n) = networks[c].Einst_SL;
      output.shade_inst.E(c,n) = networks[c].Einst_SH;
      output.sunlit_inst.Psi(c,n) = networks[c].Psi_LSym;
      output.shade_inst.Psi(c,n) = networks[c].Psi_LSym;
      output.plants_inst.dEdP(c,n) = networks[c].k_Plant;

      //Store state
      x.internalWater.LeafPsi[c] = networks[c].Psi_LApo;
      x.internalWater.LeafSympPsi[c] = networks[c].Psi_LSym;
      x.internalWater.StemPsi[c] = networks[c].Psi_SApo;
      x.internalWater.StemSympPsi[c] = networks[c].Psi_SSym;
      x.internalWater.RootCrownPsi[c] = networks[c].Psi_RCApo;
      x.internalWater.StemPLC[c] = networks[c].PLC_Stem/100.0;
      x.internalWater.LeafPLC[c] = networks[c].PLC_Leaf/100.0;

      // Rcout<<iPMSunlit[c]<<" "<<iPMShade[c] <<" "<<GwSunlit[iPMSunlit[c]]<<" "<<GwShade[iPMShade[c]]<<" "<<fittedE[iPMSunlit[c]]<<" "<<fittedE[iPMShade[c]]<<"\n";
      //Get leaf status
      //Scale photosynthesis
      output.plants_inst.Ag(c,n) = (1e-6)*12.01017*Agsum*tstep;
      output.plants_inst.An(c,n) = (1e-6)*12.01017*Ansum*tstep;

      //Scale from instantaneous flow to water volume in the time step
      output.plants_inst.E(c,n) = x.internalWater.Einst[c]*0.001*0.01802*LAIphe[c]*tstep;
      double mistletoe_inst_E = x.internalWater.Emist[c]*0.001*0.01802*LAImistletoe[c]*tstep;
      // Rcout << n << "." << c<< ":" <<x.internalWater.Einst[c] << " -> " << output.plants_inst.E(c,n) <<"\n";
      
      //Calculate and copy RhizoPsi from connected layers to RhizoPsi from soil layers
      calculateRhizoPsi_inner_c(c, nlayers,
                                networks[c], x.belowLayers.RhizoPsi,
                                input.layerConnected,
                                x.belowLayers.RHOP, input.layerConnectedPools,
                                plantWaterPools);
      
      //Balance between extraction and transpiration
      output.plants_inst.PWB(c,n) = std::accumulate(fluxSoilToStem_mm.begin(), fluxSoilToStem_mm.end(), 0.0) - output.plants_inst.E(c,n);

      //Add step transpiration to daily plant cohort transpiration
      output.plants.Transpiration[c] += output.plants_inst.E(c,n);
      output.plants.NetPhotosynthesis[c] += output.plants_inst.An(c,n);
      output.plants.GrossPhotosynthesis[c] += output.plants_inst.Ag(c,n);
      output.plants.MistletoeTranspiration[c] += mistletoe_inst_E;
      //Add PWB
      output.plants.WaterBalance[c] += output.plants_inst.PWB(c,n);

      //Copy transpiration and from connected layers to transpiration from soil layers
      //Soil water potential will not be internally updated until all cohorts are processed (and externally the next day!)
      if(!plantWaterPools) {
        int cl = 0;
        for(int l=0;l<nlayers;l++) {
          if(input.layerConnected(c,l)==1) {
            output.extraction(c,l) += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl]; //Add to cummulative transpiration from layers
            output.extractionInst(l,n) += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl];
            innerSoilExtraction[l] += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl];
            cl++;
          }
        }
      } else {
        arma::Mat<uint8_t>& layerConnectedCoh = input.layerConnectedPools[c];
        int cl = 0;
        for(int j = 0;j<numCohorts;j++) {
          arma::mat& ExtractionPoolsCoh = output.extractionPools[j];
          for(int l=0;l<nlayers;l++) {
            if(layerConnectedCoh(j,l)==1) {
              output.extraction(c,l) += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl]; //Add to cummulative transpiration from layers
              output.extractionInst(l,n) += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl];
              ExtractionPoolsCoh(c,l) += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl];
              innerSoilPoolExtraction(c,l) += fluxSoilToStem_mm[cl] + fluxSoilToMistletoe_mm[cl];
              cl++;
            }
          }
        }
      }

      //Delete pointers
      deleteSureauNetworkPointers_c(network_n);
    } else if(LAIlive[c]>0.0) { //Cohorts with living individuals but no LAI (or completely embolized)
      x.internalWater.LeafPsi[c] = networks[c].Psi_LApo;
      x.internalWater.LeafSympPsi[c] = networks[c].Psi_LSym;
      x.internalWater.StemPsi[c] = networks[c].Psi_SApo;
      x.internalWater.StemSympPsi[c] = networks[c].Psi_SSym;
      x.internalWater.RootCrownPsi[c] = networks[c].Psi_RCApo;
      x.internalWater.StemPLC[c] = networks[c].PLC_Stem/100.0;
      x.internalWater.LeafPLC[c] = networks[c].PLC_Leaf/100.0;
      output.plants_inst.Ag(c,n) = 0.0;
      output.plants_inst.An(c,n) = 0.0;
      output.plants_inst.E(c,n) = 0.0;
      output.plants_inst.PWB(c,n) = 0.0;
      Ci_SL(c,n) = medfate::NA_DOUBLE;
      Ci_SH(c,n) = medfate::NA_DOUBLE;
      Ag_SL(c,n) = medfate::NA_DOUBLE;
      Ag_SH(c,n) = medfate::NA_DOUBLE;
      An_SL(c,n) = medfate::NA_DOUBLE;
      An_SH(c,n) = medfate::NA_DOUBLE;
      GSW_SL(c,n) = medfate::NA_DOUBLE;
      GSW_SH(c,n) = medfate::NA_DOUBLE;
      VPD_SL(c,n) = medfate::NA_DOUBLE;
      VPD_SH(c,n) = medfate::NA_DOUBLE;
      Temp_SL(c,n) = medfate::NA_DOUBLE;
      Temp_SH(c,n) = medfate::NA_DOUBLE;
      output.sunlit_inst.E(c,n) = medfate::NA_DOUBLE;
      output.shade_inst.E(c,n) = medfate::NA_DOUBLE;
      output.shade_inst.Psi(c,n) = medfate::NA_DOUBLE;
      output.sunlit_inst.Psi(c,n) = medfate::NA_DOUBLE;
      output.plants_inst.dEdP(c,n) = medfate::NA_DOUBLE;
    }
  }


  //Update soil internally (only for next subdaily time steps, and does not affect external soil)
  if(!plantWaterPools) {
    for(int l=0;l<nlayers;l++) {
      //Estimate current soil layer volume, subtract cumulative extraction and update psiSoil
      double theta_l = psi2thetaVanGenuchten_c(VG_n[l], VG_alpha[l], VG_theta_res[l], VG_theta_sat[l], input.psiSoil[l]);
      double water_l = widths[l]*theta_l*(1.0-(rfc[l]/100.0));
      // Rcout<< n << ":"<< l << " "<< " water "<< water_l << " ext: "<< innerSoilExtraction[l];
      water_l -= innerSoilExtraction[l];
      theta_l = water_l/(widths[l]*(1.0-(rfc[l]/100.0)));
      input.psiSoil[l] = theta2psiVanGenuchten_c(VG_n[l], VG_alpha[l], VG_theta_res[l], VG_theta_sat[l], theta_l);
      // Rcout<< " Psi new " << psiSoil[l] << "\n";
      //Update psi soil and soil conductivity in networks
      for(int c=0; c<numCohorts;c++) {
        int cnt = 0;
        for(int l=0;l<nlayers;l++) {
          if(input.layerConnected(c,l)==1) {
            networks[c].PsiSoil[cnt] = input.psiSoil[l];
            networks[c].k_Soil[cnt] = vanGenuchtenConductance_c(input.psiSoil[l],
                                                                networks[c].params.VGrhizo_kmax[cnt],
                                                                VG_n[l], VG_alpha[l]);
            cnt++;
          }
        }
      }
    }
  } else {
    //Estimate current pool soil layer volume, subtract cumulative extraction and update psiSoilM
    for(int c=0;c<numCohorts;c++) {
      for(int l=0;l<nlayers;l++) {
        double theta_l = psi2thetaVanGenuchten_c(VG_n[l], VG_alpha[l], VG_theta_res[l], VG_theta_sat[l], input.psiSoilM(c,l));
        double water_l = widths[l]*theta_l*(1.0-(rfc[l]/100.0));
        // Rcout<< n << ":"<< c << ":"<< l << " "<< " water "<< water_l << " ext: "<< innerSoilExtraction[l];
        if(x.below.poolProportions[c] > 0.0) water_l -= (innerSoilPoolExtraction(c,l)/x.below.poolProportions[c]); //Avoid 0/0
        theta_l = water_l/(widths[l]*(1.0-(rfc[l]/100.0)));
        input.psiSoilM(c,l) = theta2psiVanGenuchten_c(VG_n[l], VG_alpha[l], VG_theta_res[l], VG_theta_sat[l], theta_l);
        // Rcout<< " Psi new " << psiSoilM(c,l) << "\n";
      }
    }
    //Update psi soil and soil conductivity in networks
    for(int c=0;c<numCohorts;c++) {
      const arma::Mat<uint8_t>& layerConnectedCoh = input.layerConnectedPools[c];
      int cnt = 0;
      for(int j = 0;j<numCohorts;j++) {
        for(int l=0;l<nlayers;l++) {
          if(layerConnectedCoh(j,l)==1) {
            networks[c].PsiSoil[cnt] = input.psiSoilM(j,l);
            networks[c].k_Soil[cnt] = vanGenuchtenConductance_c(input.psiSoilM(j,l),
                                                                networks[c].params.VGrhizo_kmax[cnt],
                                                                VG_n[l], VG_alpha[l]);
            // if(c==0) Rcout<< n << ":"<< l << ":"<< cnt << " "<< " psi " <<networks[c].PsiSoil[cnt]<<"\n";
            cnt++;
          }
        }
      }
    }
  }
}
