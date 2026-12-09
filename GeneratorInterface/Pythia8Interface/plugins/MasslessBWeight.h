// MasslessBWeight.h
//
// CMSSW integration of the MasslessBWeightHook developed for the standalone
// Pythia8 main115.cc example that softens the b-quark dead cone.
//
// The b is kept massive in the shower, but the emission probability is
// reweighted so that the dead cone is effectively shifted from the nominal
// b mass (mB) to a smaller target mass (mTgt). The reweighting factor is
//
//     W = ((theta^2 + theta0^2) / (theta^2 + thetaTgt^2))^2
//
// where theta is the emission angle, theta0 = mB / E (nominal dead-cone
// angle) and thetaTgt = mTgt / E (target dead-cone angle). This shifts
// the dead cone from the nominal mass to the target mass, partially
// softening the dead cone for 0 < mTgt < mB (e.g. mTgt = mB/2 gives
// roughly half the dead-cone angle).
//
// To be used together with the Pythia settings
//     UncertaintyBands:doVariations  = on
//     UncertaintyBands:List           = { dummy fsr:muRfac=1.0 }
//     UncertaintyBands:overSampleFSR  = 10.0
// so that the "delayed acceptance" path in SimpleTimeShower::pTnext() is
// active, the trial is over-sampled, and the physical accept probability
// (including the dead cone) is stored in dip.pAccept. The enhanceEmission
// hook then multiplies this by W to give the reweighted accept probability.
//
// The nominal b mass and the target mass are configurable via the
// ParameterSet entries "bMass" (default 4.8 GeV) and "bTarget" (default 1.5
// GeV, the charm quark mass, shifting the dead cone from the b to the c
// scale). With overSampleFSR = 100, the worst-case weight is W ~ 55,
// safely below 100.
//
// Mode 7b (ParameterSet entry "fullSplitting", default false): instead of
// the soft dead-cone factor W above, use the ratio of the full
// quasi-collinear massive q -> q g splitting functions (Catani, Dittmaier,
// Trocsanyi) for the target mass and the actual b mass, at the same
// (pT, z) of the emission:
//
//     dP ~ dpT2 dz / D * [ (1+z^2)/(1-z) - 2 z (1-z) m^2 / D ],
//     D  = pT2 + (1-z)^2 m^2 = z (1-z) ((p_b + p_g)^2 - m^2),
//
// with z = E_b / (E_b + E_g). Its soft limit (z -> 1) is W. The soft W
// over-weights harder gluons inside the dead cone by ~(mB/mTgt)^2, which
// makes mode 7 overshoot the light-b shower (BDeadConeOffHook) at the
// smallest angles; mode 7b removes that overshoot but undershoots by
// 10-15 % in the dead-cone band (b_deadcone_note.tex, section "Why mode 7
// overshoots at small angles"). The full ratio is never larger than W.
//
// The hook warns if the weight exceeds the oversampling factor, since in
// that case the trial over-sampling is insufficient and the shower
// efficiency drops (consider increasing overSampleFSR or raising mTgt).

#ifndef GeneratorInterface_Pythia8Interface_MasslessBWeight_h
#define GeneratorInterface_Pythia8Interface_MasslessBWeight_h

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/PluginManager/interface/PluginFactory.h"
#include "Pythia8/Pythia.h"
#include <memory>
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

class MasslessBWeightHook : public Pythia8::UserHooks {
public:
  MasslessBWeightHook(const edm::ParameterSet& iConfig);
  ~MasslessBWeightHook() override {}

  // Tell Pythia we want to enhance trial emissions.
  bool canEnhanceEmission() override { return true; }
  // The core reweighting logic. iRad, iRec, iEmt are indices in workEvent.
  double enhanceEmission(int beamKind, int iRad, int iRec, int iEmt) override;

private:
  double mB;    // nominal b mass (e.g. 4.8 GeV)
  double mTgt; // target b mass (e.g. 2.7 GeV, half nominal)
  bool fullSplitting;  // mode 7b: full massive splitting-function ratio
};

REGISTER_USERHOOK(MasslessBWeightHook);
#endif
