#ifndef GeneratorInterface_Pythia8Interface_BDeadConeOff_h
#define GeneratorInterface_Pythia8Interface_BDeadConeOff_h

// BDeadConeOff.h
//
// CMSSW integration of the BDeadConeOffHook of the standalone Pythia8
// examples/main115.h (main115 mode 9, "option A" in DeadConeOptions /
// b_deadcone_note.tex): the b quarks from top decays shower with mass
// bShowerMass (0 by default, any value up to ~10 GeV for a mass scan), so
// that their radiation pattern has the dead cone of that mass, while the
// physical b mass is kept for everything else, in particular hadronization.
//
// 1. Process level (doVetoProcessLevel): each t -> b W decay is redone with
//    a b of mass bShowerMass. The (b, W) pair is shifted in the top rest
//    frame, keeping the top four-momentum and the W mass, and the W decay
//    products are boosted along. Works for Pythia-internal top decays and
//    for decays already present in the LHE (e.g. Powheg hvq).
// 2. Shower (doVetoFSREmission, if physicalPhaseSpace): emissions in which
//    such a b radiates or recoils are vetoed if they lie outside the phase
//    space with a physical b, so the b never loses more energy than a
//    physical b could. A veto is equivalent to a rejected trial in the veto
//    algorithm (and does not affect the PS-weight bookkeeping).
// 3. After all showers, before hadronization (doReconnectResonanceSystems):
//    the b mass is restored at fixed b direction; the four-momentum change
//    is absorbed by boosting the decay system of the W from the same top.
//    The gluons of the b jet are not touched. Fallbacks: shift of the
//    (b, W system) pair; shift with the parton of the same top decay giving
//    the largest pair mass; else the parton level is redone. All counted.
// Other b quarks (g -> b bbar, ISR, MPI) keep the physical mass.
//
// Do NOT combine with "5:m0 = 0", MasslessLHEInputHook or
// MassRestorationHook: this hook replaces all of them.
//
// Requirements:
// - PartonLevel:earlyResDec = off (the default); checked at initialization.
// - No other user hook that uses doReconnectResonanceSystems (the
//   UserHooksVector stops at the first hook that returns true).
// - Only standard UserHooks are used, so any Pythia 8.3 works.
//
// UserCustomization parameters:
//   bShowerMass        (double, default 0.)   b mass in the shower
//   physicalPhaseSpace (bool,   default true) veto emissions outside the
//                                             physical-b phase space
//   bMass              (double, optional)     physical b mass to restore;
//                       default: the mass of the top-decay b in the process
//                       record (the LHE mass for LHE input, else 5:m0), i.e.
//                       the mass nominal Pythia would shower with.
// With bShowerMass equal to the physical mass the hook does nothing.

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/PluginManager/interface/PluginFactory.h"
#include "Pythia8/Pythia.h"
#include <memory>
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

class BDeadConeOffHook : public Pythia8::UserHooks {
public:
  BDeadConeOffHook(const edm::ParameterSet& iConfig);
  ~BDeadConeOffHook() override;

  bool initAfterBeams() override;

  // 1. Light b quarks in the top decays.
  bool canVetoProcessLevel() override { return true; }
  bool doVetoProcessLevel(Pythia8::Event& process) override;

  // 2. Veto emissions outside the phase space with a physical b.
  bool canVetoFSREmission() override { return usePhysPS_; }
  bool doVetoFSREmission(int sizeOld, const Pythia8::Event& event, int iSys, bool inResonance) override;

  // 3. Restore the b mass after all showers, before hadronization.
  bool canReconnectResonanceSystems() override { return true; }
  bool doReconnectResonanceSystems(int oldSizeEvt, Pythia8::Event& event) override;

private:
  bool isLightB(const Pythia8::Particle& p) const;
  bool passPhysicalPS(
      bool radIsB, bool recIsB, double pT2, double z, double m2DipNow, double mRadNow, double m2RecNow);
  bool restoreAll(Pythia8::Event& event);
  int findW(const Pythia8::Event& event, int iB, std::vector<int>& iFinal) const;
  void boostW(Pythia8::Event& event, int iW, const Pythia8::Vec4& pOld, const Pythia8::Vec4& pNew) const;
  bool restoreFixedDirection(Pythia8::Event& event, int iB);
  bool restorePairShift(Pythia8::Event& event, int iB);
  bool restoreMaxMassPartner(Pythia8::Event& event, int iB);

  double mLight_;
  bool usePhysPS_;
  double mPhysIn_;          // configured physical mass, < 0 if not given
  double mPhys_ = 4.8;      // physical mass of the current event
  bool active_ = false;     // light b quarks in the current event
  long nEvent_ = 0, nShift_ = 0, nShiftFail_ = 0, nTrialRad_ = 0, nRejectRad_ = 0, nTrialRec_ = 0,
       nRejectRec_ = 0, nRestore_ = 0, nPairShift_ = 0, nMaxMass_ = 0, nFail_ = 0, nSkipIncoming_ = 0;
  double sumDeltaE_ = 0.;
};

REGISTER_USERHOOK(BDeadConeOffHook);
#endif
