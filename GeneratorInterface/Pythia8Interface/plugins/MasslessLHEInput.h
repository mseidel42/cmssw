#ifndef GeneratorInterface_Pythia8Interface_MasslessLHEInput_h
#define GeneratorInterface_Pythia8Interface_MasslessLHEInput_h

// MasslessLHEInput.h
//
// CMSSW hook that massless-izes the b quarks coming from the LHE-input event
// record before the shower runs, so that the FSR shower sees no dead cone for
// them.
//
// Why this is needed:
// The Pythia setting "5:m0 = 0.0" only sets the *default* b mass used when a
// new b quark is created (e.g. by g -> bb inside the shower). It does NOT
// affect b quarks that are already in the event record from the LHE, which
// carry the mass that Powheg (or another ME generator) wrote into the LHE.
// Those b quarks are then showered with their LHE mass, i.e. with an active
// dead cone. To genuinely switch off the dead cone when showering massive
// LHE-input b quarks, this hook additionally massless-izes the final-state
// b quarks at the process level (after the LHE is read, before the shower).
//
// Top-mass preservation:
// When the b quark comes from a resonance decay (e.g. t -> b W in a Powheg
// LHE file with full spin-correlated top decays), the hook rescales all the
// resonance daughters by a common factor alpha in the resonance rest frame.
// alpha is chosen so that (i) the b becomes massless (E_b' = alpha |p_b|) and
// (ii) the total energy of the daughters equals the resonance mass. This
// preserves the resonance (top) mass exactly. For the two-body t -> b W case
// the formula reduces to the standard two-body kinematics with m_b = 0; for
// multi-body decays (e.g. bb4l-style top -> b W g) the uniform-rescaling
// approach is a reasonable approximation that preserves the resonance mass
// and the directions of all decay products.
//
// Descendant propagation:
// When a resonance daughter is itself a resonance that has already been
// decayed in the LHE (e.g. the W from t -> b W, with W -> l nu or
// W -> q qbar already in the LHE), the daughter's 4-momentum change must
// also be propagated to ALL of the daughter's descendants, otherwise
// momentum conservation is broken inside the daughter's decay and the
// Powheg-matched shower may produce NaN values in PDF/pT evaluations
// (observed as the "Unphysical x given: -nan" runtime error). This is
// done by applying the Lorentz boost T = bst(pDaughter_orig,
// pDaughter_new) recursively to every descendant of the rescaled
// daughter. Because T is a Lorentz transformation, it preserves the
// "resonance = sum of its descendants" relation at every level of the
// decay tree.
//
// For b quarks that are not from a resonance decay (e.g. b-initiated hard
// processes in the 5FS, or b from g -> bb in the ME), the hook simply
// preserves the 3-momentum, sets E = |p|, and sets the stored mass to 0.
//
// Incoming b quarks are NOT modified -- changing their 4-momentum would
// distort the hard ME PDF kinematics. (Incoming b's have negative status and
// are not "final", so they are automatically excluded by the isFinal()
// check.)
//
// To be used together with "5:m0 = 0.001" (not 0, which gives NaNs in the
// Powheg-matched shower), e.g.
//   generator.PythiaParameters.processParameters.append("5:m0 = 0.001")
//   generator.UserCustomization = cms.VPSet(cms.PSet(pluginName = cms.string("MasslessLHEInputHook")))
// For the dead cone off with the physical b mass in hadronization, use
// BDeadConeOffHook instead.

#include "Pythia8/Pythia.h"

namespace edm {
  class ParameterSet;
}

class MasslessLHEInputHook : public Pythia8::UserHooks {
public:
  explicit MasslessLHEInputHook(const edm::ParameterSet&) {}

  // Veto at the process level, after the LHE is read and before the shower.
  bool canVetoProcessLevel() override { return true; }
  bool doVetoProcessLevel(Pythia8::Event& event) override;
};

#endif
