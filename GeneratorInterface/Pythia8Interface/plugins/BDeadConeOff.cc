// BDeadConeOff.cc
//
// Implementation of the BDeadConeOffHook, see BDeadConeOff.h. The logic
// mirrors BDeadConeOffHook in the standalone Pythia8 examples/main115.h.
// (The file name must not contain "Hook": the BuildFile compiles *Hook*.cc
// into the hadronizer libraries as well, which would register the plugin
// twice.)

#include "BDeadConeOff.h"

#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

#include <algorithm>
#include <cmath>

using namespace Pythia8;

namespace {

  // Is the trial (pT2, z) inside the phase space of a dipole of mass
  // squared m2Dip with radiator mass mRad and recoiler mass mRec?
  // (Same checks as in SimpleTimeShower::pT2nextQCD and branch.)
  bool dipolePassPS(double pT2, double z, double m2Dip, double mRad, double mRec) {
    if (z <= 0. || z >= 1. || m2Dip <= pow2(mRad + mRec))
      return false;
    double m2DipCorr = pow2(std::sqrt(m2Dip) - mRec) - pow2(mRad);
    if (m2DipCorr <= 4. * pT2)
      return false;
    double zMin = 0.5 - sqrtpos(0.25 - pT2 / m2DipCorr);
    if (zMin < 1e-8)
      zMin = pT2 / m2DipCorr;
    double m2 = pow2(mRad) + pT2 / (z * (1. - z));
    return z > zMin && z < 1. - zMin && m2 * m2Dip < z * (1. - z) * pow2(m2Dip + m2 - pow2(mRec));
  }

}  // namespace

BDeadConeOffHook::BDeadConeOffHook(const edm::ParameterSet& iConfig)
    : mLight_(iConfig.getParameter<double>("bShowerMass")),
      usePhysPS_(iConfig.getParameter<bool>("physicalPhaseSpace")) {
  if (mLight_ < 0.)
    throw cms::Exception("BDeadConeOffHook") << "bShowerMass must not be negative, got " << mLight_;
}

BDeadConeOffHook::~BDeadConeOffHook() {
  edm::LogPrint("BDeadConeOffHook") << "BDeadConeOffHook (bShowerMass = " << mLight_ << " GeV"
                                    << (usePhysPS_ ? ", physical-b phase space" : "") << "), " << nEvent_ << " events\n"
                                    << "   b quarks made light in top decays " << nShift_ << ", failed " << nShiftFail_
                                    << "\n"
                                    << "   trials with light b as radiator " << nTrialRad_
                                    << ", rejected outside physical phase space " << nRejectRad_ << "\n"
                                    << "   trials with light b as recoiler " << nTrialRec_
                                    << ", rejected outside physical phase space " << nRejectRec_
                                    << " (incoming recoiler, not checked " << nSkipIncoming_ << ")\n"
                                    << "   mass restorations " << nRestore_ << ": at fixed direction "
                                    << nRestore_ - nPairShift_ - nMaxMass_ - nFail_ << ", by pair shift with W system "
                                    << nPairShift_ << ", with max-mass partner " << nMaxMass_
                                    << ", failed (parton level redone) " << nFail_ << "\n"
                                    << "   mean |Delta E| of restored b "
                                    << sumDeltaE_ / std::max(1L, nRestore_ - nFail_) << " GeV";
}

bool BDeadConeOffHook::initAfterBeams() {
  if (settingsPtr->flag("PartonLevel:earlyResDec"))
    throw cms::Exception("BDeadConeOffHook")
        << "requires PartonLevel:earlyResDec = off: the b mass is restored in "
           "doReconnectResonanceSystems, which is only called for late resonance decays.";
  return true;
}

bool BDeadConeOffHook::doVetoProcessLevel(Event& process) {
  ++nEvent_;
  active_ = false;
  // Physical mass of this event: that of the first top-decay b.
  mPhys_ = particleDataPtr->m0(5);
  bool foundB = false;
  for (int iT = 0; iT < process.size(); ++iT) {
    if (process[iT].idAbs() != 6 || process[iT].status() > 0)
      continue;
    int iB = -1, iW = -1;
    for (int iD : process[iT].daughterList()) {
      if (process[iD].idAbs() == 5)
        iB = iD;
      if (process[iD].idAbs() == 24)
        iW = iD;
    }
    if (iB < 0 || iW < 0)
      continue;
    if (!foundB) {
      mPhys_ = process[iB].m();
      foundB = true;
    }
    if (std::abs(mLight_ - mPhys_) < 1e-6)
      return false;  // shower mass = physical mass: nothing to do
    Vec4 pB = process[iB].p(), pW = process[iW].p();
    if (!pShift(pB, pW, mLight_, process[iW].m())) {
      ++nShiftFail_;
      continue;
    }
    RotBstMatrix M;
    M.bst(process[iW].p(), pW);
    for (int iD : process[iW].daughterListRecursive())
      process[iD].rotbst(M);
    process[iW].p(pW);
    process[iB].p(pB);
    process[iB].m(mLight_);
    active_ = true;
    ++nShift_;
  }
  return false;
}

bool BDeadConeOffHook::isLightB(const Particle& p) const {
  return active_ && p.idAbs() == 5 && std::abs(p.m() - mLight_) < 1e-6;
}

// SimpleTimeShower::branch appends the new radiator, emission and recoiler
// in this order (for local recoil).
bool BDeadConeOffHook::doVetoFSREmission(int sizeOld, const Event& event, int, bool) {
  if (!active_ || event.size() - sizeOld < 3)
    return false;
  const Particle& rad = event[sizeOld];
  const Particle& emt = event[sizeOld + 1];
  const Particle& rec = event[sizeOld + 2];
  bool radIsB = isLightB(rad);
  bool recIsB = rec.isFinal() && isLightB(rec);
  if (!radIsB && !recIsB)
    return false;
  // Dipoles to an incoming recoiler are not expected for these b quarks.
  if (!rec.isFinal()) {
    ++nSkipIncoming_;
    return false;
  }
  // Reconstruct the trial in the dipole rest frame. The branching sets
  // emt = (1 - r) emt0 and rad = rad0 + r emt0, r = m2Rad / m2, where emt0
  // carries the energy fraction 1 - z of the radiator + emission.
  Vec4 pDip = rad.p() + emt.p() + rec.p();
  RotBstMatrix toDip;
  toDip.bstback(pDip);
  Vec4 pRad = rad.p(), pEmt = emt.p();
  pRad.rotbst(toDip);
  pEmt.rotbst(toDip);
  double m2 = (pRad + pEmt).m2Calc();
  double m2Rad = pow2(rad.m());
  double z = 1. - pEmt.e() / ((1. - m2Rad / m2) * (pRad + pEmt).e());
  double pT2 = z * (1. - z) * (m2 - m2Rad);
  return !passPhysicalPS(radIsB, recIsB, pT2, z, pDip.m2Calc(), rad.m(), rec.m2());
}

// Is the trial (pT2, z) in a dipole of mass squared m2DipNow, with actual
// radiator mass mRadNow and recoiler mass squared m2RecNow, inside the
// phase space when the light b (radiator and/or recoiler) is physical?
// The dipole mass is corrected for the physical mass at fixed 2 pRad.pRec.
bool BDeadConeOffHook::passPhysicalPS(
    bool radIsB, bool recIsB, double pT2, double z, double m2DipNow, double mRadNow, double m2RecNow) {
  ++(radIsB ? nTrialRad_ : nTrialRec_);
  double dm2 = pow2(mPhys_) - pow2(mLight_);
  double mRad = radIsB ? mPhys_ : mRadNow;
  double mRec = recIsB ? mPhys_ : std::sqrt(std::max(0., m2RecNow));
  double m2Dip = m2DipNow + (radIsB ? dm2 : 0.) + (recIsB ? dm2 : 0.);
  if (dipolePassPS(pT2, z, m2Dip, mRad, mRec))
    return true;
  ++(radIsB ? nRejectRad_ : nRejectRec_);
  return false;
}

bool BDeadConeOffHook::doReconnectResonanceSystems(int, Event& event) { return active_ ? restoreAll(event) : true; }

// Restore the mass of all light b quarks; false if one fails.
bool BDeadConeOffHook::restoreAll(Event& event) {
  for (int iB = 0; iB < event.size(); ++iB) {
    if (!event[iB].isFinal() || !isLightB(event[iB]))
      continue;
    ++nRestore_;
    if (restoreFixedDirection(event, iB))
      continue;
    if (restorePairShift(event, iB)) {
      ++nPairShift_;
      continue;
    }
    if (restoreMaxMassPartner(event, iB)) {
      ++nMaxMass_;
      continue;
    }
    ++nFail_;
    return false;
  }
  return true;
}

// W boson from the same top decay as the b at iB, and the final particles
// of its decay system.
int BDeadConeOffHook::findW(const Event& event, int iB, std::vector<int>& iFinal) const {
  int iT = event[iB].mother1();
  while (iT > 0 && event[iT].idAbs() != 6)
    iT = event[iT].mother1();
  if (iT <= 0)
    return -1;
  int iW = -1;
  for (int iD : event[iT].daughterList())
    if (event[iD].idAbs() == 24)
      iW = event[iD].iBotCopyId();
  if (iW < 0)
    return -1;
  iFinal.clear();
  for (int iD : event[iW].daughterListRecursive())
    if (event[iD].isFinal())
      iFinal.push_back(iD);
  return iFinal.empty() ? -1 : iW;
}

// Boost the W decay system (and the W entries) from pOld to pNew.
void BDeadConeOffHook::boostW(Event& event, int iW, const Vec4& pOld, const Vec4& pNew) const {
  RotBstMatrix M;
  M.bst(pOld, pNew);
  for (int iD : event[iW].daughterListRecursive())
    event[iD].rotbst(M);
  event[iW].rotbst(M);
}

// Restore the b mass at fixed b direction, the W system absorbing the
// recoil: solve (P - pB')^2 = mW^2 for pB' = a nHat, P = pB + pW.
bool BDeadConeOffHook::restoreFixedDirection(Event& event, int iB) {
  std::vector<int> iFinal;
  int iW = findW(event, iB, iFinal);
  if (iW < 0)
    return false;
  Vec4 pWsys;
  for (int i : iFinal)
    pWsys += event[i].p();
  double m2W = pWsys.m2Calc();
  Vec4 pB = event[iB].p();
  Vec4 pTot = pB + pWsys;
  Vec4 nHat = pB / pB.pAbs();
  double eP = pTot.e();
  double k = pTot.px() * nHat.px() + pTot.py() * nHat.py() + pTot.pz() * nHat.pz();
  double c = 0.5 * (pTot.m2Calc() + pow2(mPhys_) - m2W);
  double aQ = eP * eP - k * k;
  double disc = pow2(c * k) - aQ * (eP * eP * pow2(mPhys_) - c * c);
  if (aQ <= 0. || disc < 0.)
    return false;
  // Of the roots, take the valid one closest to the current momentum.
  double aBest = -1.;
  for (double sgn : {1., -1.}) {
    double a = (c * k + sgn * std::sqrt(disc)) / aQ;
    if (a <= 0. || c + a * k < 0.)
      continue;
    if (aBest < 0. || std::abs(a - pB.pAbs()) < std::abs(aBest - pB.pAbs()))
      aBest = a;
  }
  if (aBest < 0.)
    return false;
  Vec4 pBnew(aBest * nHat.px(), aBest * nHat.py(), aBest * nHat.pz(), std::sqrt(pow2(aBest) + pow2(mPhys_)));
  Vec4 pWnew = pTot - pBnew;
  if (pWnew.e() <= 0. || std::abs(pWnew.mCalc() - std::sqrt(m2W)) > 1e-3)
    return false;
  boostW(event, iW, pWsys, pWnew);
  sumDeltaE_ += std::abs(pBnew.e() - pB.e());
  event[iB].p(pBnew);
  event[iB].m(mPhys_);
  return true;
}

// Fallback: shift the (b, W system) pair in its rest frame.
bool BDeadConeOffHook::restorePairShift(Event& event, int iB) {
  std::vector<int> iFinal;
  int iW = findW(event, iB, iFinal);
  if (iW < 0)
    return false;
  Vec4 pWsys;
  for (int i : iFinal)
    pWsys += event[i].p();
  Vec4 pB = event[iB].p(), pWnew = pWsys;
  if (!pShift(pB, pWnew, mPhys_, pWsys.mCalc()))
    return false;
  boostW(event, iW, pWsys, pWnew);
  sumDeltaE_ += std::abs(pB.e() - event[iB].e());
  event[iB].p(pB);
  event[iB].m(mPhys_);
  return true;
}

// Last resort: shift the b together with the final parton from the same
// top decay that gives the largest pair mass.
bool BDeadConeOffHook::restoreMaxMassPartner(Event& event, int iB) {
  int iT = event[iB].mother1();
  while (iT > 0 && event[iT].idAbs() != 6)
    iT = event[iT].mother1();
  if (iT <= 0)
    return false;
  int iP = -1;
  double m2Max = 0.;
  for (int i : event[iT].daughterListRecursive()) {
    if (!event[i].isFinal() || i == iB)
      continue;
    double m2 = (event[iB].p() + event[i].p()).m2Calc();
    if (m2 > m2Max) {
      m2Max = m2;
      iP = i;
    }
  }
  if (iP < 0)
    return false;
  Vec4 pB = event[iB].p(), pP = event[iP].p();
  if (!pShift(pB, pP, mPhys_, event[iP].m()))
    return false;
  sumDeltaE_ += std::abs(pB.e() - event[iB].e());
  event[iB].p(pB);
  event[iB].m(mPhys_);
  event[iP].p(pP);
  return true;
}

REGISTER_USERHOOK(BDeadConeOffHook);
