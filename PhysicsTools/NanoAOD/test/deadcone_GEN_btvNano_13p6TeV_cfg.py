# deadcone_GEN_btvNano_13p6TeV_cfg.py
#
# GEN-only "btvNano": generate Powheg hvq ttbar (dilepton) LHE events from a
# light-weight gridpack (no PDF/scale reweighting), shower them with Pythia8
# using one of the b-quark dead-cone options, and write a NanoAOD with the
# NanoGEN content plus the gen-level part of the BTV custom nano (GenPart with
# BTV pruning, GenCands, GenJetCands, GenFatJetCands; see
# PhysicsTools/NanoAOD/python/btvNanoGEN_cff.py), and GenJet, GenJetAK8,
# SubGenJetAK8, hadron/parton flavour, LHE, PSWeight, ... from NanoGEN.
# The job is set up as by cmsDriver -s LHE,GEN,NANO:@GEN, with the
# customisations customizeNanoGEN and customizeBTVNanoGEN (btvNanoGEN_cff).
#
# Stage-0 skim (stage0=True, default): only events with >= 2 gen e/mu
# (status 1, pt > 15 GeV, |eta| < 2.5) and >= 2 AK4 gen jets (pt > 25 GeV,
# |eta| < 2.5) are written, as in the GEN branch of the students' stage-0 skim
# (skimming/GEN-RunIII2024Summer24NanoAODv15-00452_1_cfg.py). Keeps ~45% of
# the TTto2L2Nu events. The Runs tree (genEventCount, genEventSumw, ...)
# still counts ALL generated events, so the normalisation is unaffected.
#
# Pythia options follow Rivet/TOP/test/runRivetAnalyzer_powheg_deadcone_13p6TeV_cfg.py
# (tune, erd, scale, rb, deadcone, bMass, bTarget).
#
# Dead-cone options (see DeadConeOptions.tex):
#   default   CP5, no hooks
#   massless  5:m0 = 0.001 + MasslessLHEInputHook
#   restore   5:m0 = 0.001 + MasslessLHEInputHook + MassRestorationHook(bMass)
#   reweight  massive b, MasslessBWeightHook(bMass, bTarget), FSR trial
#             over-sampling via a dummy UncertaintyBands variation (mode 7)
#   reweightfull  as reweight, with the ratio of the full massive splitting
#             functions instead of the soft dead-cone factor (mode 7b,
#             fullSplitting=True): no overshoot at the smallest angles
#   dcoff     BDeadConeOffHook (main115 mode 9, recommended): the top-decay
#             b quarks shower with mass bShowerMass (0 = dead cone off; any
#             value 0-10 GeV for a mass scan, one sample per mass) inside the
#             physical-b phase space, and get their mass back before
#             hadronization at fixed direction. No 5:m0 change, no other
#             hooks. Requires erd=off. bMass is not used: the physical mass
#             is that of the LHE b.
#
# Examples:
#   cmsRun deadcone_GEN_btvNano_13p6TeV_cfg.py deadcone=massless maxEvents=100
#   cmsRun deadcone_GEN_btvNano_13p6TeV_cfg.py deadcone=reweight bMass=4.8 bTarget=1.5 \
#          outputName=reweight_1p5_job42.root seed=42 nThreads=4 maxEvents=10000
#   cmsRun deadcone_GEN_btvNano_13p6TeV_cfg.py deadcone=reweightfull bTarget=3 overSampleFSR=10 maxEvents=100
#   cmsRun deadcone_GEN_btvNano_13p6TeV_cfg.py deadcone=dcoff bShowerMass=0 maxEvents=100
#
# For batch/grid jobs: give every job a different seed (also used as the
# luminosity block number) and run every job in its own directory. A given
# seed reproduces the sample exactly only with nThreads=1; with more threads
# the LHE events are identical but the showers depend on the event-to-stream
# assignment. The default gridpack is read from AFS; on sites without AFS,
# ship it with the job and pass gridpack=<path> (relative paths are resolved
# w.r.t. the job directory).

import os
import sys
import importlib
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

options = VarParsing.VarParsing('analysis')
options.register('gridpack', '/afs/cern.ch/work/m/mseidel/public/forDace/hvq_slc7_amd64_gcc10_CMSSW_12_4_8_TTto2L2Nu_powheg-pythia8_noweight.tgz',
                 VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "Powheg gridpack used to generate the LHE events")
options.register('outputName', 'deadcone_btvNanoGEN.root', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "output NanoAOD file name")
options.register('seed', 0, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.int,
                 "random seed for all engines (Powheg, shower, vertex smearing) and lumi block number; 0: random seeds")
options.register('stage0', True, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.bool,
                 "write only events passing the gen-level stage-0 dilepton skim")
options.register('nThreads', 1, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.int,
                 "number of threads")
options.setDefault('maxEvents', 100)
options.register('tune', 'CP5', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "Tune (block pythia8<tune>Settings from Configuration.Generator.MCTunes2017.Pythia<tune>Settings_cfi)")
options.register('erd', 'off', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "early resonance decays (PartonLevel:earlyResDec)")
options.register('scale', '1.0', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "FSR scale (TimeShower:renormMultFac and factorMultFac)")
options.register('rb', '0.855', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "StringZ:rFactB")
options.register('deadcone', 'default', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "b-quark dead cone: default | massless | restore | reweight | reweightfull | dcoff")
options.register('bMass', 4.8, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.float,
                 "b mass for MassRestorationHook / MasslessBWeightHook")
options.register('bTarget', 1.5, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.float,
                 "target dead-cone mass for MasslessBWeightHook (reweight, reweightfull)")
options.register('bShowerMass', 0., VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.float,
                 "b mass in the shower for BDeadConeOffHook (dcoff only), 0-10 GeV")
options.register('overSampleFSR', 100., VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.float,
                 "UncertaintyBands:overSampleFSR (reweight, reweightfull; should exceed (bMass/bTarget)^4, ~105 for bTarget=1.5, max 100)")
options.register('psWeights', False, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.bool,
                 "add the standard CMS Run3 PS weights (not allowed with deadcone=reweight/reweightfull)")
if hasattr(sys, "argv"):
    options.parseArguments()

if options.deadcone not in ('default', 'massless', 'restore', 'reweight', 'reweightfull', 'dcoff'):
    raise ValueError("Unknown deadcone option '%s'" % options.deadcone)
if options.deadcone in ('reweight', 'reweightfull') and options.psWeights:
    # The reweight option relies on its own UncertaintyBands setup (dummy
    # variation + large overSampleFSR); the PS-weight block would override it.
    raise ValueError("psWeights=True is not supported together with deadcone=%s" % options.deadcone)

if options.maxEvents <= 0:
    raise ValueError("maxEvents must be > 0 (number of events to generate)")
# run_generic_tarball_cvmfs.sh untars the gridpack from a work directory
gridpack = os.path.abspath(options.gridpack)
if not os.path.isfile(gridpack):
    raise IOError("Gridpack not found: %s" % gridpack)

print(options)

from Configuration.Eras.Era_Run3_2023_cff import Run3_2023
process = cms.Process('GENNANO', Run3_2023)

process.load('Configuration.StandardSequences.Services_cff')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('SimGeneral.MixingModule.mixNoPU_cfi')
process.load('Configuration.StandardSequences.Generator_cff')
process.load('IOMC.EventVertexGenerators.VtxSmearedRealistic25ns13p6TeVEarly2023Collision_cfi')
process.load('GeneratorInterface.Core.genFilterSummary_cff')
process.load('PhysicsTools.NanoAOD.nanogen_cff')
process.load('Configuration.StandardSequences.EndOfProcess_cff')

process.MessageLogger.cerr.FwkReport.reportEvery = max(1, options.maxEvents // 100)
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents))
process.options.numberOfThreads = options.nThreads
process.options.numberOfStreams = 0
process.options.numberOfConcurrentLuminosityBlocks = 1

process.source = cms.Source("EmptySource",
    firstLuminosityBlock=cms.untracked.uint32(max(1, options.seed)),
)

# ---------------------------------------------------------------------------
# LHE: Powheg hvq ttbar -> 2l2nu, 13.6 TeV, no reweighting
# ---------------------------------------------------------------------------
process.externalLHEProducer = cms.EDProducer("ExternalLHEProducer",
    args=cms.vstring(gridpack),
    nEvents=cms.untracked.uint32(options.maxEvents),
    numberOfParameters=cms.uint32(1),
    outputFile=cms.string('cmsgrid_final.lhe'),
    generateConcurrently=cms.untracked.bool(False),
    scriptName=cms.FileInPath('GeneratorInterface/LHEInterface/data/run_generic_tarball_cvmfs.sh'),
)

# ---------------------------------------------------------------------------
# Generator: Powheg ttbar LHE + Pythia8 with dead-cone hooks
# ---------------------------------------------------------------------------
from Configuration.Generator.Pythia8CommonSettings_cfi import *
tuneBlock = getattr(importlib.import_module('Configuration.Generator.MCTunes2017.Pythia%sSettings_cfi' % options.tune),
                    'pythia8%sSettingsBlock' % options.tune)
from Configuration.Generator.Pythia8PowhegEmissionVetoSettings_cfi import *
from Configuration.Generator.PSweightsPythia.PythiaPSweightsSettings_cfi import *

deadConeSettings = []
deadConeHooks = []
if options.deadcone in ('massless', 'restore'):
    # 0.001 rather than 0.0: exactly massless b triggers a NaN in the
    # NNPDF31 LHAPDF grid ("Unphysical x given: -nan"), see DeadConeOptions.tex
    deadConeSettings += ['5:m0 = 0.001']
    deadConeHooks.append(cms.PSet(pluginName=cms.string('MasslessLHEInputHook')))
if options.deadcone == 'restore':
    deadConeHooks.append(cms.PSet(
        pluginName=cms.string('MassRestorationHook'),
        bMass=cms.double(options.bMass),
    ))
if options.deadcone in ('reweight', 'reweightfull'):
    # Dummy (no-op) FSR variation to activate the delayed-acceptance path in
    # SimpleTimeShower, plus enough trial over-sampling for the hook weight.
    deadConeSettings += [
        'UncertaintyBands:doVariations = on',
        'UncertaintyBands:List = {dummy fsr:muRfac=1.0}',
        'UncertaintyBands:overSampleFSR = %g' % options.overSampleFSR,
    ]
    deadConeHooks.append(cms.PSet(
        pluginName=cms.string('MasslessBWeightHook'),
        bMass=cms.double(options.bMass),
        bTarget=cms.double(options.bTarget),
        fullSplitting=cms.bool(options.deadcone == 'reweightfull'),
    ))

if options.deadcone == 'dcoff':
    if options.erd != 'off':
        raise ValueError("deadcone=dcoff requires erd=off (b mass restored after the resonance showers)")
    deadConeHooks.append(cms.PSet(
        pluginName=cms.string('BDeadConeOffHook'),
        bShowerMass=cms.double(options.bShowerMass),
        physicalPhaseSpace=cms.bool(True),
    ))

parameterSets = ['pythia8CommonSettings', 'pythia8PowhegEmissionVetoSettings', 'pythia8%sSettings' % options.tune]
if options.psWeights:
    parameterSets.append('pythia8PSweightsSettings')
parameterSets.append('processParameters')
if deadConeSettings:  # an empty vstring block crashes gen::ParameterCollector
    parameterSets.append('deadConeSettings')

process.generator = cms.EDFilter("Pythia8ConcurrentHadronizerFilter",
    maxEventsToPrint=cms.untracked.int32(1),
    pythiaPylistVerbosity=cms.untracked.int32(1),
    filterEfficiency=cms.untracked.double(1.0),
    pythiaHepMCVerbosity=cms.untracked.bool(False),
    comEnergy=cms.double(13600.),
    PythiaParameters=cms.PSet(
        pythia8CommonSettingsBlock,
        tuneBlock,
        pythia8PowhegEmissionVetoSettingsBlock,
        pythia8PSweightsSettingsBlock,
        processParameters=cms.vstring(
            'POWHEG:nFinal = 2',
            'TimeShower:mMaxGamma = 1.0',
            '6:m0 = 172.5',
            'PartonLevel:earlyResDec = %s' % options.erd,
            'TimeShower:renormMultFac = %s' % options.scale,
            'TimeShower:factorMultFac = %s' % options.scale,
            'StringZ:rFactB = %s' % options.rb,
        ),
        deadConeSettings=cms.vstring(*deadConeSettings),
        parameterSets=cms.vstring(*parameterSets),
    ),
)
if deadConeHooks:
    process.generator.UserCustomization = cms.VPSet(*deadConeHooks)

process.ProductionFilterSequence = cms.Sequence(process.generator)

from IOMC.RandomEngine.RandomServiceHelper import RandomNumberServiceHelper
randSvc = RandomNumberServiceHelper(process.RandomNumberGeneratorService)
if options.seed > 0:
    randSvc.resetSeeds(options.seed)  # reproducible
else:
    randSvc.populate()

# ---------------------------------------------------------------------------
# Stage-0 gen skim: same cuts as stage0GenSequence of the students' NanoAOD
# config (skimming/GEN-RunIII2024Summer24NanoAODv15-00452_1_cfg.py), on the
# GEN collections instead of the MiniAOD ones (stage0=True): >= 2 e/mu (status 1,
# pt > 15 GeV, |eta| < 2.5) and >= 2 AK4 gen jets (pt > 25 GeV, |eta| < 2.5).
# ---------------------------------------------------------------------------
process.stage0GenLeptons = cms.EDFilter("CandViewSelector",
    src=cms.InputTag("genParticles"),
    cut=cms.string("status == 1 && pt > 15 && abs(eta) < 2.5 && (abs(pdgId) == 11 || abs(pdgId) == 13)"),
)
process.stage0AtLeastTwoGenLeptons = cms.EDFilter("CandViewCountFilter",
    src=cms.InputTag("stage0GenLeptons"),
    minNumber=cms.uint32(2),
)
process.stage0GenJets = cms.EDFilter("CandViewSelector",
    src=cms.InputTag("ak4GenJetsNoNu"),
    cut=cms.string("pt > 25 && abs(eta) < 2.5"),
)
process.stage0AtLeastTwoGenJets = cms.EDFilter("CandViewCountFilter",
    src=cms.InputTag("stage0GenJets"),
    minNumber=cms.uint32(2),
)
process.stage0GenSequence = cms.Sequence(
    process.stage0GenLeptons
    * process.stage0AtLeastTwoGenLeptons
    * process.stage0GenJets
    * process.stage0AtLeastTwoGenJets
)

# ---------------------------------------------------------------------------
# Output, paths and schedule (as produced by cmsDriver -s LHE,GEN,NANO:@GEN)
# ---------------------------------------------------------------------------
process.NANOAODSIMoutput = cms.OutputModule("NanoAODOutputModule",
    SelectEvents=cms.untracked.PSet(SelectEvents=cms.vstring('stage0_step' if options.stage0 else 'generation_step')),
    compressionAlgorithm=cms.untracked.string('LZMA'),
    compressionLevel=cms.untracked.int32(9),
    dataset=cms.untracked.PSet(
        dataTier=cms.untracked.string('NANOAODSIM'),
        filterName=cms.untracked.string(''),
    ),
    fileName=cms.untracked.string(options.outputName),
    outputCommands=cms.untracked.vstring(*process.NANOAODSIMEventContent.outputCommands),
)

process.genstepfilter.triggerConditions = cms.vstring("generation_step")

process.lhe_step = cms.Path(process.externalLHEProducer)
process.generation_step = cms.Path(process.pgen)
process.nanoAOD_step = cms.Path(process.nanogenSequence)  # unfiltered: genWeightsTable sums all events
process.stage0_step = cms.Path(process.stage0GenSequence)
process.genfiltersummary_step = cms.EndPath(process.genFilterSummary)
process.endjob_step = cms.EndPath(process.endOfProcess)
process.NANOAODSIMoutput_step = cms.EndPath(process.NANOAODSIMoutput)
process.schedule = cms.Schedule(process.lhe_step, process.generation_step, process.genfiltersummary_step, process.nanoAOD_step)
if options.stage0:
    process.schedule.append(process.stage0_step)
process.schedule.extend([process.endjob_step, process.NANOAODSIMoutput_step])

from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

for path in process.paths:
    if path in ['lhe_step']:
        continue
    getattr(process, path).insert(0, process.ProductionFilterSequence)

# NanoGEN + gen-level BTV content
from PhysicsTools.NanoAOD.nanogen_cff import customizeNanoGEN
process = customizeNanoGEN(process)
from PhysicsTools.NanoAOD.btvNanoGEN_cff import customizeBTVNanoGEN
process = customizeBTVNanoGEN(process)

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
