# herwig_GEN_btvNano_13p6TeV_cfg.py
#
# GEN-only "btvNano" with Herwig7: the same Powheg hvq ttbar (dilepton) LHE
# events as deadcone_GEN_btvNano_13p6TeV_cfg.py, showered and hadronized with
# Herwig7 (angular-ordered shower, cluster hadronization) using the CMS
# Powheg+Herwig7 setup of Configuration/Generator/python/TT_13TeV_Pow_Herwig7_cff.py
# (CH3 tune). Output content (NANO part from
# PhysicsTools/NanoAOD/python/btvNanoGEN_cff.py), stage-0 skim and job options
# are identical to the Pythia8 config.
#
# The Pythia8 dead-cone hooks do not apply here: Herwig's shower treats the
# b mass (and hence the dead cone) with its own quasi-collinear splitting
# kernels.
#
# Examples:
#   cmsRun herwig_GEN_btvNano_13p6TeV_cfg.py maxEvents=100
#   cmsRun herwig_GEN_btvNano_13p6TeV_cfg.py seed=42 maxEvents=10000 outputName=herwig_job42.root
#
# For batch/grid jobs: give every job a different seed and run every job in
# its own directory (Herwig reads cmsgrid_final.lhe and writes its run files
# in the current directory). The Herwig7 hadronizer runs single-threaded;
# nThreads > 1 only parallelises the rest of the job.

import os
import sys
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

options = VarParsing.VarParsing('analysis')
options.register('gridpack', '/afs/cern.ch/work/m/mseidel/public/forDace/hvq_slc7_amd64_gcc10_CMSSW_12_4_8_TTto2L2Nu_powheg-pythia8_noweight.tgz',
                 VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "Powheg gridpack used to generate the LHE events")
options.register('outputName', 'herwig_btvNanoGEN.root', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "output NanoAOD file name")
options.register('seed', 0, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.int,
                 "random seed for all engines (Powheg, shower, vertex smearing) and lumi block number; 0: random seeds")
options.register('stage0', True, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.bool,
                 "write only events passing the gen-level stage-0 dilepton skim")
options.register('nThreads', 1, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.int,
                 "number of threads")
options.setDefault('maxEvents', 100)
options.register('tune', 'CH3', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "Herwig7 tune: CH3 | CH2")
options.register('psWeights', False, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.bool,
                 "add the CMS Herwig7 PS weights (note: also sets SplittingGenerator:Detuning 2.0)")
if hasattr(sys, "argv"):
    options.parseArguments()

if options.tune not in ('CH3', 'CH2'):
    raise ValueError("Unknown Herwig7 tune '%s'" % options.tune)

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
# Herwig7 aligns its events with the LHE record through <event num="...">,
# which the Powheg gridpack does not write: as in the CMS Powheg+Herwig7
# fragments, generate concurrently and number the events with mergeLHE.py -n.
process.externalLHEProducer.generateConcurrently = True
process.externalLHEProducer.postGenerationCommand = cms.untracked.vstring(
    'mergeLHE.py', '-n', '-i', 'thread*/cmsgrid_final.lhe', '-o', 'cmsgrid_final.lhe')

# ---------------------------------------------------------------------------
# Generator: Powheg ttbar LHE + Herwig7 (as in TT_13TeV_Pow_Herwig7_cff)
# ---------------------------------------------------------------------------
if options.tune == 'CH3':
    from Configuration.Generator.Herwig7Settings.Herwig7CH3TuneSettings_cfi import herwig7CH3SettingsBlock as tuneBlock
else:
    from Configuration.Generator.Herwig7Settings.Herwig7CH2TuneSettings_cfi import herwig7CH2SettingsBlock as tuneBlock
from Configuration.Generator.Herwig7Settings.Herwig7StableParticlesForDetector_cfi import herwig7StableParticlesForDetectorBlock
from Configuration.Generator.Herwig7Settings.Herwig7LHECommonSettings_cfi import herwig7LHECommonSettingsBlock
from Configuration.Generator.Herwig7Settings.Herwig7LHEPowhegSettings_cfi import herwig7LHEPowhegSettingsBlock
from Configuration.Generator.Herwig7Settings.Herwig7PSWeightsSettings_cfi import herwig7PSWeightsSettingsBlock

parameterSets = [
    'herwig7%sPDF' % options.tune,
    'herwig7%sAlphaS' % options.tune,
    'herwig7%sMPISettings' % options.tune,
    'herwig7StableParticlesForDetector',
    'hw_lhe_common_settings',
    'hw_lhe_powheg_settings',
]
if options.psWeights:
    parameterSets.append('hw_PSWeights_settings')

process.generator = cms.EDFilter("Herwig7HadronizerFilter",
    tuneBlock,
    herwig7StableParticlesForDetectorBlock,
    herwig7LHECommonSettingsBlock,
    herwig7LHEPowhegSettingsBlock,
    herwig7PSWeightsSettingsBlock,
    configFiles=cms.vstring(),
    parameterSets=cms.vstring(*parameterSets),
    crossSection=cms.untracked.double(-1),
    dataLocation=cms.string('${HERWIGPATH:-6}'),
    eventHandlers=cms.string('/Herwig/EventHandlers'),
    filterEfficiency=cms.untracked.double(1.0),
    generatorModule=cms.string('/Herwig/Generators/EventGenerator'),
    repository=cms.string('${HERWIGPATH}/HerwigDefaults.rpo'),
    run=cms.string('InterfaceMatchboxTest'),
    runModeList=cms.untracked.string("read,run"),
)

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
