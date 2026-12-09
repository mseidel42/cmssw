import FWCore.ParameterSet.Config as cms

from PhysicsTools.NanoAOD.common_cff import Var, CandVars
from PhysicsTools.NanoAOD.genVertexPlaceholderProducer_cfi import genVertexPlaceholderProducer
from PhysicsTools.NanoAOD.genJetConstituentTableProducer_cfi import genJetConstituentTableProducer
from PhysicsTools.NanoAOD.genCandMotherTable_cfi import genCandMotherTable
from PhysicsTools.NanoAOD.simpleCandidateFlatTableProducer_cfi import simpleCandidateFlatTableProducer
from CommonTools.RecoAlgos.genJetPackedConstituentPtrSelector_cfi import genJetPackedConstituentPtrSelector
from PhysicsTools.PatAlgos.slimming.genParticles_cff import prunedGenParticles, prunedGenParticlesWithStatusOne, packedGenParticles
from PhysicsTools.PatAlgos.slimming.slimmedGenJets_cfi import slimmedGenJets, slimmedGenJetsAK8

# Gen-level part of the BTV custom nano (btvMC_cff.addGenCands) for GEN-only
# NanoGEN, running on the GEN-step collections (genParticles, ak4GenJetsNoNu,
# ak8GenJetsNoNu) instead of the MiniAOD ones. Usage:
#   cmsDriver.py ... -s ...,NANO:@GEN --customise PhysicsTools/NanoAOD/nanogen_cff.customizeNanoGEN,PhysicsTools/NanoAOD/btvNanoGEN_cff.customizeBTVNanoGEN
# Examples: PhysicsTools/NanoAOD/test/*_GEN_btvNano_13p6TeV_cfg.py
#
# Content:
#   GenPart         BTV pruning (b/c last copies, K0s/Lambda, all B/C hadrons
#                   + decay products) with vx/vy/vz and genPartIdxMother2
#   GenCands        final-state gen particles in AK4 (pt>20) / AK8 (pt>100)
#                   gen jets, with GenCands_genPartMotherIdx
#   GenJetCands     AK4 gen-jet -> GenCands index table
#   GenFatJetCands  AK8 gen-jet -> GenCands index table
# The RECO-dependent BTV tables cannot be produced from GEN.


def customizeBTVNanoGEN(process, addAK4=True, addAK8=True):
    """To be applied after customizeNanoGEN, once process.schedule exists."""
    process.btvGenTask = cms.Task()
    process.schedule.associate(process.btvGenTask)

    # MiniAOD-like gen collections, with distinct labels
    process.btvPrunedGenParticlesWithStatusOne = prunedGenParticlesWithStatusOne.clone(src="genParticles")
    process.btvPrunedGenParticles = prunedGenParticles.clone(src="btvPrunedGenParticlesWithStatusOne")
    process.btvPackedGenParticles = packedGenParticles.clone(
        inputCollection="btvPrunedGenParticlesWithStatusOne",
        map="btvPrunedGenParticles",
        inputOriginal="genParticles",
    )
    process.btvSlimmedGenJets = slimmedGenJets.clone(src="ak4GenJetsNoNu", packedGenParticles="btvPackedGenParticles")
    process.btvSlimmedGenJetsAK8 = slimmedGenJetsAK8.clone(src="ak8GenJetsNoNu", packedGenParticles="btvPackedGenParticles")
    process.btvGenTask.add(process.btvPrunedGenParticlesWithStatusOne, process.btvPrunedGenParticles,
                           process.btvPackedGenParticles, process.btvSlimmedGenJets, process.btvSlimmedGenJetsAK8)

    # GenPart: standard NANO finalGenParticles pruning + BTV additions
    process.finalGenParticles.src = "btvPrunedGenParticles"
    process.finalGenParticles.select += [
        "keep (4 <= abs(pdgId) <= 5) && statusFlags().isLastCopy()",  # b/c quarks in their last copy
        "keep (abs(pdgId) == 310 || abs(pdgId) == 3122) && statusFlags().isLastCopy()",  # K0s and Lambdas
        "++keep (400 < abs(pdgId) < 600) || (4000 < abs(pdgId) < 6000)",  # all B/C hadrons + decay products
    ]
    process.btvGenTask.add(process.finalGenParticles)
    process.genParticleTable.src = "finalGenParticles"
    process.genParticleTable.variables.vx = Var("vx", float, doc="x coordinate of vertex position")
    process.genParticleTable.variables.vy = Var("vy", float, doc="y coordinate of vertex position")
    process.genParticleTable.variables.vz = Var("vz", float, doc="z coordinate of vertex position")
    process.genParticleTable.variables.genPartIdxMother2 = Var(
        "?numberOfMothers>1?motherRef(1).key():-1", int, doc="index of the second mother particle, if valid")
    process.tauGenJetsForNano.GenParticles = "finalGenParticles"
    process.genVisTaus.srcGenParticles = "finalGenParticles"

    # The gen-jet constituent tables need a PV and an SV collection: one
    # vertex at the generated PV, no SVs.
    process.genVertexPlaceholder = genVertexPlaceholderProducer.clone()
    process.btvGenTask.add(process.genVertexPlaceholder)

    # Gen-jet constituents
    jetConfigs = []
    if addAK4:
        process.genJetsAK4Constituents = genJetPackedConstituentPtrSelector.clone(src="btvSlimmedGenJets", cut="pt > 20")
        process.btvGenTask.add(process.genJetsAK4Constituents)
        jetConfigs.append(("genAK4ConstituentsTable", "genJetsAK4Constituents", "GenJetCands", "GenJetSVs"))
    if addAK8:
        process.genJetsAK8Constituents = genJetPackedConstituentPtrSelector.clone(src="btvSlimmedGenJetsAK8", cut="pt > 100.")
        process.btvGenTask.add(process.genJetsAK8Constituents)
        jetConfigs.append(("genAK8ConstituentsTable", "genJetsAK8Constituents", "GenFatJetCands", "GenFatJetSVs"))
    process.genJetsConstituentsTable = cms.EDProducer("PackedGenParticlePtrMerger",
        src=cms.VInputTag([cms.InputTag(jets, "constituents") for _, jets, _, _ in jetConfigs]),
        skipNulls=cms.bool(True),
        warnOnSkip=cms.bool(True),
    )
    process.btvGenTask.add(process.genJetsConstituentsTable)

    process.genCandsTable = simpleCandidateFlatTableProducer.clone(
        src="genJetsConstituentsTable",
        name="GenCands",
        doc="Final-state gen particles",
        singleton=False,
        extension=False,
        variables=CandVars.clone(pdgId=Var("pdgId", int, doc="PDG id")),
    )
    process.btvGenTask.add(process.genCandsTable)

    for label, jets, name, nameSV in jetConfigs:
        setattr(process, label, genJetConstituentTableProducer.clone(
            candidates="genJetsConstituentsTable",
            jets=jets,
            name=name,
            nameSV=nameSV,
            idx_name="genCandsIdx",
            idx_nameSV="sVIdx",
            readBtag=False,
            vertices="genVertexPlaceholder",
            secondary_vertices="genVertexPlaceholder",
        ))
        process.btvGenTask.add(getattr(process, label))

    process.genCandMotherTable = genCandMotherTable.clone(
        src="genJetsConstituentsTable",
        mcMap="finalGenParticles",
        objName="GenCands",
        branchName="genPart",
    )
    process.btvGenTask.add(process.genCandMotherTable)

    # The gen-jet SV tables are always empty without RECO
    for out in ("NANOAODSIMoutput", "NANOAODoutput"):
        if hasattr(process, out):
            getattr(process, out).outputCommands += [
                "drop nanoaodFlatTable_genAK4ConstituentsTable_GenJetSVs_*",
                "drop nanoaodFlatTable_genAK8ConstituentsTable_GenFatJetSVs_*",
            ]
    return process
