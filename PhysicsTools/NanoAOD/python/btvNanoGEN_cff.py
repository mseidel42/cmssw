# btvNanoGEN_cff.py
#
# NANO part of the GEN-only "btvNano": NanoGEN plus the gen-level part of the
# BTV custom nano (btvMC_cff.addGenCands), adapted to run on GEN-step
# collections (genParticles, ak4GenJetsNoNu, ak8GenJetsNoNu) instead of the
# MiniAOD ones.
#
# Usage, as a customisation after the NanoGEN one (cmsDriver -s ...,NANO:@GEN):
#   --customise PhysicsTools/NanoAOD/nanogen_cff.customizeNanoGEN,PhysicsTools/NanoAOD/btvNanoGEN_cff.customizeBTVNanoGEN
# or in a config, once process.schedule exists:
#   from PhysicsTools.NanoAOD.btvNanoGEN_cff import customizeBTVNanoGEN
#   process = customizeBTVNanoGEN(process)
# Example configs: PhysicsTools/NanoAOD/test/*_GEN_btvNano_13p6TeV_cfg.py
#
# Content added by customizeBTVNanoGEN:
#   GenPart         BTV pruning (b/c last copies, K0s/Lambda, all B/C hadrons
#                   + decay products), with vx/vy/vz and genPartIdxMother2,
#                   instead of the full genParticles list of NanoGEN
#   GenCands        final-state gen particles in AK4 (pt>20) / AK8 (pt>100)
#                   gen jets, with GenCands_genPartMotherIdx (mother in GenPart)
#   GenJetCands     AK4 gen-jet -> GenCands index table
#   GenFatJetCands  AK8 gen-jet -> GenCands index table
# RECO-dependent BTV tables (Jet/PFCands, tagger inputs, Jet_nBHadrons,
# PFCands_genCandIdx) cannot exist in a GEN-only sample and are not produced.

import FWCore.ParameterSet.Config as cms

def customizeBTVNanoGEN(process, addAK4=True, addAK8=True):
    """Gen-level BTV nano content, adapted from btvMC_cff.addGenCands to run on
    GEN-step collections: build the MiniAOD-like gen collections (pruned/packed
    gen particles, slimmed gen jets) from genParticles / ak{4,8}GenJetsNoNu.
    Distinct module labels avoid confusion with MiniAOD collections.
    Call after customizeNanoGEN, once process.schedule exists. The gen-jet SV
    tables are always empty without RECO and are dropped from the NANO output
    (NANOAODSIMoutput or NANOAODoutput, if present)."""
    from PhysicsTools.PatAlgos.slimming.genParticles_cff import prunedGenParticles, prunedGenParticlesWithStatusOne, packedGenParticles
    from PhysicsTools.PatAlgos.slimming.slimmedGenJets_cfi import slimmedGenJets, slimmedGenJetsAK8
    from PhysicsTools.NanoAOD.common_cff import Var, CandVars

    process.btvGenTask = cms.Task()
    process.schedule.associate(process.btvGenTask)

    # MiniAOD-like gen collections
    process.btvPrunedGenParticlesWithStatusOne = prunedGenParticlesWithStatusOne.clone(src="genParticles")
    process.btvPrunedGenParticles = prunedGenParticles.clone(src="btvPrunedGenParticlesWithStatusOne")
    process.btvPackedGenParticles = packedGenParticles.clone(
        inputCollection="btvPrunedGenParticlesWithStatusOne",
        map="btvPrunedGenParticles",
        inputOriginal="genParticles",
    )
    process.btvSlimmedGenJets = slimmedGenJets.clone(src="ak4GenJetsNoNu", packedGenParticles="btvPackedGenParticles")
    process.btvSlimmedGenJetsAK8 = slimmedGenJetsAK8.clone(src="ak8GenJetsNoNu", packedGenParticles="btvPackedGenParticles")
    for m in ('btvPrunedGenParticlesWithStatusOne', 'btvPrunedGenParticles', 'btvPackedGenParticles',
              'btvSlimmedGenJets', 'btvSlimmedGenJetsAK8'):
        process.btvGenTask.add(getattr(process, m))

    # GenPart: standard NANO finalGenParticles pruning + BTV additions,
    # instead of the full genParticles list of NanoGEN
    process.finalGenParticles.src = "btvPrunedGenParticles"
    process.finalGenParticles.select += [
        "keep (4 <= abs(pdgId) <= 5) && statusFlags().isLastCopy()",  # BTV: b/c quarks in their last copy
        "keep (abs(pdgId) == 310 || abs(pdgId) == 3122) && statusFlags().isLastCopy()",  # BTV: K0s and Lambdas
        "++keep (400 < abs(pdgId) < 600) || (4000 < abs(pdgId) < 6000)",  # all B/C hadrons + decay products
    ]
    process.btvGenTask.add(process.finalGenParticles)
    process.btvGenTable = cms.EDProducer("SimpleGenParticleFlatTableProducer",
        src=cms.InputTag("finalGenParticles"),
        name=cms.string("GenPart"),
        doc=cms.string("interesting gen particles "),
        singleton=cms.bool(False),
        variables=cms.PSet(
            process.genParticleTable.variables,
            vx=Var("vx", "float", doc="x coordinate of vertex position"),
            vy=Var("vy", "float", doc="y coordinate of vertex position"),
            vz=Var("vz", "float", doc="z coordinate of vertex position"),
            genPartIdxMother2=Var("?numberOfMothers>1?motherRef(1).key():-1", "int", doc="index of the second mother particle, if valid"),
        ),
    )
    process.genParticleTablesTask.replace(process.genParticleTable, process.btvGenTable)
    # keep GenVisTau_genPartIdxMother consistent with the pruned GenPart
    process.tauGenJetsForNano.GenParticles = "finalGenParticles"
    process.genVisTaus.srcGenParticles = "finalGenParticles"

    # GenJetConstituentTableProducer needs a PV and an SV collection, which do
    # not exist without RECO: one vertex at the generated PV, no SVs.
    process.genVertexPlaceholder = cms.EDProducer("GenVertexPlaceholderProducer", src=cms.InputTag("genParticles"))
    process.btvGenTask.add(process.genVertexPlaceholder)

    # Gen-jet constituents
    candSrcs = []
    if addAK4:
        process.genJetsAK4Constituents = cms.EDProducer("GenJetPackedConstituentPtrSelector",
            src=cms.InputTag("btvSlimmedGenJets"), cut=cms.string("pt > 20"))
        process.btvGenTask.add(process.genJetsAK4Constituents)
        candSrcs.append(cms.InputTag("genJetsAK4Constituents", "constituents"))
    if addAK8:
        process.genJetsAK8Constituents = cms.EDProducer("GenJetPackedConstituentPtrSelector",
            src=cms.InputTag("btvSlimmedGenJetsAK8"), cut=cms.string("pt > 100."))
        process.btvGenTask.add(process.genJetsAK8Constituents)
        candSrcs.append(cms.InputTag("genJetsAK8Constituents", "constituents"))
    process.genJetsConstituentsTable = cms.EDProducer("PackedGenParticlePtrMerger",
        src=cms.VInputTag(*candSrcs), skipNulls=cms.bool(True), warnOnSkip=cms.bool(True))
    process.btvGenTask.add(process.genJetsConstituentsTable)
    genCandInput = cms.InputTag("genJetsConstituentsTable")

    GenCandVars = CandVars.clone()
    GenCandVars.pdgId.doc = cms.string("PDG id")
    process.genCandsTable = cms.EDProducer("SimpleCandidateFlatTableProducer",
        src=genCandInput,
        cut=cms.string(""),
        name=cms.string("GenCands"),
        doc=cms.string("Final-state gen particles"),
        singleton=cms.bool(False),
        extension=cms.bool(False),
        variables=cms.PSet(GenCandVars),
    )
    process.btvGenTask.add(process.genCandsTable)

    for doIt, label, jets, name, nameSV in (
            (addAK4, 'genAK4ConstituentsTable', 'genJetsAK4Constituents', 'GenJetCands', 'GenJetSVs'),
            (addAK8, 'genAK8ConstituentsTable', 'genJetsAK8Constituents', 'GenFatJetCands', 'GenFatJetSVs')):
        if not doIt:
            continue
        setattr(process, label, cms.EDProducer("GenJetConstituentTableProducer",
            candidates=genCandInput,
            jets=cms.InputTag(jets),  # the selected jets
            name=cms.string(name),
            nameSV=cms.string(nameSV),
            idx_name=cms.string("genCandsIdx"),
            idx_nameSV=cms.string("sVIdx"),
            readBtag=cms.bool(False),
            vertices=cms.InputTag("genVertexPlaceholder"),
            secondary_vertices=cms.InputTag("genVertexPlaceholder"),
        ))
        process.btvGenTask.add(getattr(process, label))

    process.genCandMotherTable = cms.EDProducer("GenCandMotherTableProducer",
        src=genCandInput,
        mcMap=cms.InputTag("finalGenParticles"),
        objName=cms.string("GenCands"),
        branchName=cms.string("genPart"),
    )
    process.btvGenTask.add(process.genCandMotherTable)

    for out in ('NANOAODSIMoutput', 'NANOAODoutput'):
        if hasattr(process, out):
            getattr(process, out).outputCommands += [
                'drop nanoaodFlatTable_genAK4ConstituentsTable_GenJetSVs_*',
                'drop nanoaodFlatTable_genAK8ConstituentsTable_GenFatJetSVs_*',
            ]
    return process
