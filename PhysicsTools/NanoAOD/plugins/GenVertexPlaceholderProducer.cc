// GenVertexPlaceholderProducer
//
// Helper for GEN-only BTV NanoAOD production. The GenJetConstituentTableProducer
// (PhysicsTools/NanoAOD) always dereferences the first primary vertex and loops
// over a secondary-vertex collection, which do not exist in a GEN-only job.
// This producer provides
//   * a reco::VertexCollection with one vertex at the generated (smeared)
//     primary vertex, taken from the first entry of the genParticles
//     collection (the beam proton), and
//   * an empty reco::VertexCompositePtrCandidateCollection
// so that the gen-jet constituent tables can be filled. No physics content is
// derived from these collections.

#include "DataFormats/Candidate/interface/VertexCompositePtrCandidate.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

class GenVertexPlaceholderProducer : public edm::global::EDProducer<> {
public:
  explicit GenVertexPlaceholderProducer(const edm::ParameterSet& iConfig)
      : genToken_(consumes<reco::GenParticleCollection>(iConfig.getParameter<edm::InputTag>("src"))),
        pvToken_(produces<reco::VertexCollection>()),
        svToken_(produces<reco::VertexCompositePtrCandidateCollection>()) {}

  void produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup&) const override {
    const auto& gen = iEvent.get(genToken_);
    reco::Vertex::Point pos(0., 0., 0.);
    if (!gen.empty())
      pos = gen.front().vertex();
    reco::Vertex::Error err;  // zero covariance
    reco::VertexCollection pvs;
    pvs.emplace_back(pos, err, 0., 0., 0);
    iEvent.emplace(pvToken_, std::move(pvs));
    iEvent.emplace(svToken_);
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("genParticles"));
    descriptions.addWithDefaultLabel(desc);
  }

private:
  const edm::EDGetTokenT<reco::GenParticleCollection> genToken_;
  const edm::EDPutTokenT<reco::VertexCollection> pvToken_;
  const edm::EDPutTokenT<reco::VertexCompositePtrCandidateCollection> svToken_;
};

DEFINE_FWK_MODULE(GenVertexPlaceholderProducer);
