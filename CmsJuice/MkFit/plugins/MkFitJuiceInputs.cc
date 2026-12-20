// Package:    CmsJuice/MkFit
// Class:      MkFitJuiceInputs
//
// mkFit's inputs of one MkFitProducer's traced event, so that a trace file can be compared with another run without
// reconstructing them: the hits, the beam spot and the dead bins of the producer's EventOfHits, and the identity of
// mkFit's TrackerInfo (the geometry, with the material). It gives them to the MkFitJuiceWriter service, which writes
// them into the trace file next to the records (JuiceWriter.h: Hits, Inputs, Geometry). Unlike
// MkFitJuiceTruthTP it needs no simulation.
//
// - Hits: every hit of the two MkFitHitWrappers that has a layer, the Hit as mkFit has it (position, covariance,
//   detIDinLayer, charge per cm, spans) and its module's DetId. A hit's index is the one the records use, the index
//   of its cluster in the cluster collection (convertHits.h); the module checks that for every hit
//   (cluster_idx_mismatch below). The charge goes in twice: as Hit::stripChargePerCM() (charge_pcm, the strip decoding)
//   and as the packed 8-bit slot it decodes (charge_raw), which for a pixel hit is the cluster charge per cm in units
//   of Hit::kPixelChargeUnit (Hit::setupAsPixel()).
// - The beam spot, as MkFitEventOfHitsProducer set it into the EventOfHits (mkfit::BeamSpot), and where it came
//   from: the beamSpot parameter of the module that made the EventOfHits product, read from that module's parameter
//   set through the product's provenance (bs_label). When the module is given a beamSpot itself (the configs take it
//   from the producer's parameter), it reads that reco::BeamSpot and writes its values next to mkFit's (bsp_*);
//   at every event it checks that the product read is the one the producer's parameter names (module label and
//   instance, and the process when the parameter gives one), and throws if not. It also looks the product up among
//   the EventOfHits product's parents (bs_parent below: 1 found, 0 not, -1 no parentage recorded).
// - The dead regions as mkFit uses them: the EventOfHits keeps only the bins they make dead
//   (LayerOfHits::isBinDead()), not the regions MkFitEventOfHitsProducer gave it, so the bins are written.
// - InputSeeds: when the module is given seeds (the configs take the producer's seeds parameter), the seeds of that
//   MkFitSeedWrapper as the producer receives them, before mkFit's seed cleaning: label, state, hits.
// - OutputTracks (outputTracks True): the producer's output tracks, MkFitOutputWrapper::tracks(), after its duplicate
//   cleaner: label, state, hits, as InputSeeds. They need no trace build.
// - ModuleConfig (settings True), with the producer's first event in the job: the settings that decide its tracks, from
//   the parameter sets the job runs with: buildingRoutine, seedCleaning, removeDuplicates and backwardFitInCMSSW of the
//   producer (through its output's provenance), and the iteration JSON of the MkFitIterationConfigESProducer whose
//   ComponentName the producer's 'config' names (from the process's parameter set): its edm::FileInPath as configured
//   and the md5 of its bytes at that event. A flag the producer's parameter set lacks is -1, a string "?"; no such
//   ESProducer leaves the JSON empty.
// - The geometry: the md5 of the file TrackerInfo::write_bin_file(geometryVersion) writes for the job's TrackerInfo,
//   computed again when TrackerRecoGeometryRecord changes; the file itself once per md5 (JuiceWriter's
//   Geometry). With geometryVersion as the dumper (RecoTracker/MkFit/test/DumpMkFitGeometry) was given, the md5 is the
//   md5 of the dumper's file.
//
// Prints one line per event:
//   MKFITINPUTS <run>:<lumi>:<event> <module> hits=<hits written> layers=<layers with hits>
//     cluster_idx_mismatch=<hits whose cluster index is not their index> eoh_mismatch=<layers whose EventOfHits hit
//     count or hit vector is not the wrapper's> n_hits_pixel=<n> n_hits_outer=<n> bs=<x>,<y>,<z>,<sigmaZ>,<width x>,
//     <width y>,<dxdz>,<dydz> dead_bins=<n> dead_layers=<layers with one> geom_md5=<md5> geom_version=<stamp>
//     geom_bytes=<n> geom_written=<0|1> input_seeds=<seeds written> pass=<the inputs' pass> ms=<time>
// and one more:
//   MKFITINPUTSBS <run>:<lumi>:<event> <module> eoh=<eoh_label> eoh_type=<the producer's module type>
//     bs_label=<bs_label> bsp_label=<bsp_label> bs_parent=<1|0|-1> bsp=<x0>,<y0>,<z0>,<sigmaZ>,<width x>,<width y>,
//     <dxdz>,<dydz> bsp_type=<type> pix_hits=<pixel hits> pix_charge_known=<charge_raw not 255>
//     pix_charge_max=<charge_raw 254> pix_charge_zero=<charge_raw 0>
// and, with outputTracks or settings, one more:
//   MKFITINPUTSOUT <run>:<lumi>:<event> <module> output_tracks=<tracks written> settings=<0|1, settings given>
//     building_routine=<r> seed_cleaning=<1|0|-1> remove_duplicates=<1|0|-1> backward_fit_in_cmssw=<1|0|-1>
//     json=<path> json_md5=<md5>

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDAnalyzer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/Registry.h"
#include "FWCore/Utilities/interface/ESInputTag.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/Digest.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/BeamSpot/interface/BeamSpot.h"
#include "DataFormats/Provenance/interface/Parentage.h"
#include "DataFormats/Provenance/interface/ProductProvenance.h"
#include "DataFormats/Provenance/interface/Provenance.h"
#include "DataFormats/TrackerRecHit2D/interface/BaseTrackerRecHit.h"
#include "DataFormats/TrackerRecHit2D/interface/OmniClusterRef.h"
#include "FWCore/Framework/interface/getProducerParameterSet.h"
#include "FWCore/Utilities/interface/InputTag.h"

#include "RecoTracker/MkFit/interface/MkFitClusterIndexToHit.h"
#include "RecoTracker/MkFit/interface/MkFitEventOfHits.h"
#include "RecoTracker/MkFit/interface/MkFitGeometry.h"
#include "RecoTracker/MkFit/interface/MkFitHitWrapper.h"
#include "RecoTracker/MkFit/interface/MkFitOutputWrapper.h"
#include "RecoTracker/MkFit/interface/MkFitSeedWrapper.h"
#include "RecoTracker/MkFitCore/interface/Hit.h"
#include "RecoTracker/MkFitCore/interface/HitStructures.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"
#include "RecoTracker/Record/interface/TrackerRecoGeometryRecord.h"

#include "CmsJuice/MkFit/plugins/MkFitJuiceWriter.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace juice {

  class MkFitJuiceInputs : public edm::global::EDAnalyzer<> {
  public:
    explicit MkFitJuiceInputs(const edm::ParameterSet& iConfig);

    static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

  private:
    void analyze(edm::StreamID, const edm::Event& iEvent, const edm::EventSetup& iSetup) const override;

    // The job's TrackerInfo as a geometry file: its bytes and their md5.
    struct Geom {
      std::string md5;
      std::vector<std::uint8_t> bin;
    };
    std::shared_ptr<const Geom> geometry(const edm::EventSetup& iSetup) const;

    // The producer's settings (ModuleConfig), read once.
    struct Settings {
      std::string json_path, json_md5, building_routine = "?";
      std::int32_t seed_cleaning = -1, remove_duplicates = -1, backward_fit_in_cmssw = -1;
    };
    Settings readSettings(const edm::Provenance& outputProvenance, const edm::ProcessHistory& history) const;

    const std::string module_;
    const std::string geometryVersion_;
    const bool outputTracks_;
    const bool settings_;
    const edm::EDGetTokenT<MkFitOutputWrapper> mkFitOutputToken_;
    const edm::EDGetTokenT<MkFitHitWrapper> pixelHitsToken_;
    const edm::EDGetTokenT<MkFitHitWrapper> stripHitsToken_;
    const edm::EDGetTokenT<MkFitClusterIndexToHit> pixelClusterIndexToken_;
    const edm::EDGetTokenT<MkFitClusterIndexToHit> stripClusterIndexToken_;
    const edm::EDGetTokenT<std::vector<int>> pixelLayerToken_;
    const edm::EDGetTokenT<std::vector<int>> stripLayerToken_;
    const edm::EDGetTokenT<MkFitEventOfHits> eventOfHitsToken_;
    const edm::InputTag beamSpotTag_;
    edm::EDGetTokenT<reco::BeamSpot> beamSpotToken_;
    const edm::InputTag seedsTag_;
    edm::EDGetTokenT<MkFitSeedWrapper> seedsToken_;
    const edm::ESGetToken<MkFitGeometry, TrackerRecoGeometryRecord> mkFitGeomToken_;

    mutable std::once_flag settingsOnce_;
    mutable Settings settingsValue_;

    mutable std::mutex geomMutex_;
    mutable unsigned long long geomCacheId_ = 0;
    mutable std::shared_ptr<const Geom> geom_;
  };

  MkFitJuiceInputs::MkFitJuiceInputs(const edm::ParameterSet& iConfig)
      : module_(iConfig.getParameter<std::string>("mkFitProducer")),
        geometryVersion_(iConfig.getParameter<std::string>("geometryVersion")),
        outputTracks_(iConfig.getParameter<bool>("outputTracks")),
        settings_(iConfig.getParameter<bool>("settings")),
        mkFitOutputToken_(consumes(edm::InputTag(module_))),
        pixelHitsToken_(consumes(iConfig.getParameter<edm::InputTag>("pixelHits"))),
        stripHitsToken_(consumes(iConfig.getParameter<edm::InputTag>("stripHits"))),
        pixelClusterIndexToken_(consumes(iConfig.getParameter<edm::InputTag>("pixelHits"))),
        stripClusterIndexToken_(consumes(iConfig.getParameter<edm::InputTag>("stripHits"))),
        pixelLayerToken_(consumes(iConfig.getParameter<edm::InputTag>("pixelHits"))),
        stripLayerToken_(consumes(iConfig.getParameter<edm::InputTag>("stripHits"))),
        eventOfHitsToken_(consumes(iConfig.getParameter<edm::InputTag>("eventOfHits"))),
        beamSpotTag_(iConfig.getParameter<edm::InputTag>("beamSpot")),
        seedsTag_(iConfig.getParameter<edm::InputTag>("seeds")),
        mkFitGeomToken_(esConsumes()) {
    if (!beamSpotTag_.label().empty())
      beamSpotToken_ = consumes(beamSpotTag_);
    if (!seedsTag_.label().empty())
      seedsToken_ = consumes(seedsTag_);
  }

  void MkFitJuiceInputs::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<std::string>("mkFitProducer", "initialStepTrackCandidatesMkFit")
        ->setComment(
            "label of the traced MkFitProducer: the key of the inputs, and its output orders this module after it");
    desc.add<edm::InputTag>("pixelHits", edm::InputTag("mkFitSiPixelHits"));
    desc.add<edm::InputTag>("stripHits", edm::InputTag("mkFitSiPhase2Hits"));
    desc.add<edm::InputTag>("eventOfHits", edm::InputTag("mkFitEventOfHits"))
        ->setComment("the producer's EventOfHits: the beam spot and the dead bins");
    desc.add<edm::InputTag>("beamSpot", edm::InputTag())
        ->setComment(
            "the reco::BeamSpot whose values are written next to mkFit's: the one the EventOfHits' producer reads, "
            "checked against that producer's parameter set at every event; empty: none is read");
    desc.add<edm::InputTag>("seeds", edm::InputTag())
        ->setComment(
            "the producer's MkFitSeedWrapper: its seeds, before mkFit's seed cleaning, are written as InputSeeds; "
            "empty: none");
    desc.add<std::string>("geometryVersion", "")
        ->setComment(
            "the stamp written into the geometry file whose md5 is taken; as DumpMkFitGeometry's geometryVersion");
    desc.add<bool>("outputTracks", true)->setComment("write the producer's output tracks as OutputTracks");
    desc.add<bool>("settings", true)
        ->setComment("write the producer's settings and its iteration JSON's md5 as ModuleConfig, once per job");
    descriptions.add("mkFitJuiceInputs", desc);
  }

  std::shared_ptr<const MkFitJuiceInputs::Geom> MkFitJuiceInputs::geometry(const edm::EventSetup& iSetup) const {
    const unsigned long long id = iSetup.get<TrackerRecoGeometryRecord>().cacheIdentifier();
    std::lock_guard<std::mutex> lock(geomMutex_);
    if (geom_ && id == geomCacheId_)
      return geom_;

    // TrackerInfo writes only into a file: a temporary one, read back and removed.
    std::string tmpl = (std::filesystem::temp_directory_path() / "mkfit-trace-geom-XXXXXX").string();
    const int fd = mkstemp(tmpl.data());
    if (fd < 0)
      throw cms::Exception("FileOpenError") << "MkFitJuiceInputs: cannot create a temporary file " << tmpl;
    ::close(fd);
    auto g = std::make_shared<Geom>();
    try {
      iSetup.getData(mkFitGeomToken_).trackerInfo().write_bin_file(tmpl, geometryVersion_);
      std::ifstream in(tmpl, std::ios::binary);
      g->bin.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    } catch (...) {
      std::filesystem::remove(tmpl);
      throw;
    }
    std::filesystem::remove(tmpl);
    if (g->bin.empty())
      throw cms::Exception("FileReadError") << "MkFitJuiceInputs: the geometry file " << tmpl << " is empty";
    cms::Digest dg;
    dg.append(reinterpret_cast<const char*>(g->bin.data()), g->bin.size());
    g->md5 = dg.digest().toString();
    geom_ = std::move(g);
    geomCacheId_ = id;
    return geom_;
  }

  void MkFitJuiceInputs::analyze(edm::StreamID, const edm::Event& iEvent, const edm::EventSetup& iSetup) const {
    const auto t0 = std::chrono::steady_clock::now();
    edm::Service<MkFitJuiceWriter> writer;
    if (!writer.isAvailable())
      throw cms::Exception("Configuration") << "MkFitJuiceInputs needs the MkFitJuiceWriter service";

    // The producer's output: its tracks, and through its provenance the producer's settings. Also orders this module
    // after the producer.
    const edm::Handle<MkFitOutputWrapper> outputHandle = iEvent.getHandle(mkFitOutputToken_);

    const auto& trackerInfo = iSetup.getData(mkFitGeomToken_).trackerInfo();
    const edm::Handle<MkFitEventOfHits> eohHandle = iEvent.getHandle(eventOfHitsToken_);
    const mkfit::EventOfHits& eoh = eohHandle->get();
    const MkFitHitWrapper& pixelHits = iEvent.get(pixelHitsToken_);
    const MkFitHitWrapper& stripHits = iEvent.get(stripHitsToken_);

    JuiceInputTables T;
    T.run = iEvent.id().run();
    T.lumi = iEvent.id().luminosityBlock();
    T.event = iEvent.id().event();
    T.module = module_;
    const int nLayers = trackerInfo.n_layers();
    T.layers.resize(nLayers);
    for (int l = 0; l < nLayers; ++l)
      T.layers[l].layer = l;

    long long nHits = 0, nClusterMismatch = 0;
    long long nPix = 0, nPixChargeKnown = 0, nPixChargeMax = 0, nPixChargeZero = 0;
    auto doHits = [&](const MkFitHitWrapper& wrapper,
                      const MkFitClusterIndexToHit& clusterIndex,
                      const std::vector<int>& layerOf,
                      bool pixel) {
      for (int i = 0; i < (int)layerOf.size(); ++i) {
        const int ilay = layerOf[i];
        if (ilay < 0)
          continue;
        ++nHits;
        auto& L = T.layers.at(ilay);
        L.n_hits = std::max(L.n_hits, i + 1);
        const TrackingRecHit* rh = clusterIndex.hits()[i];
        if (static_cast<const BaseTrackerRecHit*>(rh)->firstClusterRef().index() != (unsigned int)i)
          ++nClusterMismatch;
        const mkfit::Hit& h = wrapper.hits()[i];
        const float* e = h.errArray();
        L.idx.push_back(i);
        L.x.push_back(h.x());
        L.y.push_back(h.y());
        L.z.push_back(h.z());
        L.err.push_back({{e[0], e[1], e[2], e[3], e[4], e[5]}});
        L.detid.push_back(rh->geographicalId().rawId());
        L.det_in_layer.push_back(h.detIDinLayer());
        L.charge_pcm.push_back(h.stripChargePerCM());
        L.span_rows.push_back(h.spanRows());
        L.span_cols.push_back(h.spanCols());
        // The packed slot back from Hit::stripChargePerCM(), which is 0 for slot 0 and
        // ((slot - 1) << 3) + kStripMinChargePerCM otherwise; Hit has no accessor for the slot itself.
        const unsigned int cpcm = h.stripChargePerCM();
        const unsigned int slot = cpcm == 0 ? 0 : ((cpcm - mkfit::Hit::stripMinChargePerCM()) >> 3) + 1;
        L.charge_raw.push_back(slot);
        if (pixel) {
          ++nPix;
          nPixChargeKnown += slot != (unsigned int)mkfit::Hit::kPixelChargeUnknown;
          nPixChargeMax += slot == (unsigned int)mkfit::Hit::kPixelChargeMax;
          nPixChargeZero += slot == 0;
        }
      }
    };
    doHits(pixelHits, iEvent.get(pixelClusterIndexToken_), iEvent.get(pixelLayerToken_), true);
    doHits(stripHits, iEvent.get(stripClusterIndexToken_), iEvent.get(stripLayerToken_), false);
    T.n_hits_pixel = pixelHits.hits().size();
    T.n_hits_outer = stripHits.hits().size();

    // The EventOfHits must hold these hits: per layer the same count, and its hit vector the wrapper's.
    int nLayersWithHits = 0, nEohMismatch = 0;
    for (int l = 0; l < nLayers; ++l) {
      const mkfit::LayerOfHits& loh = eoh[l];
      const auto& L = T.layers[l];
      nLayersWithHits += !L.idx.empty();
      const mkfit::HitVec& hv = loh.is_pixel() ? pixelHits.hits() : stripHits.hits();
      if (loh.nHits() != L.idx.size() || (!L.idx.empty() && loh.hitArray() != hv.data()))
        ++nEohMismatch;
    }

    const mkfit::BeamSpot& bs = eoh.refBeamSpot();
    T.bs_x = bs.x;
    T.bs_y = bs.y;
    T.bs_z = bs.z;
    T.bs_sigma_z = bs.sigmaZ;
    T.bs_width_x = bs.beamWidthX;
    T.bs_width_y = bs.beamWidthY;
    T.bs_dxdz = bs.dxdz;
    T.bs_dydz = bs.dydz;

    // Where that beam spot came from: the beamSpot parameter of the module that made the EventOfHits product, from
    // the parameter set its provenance names.
    auto branchLabel = [](const edm::Provenance& p) {
      return p.moduleLabel() + ":" + p.productInstanceName() + ":" + p.processName();
    };
    const edm::Provenance& eohProv = *eohHandle.provenance();
    T.eoh_label = branchLabel(eohProv);
    const edm::ParameterSet& eohPS = *edm::getProducerParameterSet(eohProv, iEvent.processHistory());
    const std::string eohType = eohPS.getParameter<std::string>("@module_type");
    const bool eohHasBs = eohPS.existsAs<edm::InputTag>("beamSpot");
    const edm::InputTag eohBs = eohHasBs ? eohPS.getParameter<edm::InputTag>("beamSpot") : edm::InputTag();
    if (eohHasBs)
      T.bs_label = eohBs.encode();
    int bsParent = -1;
    if (!beamSpotTag_.label().empty()) {
      const edm::Handle<reco::BeamSpot> bsHandle = iEvent.getHandle(beamSpotToken_);
      const edm::Provenance& bsProv = *bsHandle.provenance();
      // The producer's tag, resolved as the framework does: an empty process takes the latest, which is what this
      // module's own tag got when it has no process either.
      const std::string& wantProcess = eohBs.process();
      const bool processOk =
          wantProcess.empty() || wantProcess == bsProv.processName() ||
          (wantProcess == edm::InputTag::kCurrentProcess && bsProv.processName() == eohProv.processName());
      if (!eohHasBs || eohBs.label() != bsProv.moduleLabel() || eohBs.instance() != bsProv.productInstanceName() ||
          !processOk || (wantProcess.empty() && !beamSpotTag_.process().empty()))
        throw cms::Exception("Configuration")
            << "MkFitJuiceInputs: beamSpot " << beamSpotTag_.encode() << " reads " << branchLabel(bsProv)
            << ", but the EventOfHits' producer " << eohProv.moduleLabel() << " (" << eohType << ") has beamSpot "
            << (eohHasBs ? eohBs.encode() : std::string("(none)"));
      T.bsp_label = branchLabel(bsProv);
      const reco::BeamSpot& b = *bsHandle;
      T.bsp_x0 = b.x0();
      T.bsp_y0 = b.y0();
      T.bsp_z0 = b.z0();
      T.bsp_sigma_z = b.sigmaZ();
      T.bsp_width_x = b.BeamWidthX();
      T.bsp_width_y = b.BeamWidthY();
      T.bsp_dxdz = b.dxdz();
      T.bsp_dydz = b.dydz();
      T.bsp_type = b.type();
      // The products the EventOfHits' producer read, when the framework recorded them.
      if (const edm::ProductProvenance* pp = eohProv.productProvenance()) {
        const std::vector<edm::BranchID>& parents = pp->parentage().parents();
        bsParent = std::find(parents.begin(), parents.end(), bsProv.branchID()) != parents.end() ? 1 : 0;
      }
    }

    using LoH = mkfit::LayerOfHits;
    T.n_phi_bins = LoH::axis_phi_t::c_N_end;
    int nDeadLayers = 0;
    for (int l = 0; l < nLayers; ++l) {
      const LoH& loh = eoh[l];
      const std::size_t before = T.dead_layer.size();
      for (unsigned int q = 0; q < loh.qNBins(); ++q)
        for (unsigned int p = 0; p < LoH::axis_phi_t::c_N_end; ++p)
          if (loh.isBinDead(LoH::bin_index_t(p), LoH::bin_index_t(q))) {
            T.dead_layer.push_back(l);
            T.dead_q_bin.push_back(q);
            T.dead_phi_bin.push_back(p);
          }
      nDeadLayers += T.dead_layer.size() > before;
    }

    const std::shared_ptr<const Geom> geom = geometry(iSetup);
    T.geom_md5 = geom->md5;
    T.geom_version = geometryVersion_;
    T.geom_bin = &geom->bin;
    if (!seedsTag_.label().empty())
      T.input_seeds = &iEvent.get(seedsToken_).seeds();
    if (outputTracks_)
      T.output_tracks = &outputHandle->tracks();
    if (settings_) {
      std::call_once(settingsOnce_,
                     [&] { settingsValue_ = readSettings(*outputHandle.provenance(), iEvent.processHistory()); });
      T.write_config = true;
      T.json_path = settingsValue_.json_path;
      T.json_md5 = settingsValue_.json_md5;
      T.building_routine = settingsValue_.building_routine;
      T.seed_cleaning = settingsValue_.seed_cleaning;
      T.remove_duplicates = settingsValue_.remove_duplicates;
      T.backward_fit_in_cmssw = settingsValue_.backward_fit_in_cmssw;
    }

    bool geomWritten = false;
    const int pass = writer->writeInputs(T, &geomWritten);

    char buf[1024];
    std::snprintf(buf,
                  sizeof(buf),
                  "MKFITINPUTS %u:%u:%llu %s hits=%lld layers=%d cluster_idx_mismatch=%lld eoh_mismatch=%d "
                  "n_hits_pixel=%d n_hits_outer=%d bs=%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g dead_bins=%zu "
                  "dead_layers=%d geom_md5=%s geom_version=%s geom_bytes=%zu geom_written=%d input_seeds=%zu pass=%d "
                  "ms=%.1f",
                  T.run,
                  T.lumi,
                  T.event,
                  module_.c_str(),
                  nHits,
                  nLayersWithHits,
                  nClusterMismatch,
                  nEohMismatch,
                  T.n_hits_pixel,
                  T.n_hits_outer,
                  T.bs_x,
                  T.bs_y,
                  T.bs_z,
                  T.bs_sigma_z,
                  T.bs_width_x,
                  T.bs_width_y,
                  T.bs_dxdz,
                  T.bs_dydz,
                  T.dead_layer.size(),
                  nDeadLayers,
                  T.geom_md5.c_str(),
                  T.geom_version.c_str(),
                  geom->bin.size(),
                  geomWritten ? 1 : 0,
                  T.input_seeds ? T.input_seeds->size() : std::size_t(0),
                  pass,
                  std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    char buf2[2048];
    std::snprintf(buf2,
                  sizeof(buf2),
                  "MKFITINPUTSBS %u:%u:%llu %s eoh=%s eoh_type=%s bs_label=%s bsp_label=%s bs_parent=%d "
                  "bsp=%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g bsp_type=%d pix_hits=%lld pix_charge_known=%lld "
                  "pix_charge_max=%lld pix_charge_zero=%lld",
                  T.run,
                  T.lumi,
                  T.event,
                  module_.c_str(),
                  T.eoh_label.c_str(),
                  eohType.c_str(),
                  T.bs_label.c_str(),
                  T.bsp_label.c_str(),
                  bsParent,
                  T.bsp_x0,
                  T.bsp_y0,
                  T.bsp_z0,
                  T.bsp_sigma_z,
                  T.bsp_width_x,
                  T.bsp_width_y,
                  T.bsp_dxdz,
                  T.bsp_dydz,
                  T.bsp_type,
                  nPix,
                  nPixChargeKnown,
                  nPixChargeMax,
                  nPixChargeZero);
    std::cout << buf << "\n" << buf2 << std::endl;
    if (outputTracks_ || settings_) {
      std::ostringstream os;
      os << "MKFITINPUTSOUT " << T.run << ":" << T.lumi << ":" << T.event << " " << module_
         << " output_tracks=" << (T.output_tracks ? T.output_tracks->size() : std::size_t(0))
         << " settings=" << (settings_ ? 1 : 0) << " building_routine=" << T.building_routine
         << " seed_cleaning=" << T.seed_cleaning << " remove_duplicates=" << T.remove_duplicates
         << " backward_fit_in_cmssw=" << T.backward_fit_in_cmssw << " json=" << T.json_path
         << " json_md5=" << T.json_md5 << "\n";
      std::cout << os.str() << std::flush;
    }
  }

  MkFitJuiceInputs::Settings MkFitJuiceInputs::readSettings(const edm::Provenance& outputProvenance,
                                                            const edm::ProcessHistory& history) const {
    Settings s;
    const edm::ParameterSet* ps = edm::getProducerParameterSet(outputProvenance, history);
    if (ps == nullptr)
      throw cms::Exception("LogicError") << "MkFitJuiceInputs: no parameter set for the producer '" << module_ << "'";
    if (ps->existsAs<std::string>("buildingRoutine"))
      s.building_routine = ps->getParameter<std::string>("buildingRoutine");
    auto flag = [ps](const char* name) -> std::int32_t {
      return ps->existsAs<bool>(name) ? (ps->getParameter<bool>(name) ? 1 : 0) : -1;
    };
    s.seed_cleaning = flag("seedCleaning");
    s.remove_duplicates = flag("removeDuplicates");
    s.backward_fit_in_cmssw = flag("backwardFitInCMSSW");

    // The iteration JSON: the MkFitIterationConfigESProducer whose ComponentName the producer's config names, from
    // this process's parameter set.
    if (!ps->existsAs<edm::ESInputTag>("config"))
      return s;
    const std::string label = ps->getParameter<edm::ESInputTag>("config").data();
    const edm::ParameterSet* proc =
        edm::pset::Registry::instance()->getMapped(moduleDescription().processConfiguration().parameterSetID());
    if (proc == nullptr || !proc->existsAs<std::vector<std::string>>("@all_esmodules"))
      return s;
    for (const auto& es : proc->getParameter<std::vector<std::string>>("@all_esmodules")) {
      const edm::ParameterSet& esps = proc->getParameterSet(es);
      if (esps.getParameter<std::string>("@module_type") != "MkFitIterationConfigESProducer" ||
          !esps.existsAs<std::string>("ComponentName") || esps.getParameter<std::string>("ComponentName") != label)
        continue;
      const edm::FileInPath fip = esps.getParameter<edm::FileInPath>("config");
      s.json_path = fip.relativePath();
      std::ifstream in(fip.fullPath(), std::ios::binary);
      const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
      cms::Digest dg;
      dg.append(bytes.data(), bytes.size());
      s.json_md5 = dg.digest().toString();
      break;
    }
    return s;
  }

}  // namespace juice

using juice::MkFitJuiceInputs;
DEFINE_FWK_MODULE(MkFitJuiceInputs);
