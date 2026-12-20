#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceFile.h"

#include "RecoTracker/MkFitCore/standalone/Event.h"

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/HitStructures.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"

#include "ROOT/RNTupleModel.hxx"
#include "ROOT/RNTupleReader.hxx"
#include "ROOT/RNTupleWriteOptions.hxx"
#include "ROOT/RNTupleWriter.hxx"
#include "TDirectory.h"
#include "TFile.h"

#include <chrono>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

namespace mkfit {

  const std::array<const char *, 7> kTraceFileRecordNames{
      {"TrCandMeta", "TrCandStage", "TrCandState", "TrLayerSearch", "TrHitMatch", "TrKalmanUpdate", "TrBkFitUpdate"}};

  namespace {

    using Key = std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string, int>;

    // The key fields every RNTuple of the file starts with: names, types and
    // descriptions as in CmsJuice's JuiceWriter.
    struct KeyFields {
      std::shared_ptr<std::uint32_t> run, lumi;
      std::shared_ptr<std::uint64_t> event;
      std::shared_ptr<std::string> module;
      std::shared_ptr<std::int32_t> pass;

      void make(ROOT::RNTupleModel &m) {
        run = m.MakeField<std::uint32_t>("run");
        lumi = m.MakeField<std::uint32_t>("lumi");
        event = m.MakeField<std::uint64_t>("event");
        module = m.MakeField<std::string>("module", "label of the MkFitProducer");
        pass = m.MakeField<std::int32_t>("pass", "how often this (run, lumi, event, module) was written before");
      }
      void set(const EventFileEvent &ev, int p) {
        *run = ev.run;
        *lumi = ev.lumi;
        *event = ev.event;
        *module = ev.module;
        *pass = p;
      }
    };

    ROOT::RNTupleWriteOptions write_options() {
      ROOT::RNTupleWriteOptions opt;
      // As CmsJuice's JuiceWriter; the layout of the file does not depend on it.
      opt.SetUseImplicitMT(ROOT::RNTupleWriteOptions::EImplicitMT::kOff);
      return opt;
    }

    template <class R>
    struct RecordTuple {
      KeyFields key;
      std::shared_ptr<R> rec;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(const char *name, TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        rec = model->template MakeField<R>("rec");
        writer = ROOT::RNTupleWriter::Append(std::move(model), name, dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const std::vector<R> &v) {
        key.set(ev, p);
        for (const R &r : v) {
          *rec = r;
          writer->Fill();
        }
      }
    };

    // Seeds, Tracks, SimTracks: one entry per track. Names, types and descriptions
    // as in CmsJuice's JuiceWriter.
    struct TrackTuple {
      KeyFields key;
      std::shared_ptr<std::int32_t> idx, label, n_found, seed_idx;
      std::shared_ptr<TrackState> state;
      std::shared_ptr<float> chi2, score;
      std::shared_ptr<std::uint32_t> status;
      std::shared_ptr<std::vector<std::int32_t>> hit_lyr, hit_idx;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      // with_seed_idx: also the column seed_idx (Tracks of the standalone's writer).
      void open(const char *name, const char *what, TDirectory &dir, bool with_seed_idx = false) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        idx = model->MakeField<std::int32_t>("idx", what);
        label = model->MakeField<std::int32_t>("label");
        if (with_seed_idx)
          seed_idx = model->MakeField<std::int32_t>("seed_idx", "the track's seed, an index into Seeds");
        state = model->MakeField<TrackState>("state");
        chi2 = model->MakeField<float>("chi2");
        score = model->MakeField<float>("score");
        status = model->MakeField<std::uint32_t>("status", "mkfit::Track::Status as its 32 bits");
        n_found = model->MakeField<std::int32_t>("n_found", "found hits, as Track::nFoundHits()");
        hit_lyr = model->MakeField<std::vector<std::int32_t>>("hit_lyr",
                                                              "HitOnTrack::layer of the hits on the track, in order");
        hit_idx = model->MakeField<std::vector<std::int32_t>>("hit_idx",
                                                              "HitOnTrack::index of the hits on the track, in order");
        writer = ROOT::RNTupleWriter::Append(std::move(model), name, dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const TrackVec &v, const std::vector<int> *seeds_of = nullptr) {
        static_assert(sizeof(Track::Status) == sizeof(std::uint32_t));
        key.set(ev, p);
        for (int i = 0; i < (int)v.size(); ++i) {
          const Track &t = v[i];
          *idx = i;
          *label = t.label();
          if (seed_idx)
            *seed_idx = seeds_of && i < (int)seeds_of->size() ? (*seeds_of)[i] : -1;
          *state = t.state();
          *chi2 = t.chi2();
          *score = t.score();
          const Track::Status st = t.getStatus();
          std::memcpy(status.get(), &st, sizeof(std::uint32_t));
          *n_found = t.nFoundHits();
          const int n = t.nTotalHits();
          hit_lyr->resize(n);
          hit_idx->resize(n);
          for (int h = 0; h < n; ++h) {
            const HitOnTrack hot = t.getHitOnTrack(h);
            (*hit_lyr)[h] = hot.layer;
            (*hit_idx)[h] = hot.index;
          }
          writer->Fill();
        }
      }
    };

    struct TruthHitsTuple {
      KeyFields key;
      std::shared_ptr<std::int32_t> layer, n_hits;
      std::shared_ptr<std::vector<std::int32_t>> hit, sim;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        layer = model->MakeField<std::int32_t>("layer");
        n_hits = model->MakeField<std::int32_t>("n_hits", "the number of the layer's hits in Hits");
        hit = model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits that have a sim track");
        sim = model->MakeField<std::vector<std::int32_t>>("sim", "their sim track, an index into SimTracks");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "TruthHits", dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const std::vector<EventFileTruth::LayerHits> &v) {
        key.set(ev, p);
        for (const auto &l : v) {
          *layer = l.layer;
          *n_hits = l.n_hits;
          hit->assign(l.hit.begin(), l.hit.end());
          sim->assign(l.sim.begin(), l.sim.end());
          writer->Fill();
        }
      }
    };

    struct TruthSeedsTuple {
      KeyFields key;
      std::shared_ptr<std::int32_t> seed, sim, best_sim;
      std::shared_ptr<float> sim_frac, best_frac;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        seed = model->MakeField<std::int32_t>("seed", "index in the input seed collection, the mkFit seed's label");
        sim = model->MakeField<std::int32_t>("sim", "best sim track of the seed-to-TrackingParticle association, -1 none");
        sim_frac = model->MakeField<float>("sim_frac", "its quality, the shared fraction");
        best_sim =
            model->MakeField<std::int32_t>("best_sim", "sim track with most of the seed's clusters, at least 3; -1 none");
        best_frac = model->MakeField<float>("best_frac", "the fraction of the seed's clusters it has");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "TruthSeeds", dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const std::vector<EventFileTruth::SeedSim> &v) {
        key.set(ev, p);
        for (const auto &t : v) {
          *seed = t.seed;
          *sim = t.sim;
          *sim_frac = t.sim_frac;
          *best_sim = t.best_sim;
          *best_frac = t.best_frac;
          writer->Fill();
        }
      }
    };

    // Hits, Inputs and Geometry. Names, types and descriptions as in CmsJuice's JuiceWriter; Inputs without its
    // eoh_label, bs_label, bsp_label and bsp_ fields.
    struct HitsTuple {
      KeyFields key;
      std::shared_ptr<std::int32_t> layer, n_hits;
      std::shared_ptr<std::vector<std::int32_t>> idx;
      std::shared_ptr<std::vector<float>> x, y, z;
      std::shared_ptr<std::vector<std::array<float, 6>>> err;
      std::shared_ptr<std::vector<std::uint32_t>> detid;
      std::shared_ptr<std::vector<std::uint16_t>> det_in_layer;
      std::shared_ptr<std::vector<std::uint8_t>> charge_slot, span_rows, span_cols;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        layer = model->MakeField<std::int32_t>("layer");
        n_hits = model->MakeField<std::int32_t>("n_hits", "the number of hits in the row");
        idx = model->MakeField<std::vector<std::int32_t>>(
            "idx",
            "CMSSW's index of the hit, its cluster's index in its cluster collection, increasing; the hit's position "
            "in the row is its index in the file");
        x = model->MakeField<std::vector<float>>("x", "Hit::x()");
        y = model->MakeField<std::vector<float>>("y", "Hit::y()");
        z = model->MakeField<std::vector<float>>("z", "Hit::z()");
        err = model->MakeField<std::vector<std::array<float, 6>>>(
            "err", "Hit::errArray(), the symmetric 3x3 covariance: xx, xy, yy, xz, yz, zz");
        detid = model->MakeField<std::vector<std::uint32_t>>("detid", "the CMSSW DetId of the hit's module");
        det_in_layer = model->MakeField<std::vector<std::uint16_t>>("det_in_layer", "Hit::detIDinLayer()");
        charge_slot = model->MakeField<std::vector<std::uint8_t>>(
            "charge_slot",
            "Hit::chargeSlot(), the packed charge; pixels: charge per cm in units of Hit::kPixelChargeUnit, 254 that "
            "or more, 255 unknown; outer tracker: what Hit::stripChargePerCM() decodes");
        span_rows = model->MakeField<std::vector<std::uint8_t>>("span_rows", "Hit::spanRows()");
        span_cols = model->MakeField<std::vector<std::uint8_t>>("span_cols", "Hit::spanCols()");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "Hits", dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const std::vector<EventFileInputs::LayerHits> &v) {
        key.set(ev, p);
        for (const auto &l : v) {
          *layer = l.layer;
          *n_hits = l.n_hits;
          idx->assign(l.idx.begin(), l.idx.end());
          *x = l.x;
          *y = l.y;
          *z = l.z;
          *err = l.err;
          *detid = l.detid;
          *det_in_layer = l.det_in_layer;
          *charge_slot = l.charge_slot;
          *span_rows = l.span_rows;
          *span_cols = l.span_cols;
          writer->Fill();
        }
      }
    };

    struct InputsTuple {
      KeyFields key;
      std::shared_ptr<float> bs[8];
      std::shared_ptr<std::int32_t> n_hits_pixel, n_hits_outer, n_phi_bins;
      std::shared_ptr<std::vector<std::int32_t>> dead_layer, dead_q_bin, dead_phi_bin;
      std::shared_ptr<std::string> geom_md5, geom_version;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        for (int i = 0; i < 8; ++i)
          bs[i] = model->MakeField<float>(kEventFileBeamSpotNames[i],
                                          "the beam spot of mkFit's EventOfHits (mkfit::BeamSpot)");
        n_hits_pixel = model->MakeField<std::int32_t>(
            "n_hits_pixel", "size of the CMSSW pixel hit vector, the range of CMSSW's pixel hit indices");
        n_hits_outer = model->MakeField<std::int32_t>(
            "n_hits_outer",
            "size of the CMSSW outer-tracker hit vector, the range of CMSSW's outer-tracker hit indices");
        n_phi_bins = model->MakeField<std::int32_t>("n_phi_bins", "phi bins of a LayerOfHits");
        dead_layer =
            model->MakeField<std::vector<std::int32_t>>("dead_layer", "the layer of each dead bin of the EventOfHits");
        dead_q_bin = model->MakeField<std::vector<std::int32_t>>("dead_q_bin", "its q bin");
        dead_phi_bin = model->MakeField<std::vector<std::int32_t>>("dead_phi_bin", "its phi bin");
        geom_md5 =
            model->MakeField<std::string>("geom_md5", "md5 of TrackerInfo::write_bin_file() of the job's TrackerInfo");
        geom_version = model->MakeField<std::string>("geom_version", "the stamp written into that file");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "Inputs", dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const EventFileInputs &in) {
        key.set(ev, p);
        const BeamSpot &b = in.beam_spot;
        const float v[8] = {b.x, b.y, b.z, b.sigmaZ, b.beamWidthX, b.beamWidthY, b.dxdz, b.dydz};
        for (int i = 0; i < 8; ++i)
          *bs[i] = v[i];
        *n_hits_pixel = in.n_hits_pixel;
        *n_hits_outer = in.n_hits_outer;
        *n_phi_bins = in.n_phi_bins;
        dead_layer->assign(in.dead_layer.begin(), in.dead_layer.end());
        dead_q_bin->assign(in.dead_q_bin.begin(), in.dead_q_bin.end());
        dead_phi_bin->assign(in.dead_phi_bin.begin(), in.dead_phi_bin.end());
        *geom_md5 = in.geom_md5;
        *geom_version = in.geom_version;
        writer->Fill();
      }
    };

    struct GeometryTuple {
      KeyFields key;
      std::shared_ptr<std::string> md5, version;
      std::shared_ptr<std::vector<std::uint8_t>> bin;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        md5 = model->MakeField<std::string>("md5", "md5 of bin");
        version = model->MakeField<std::string>("version", "the stamp in the file's header");
        bin = model->MakeField<std::vector<std::uint8_t>>(
            "bin", "the file TrackerInfo::write_bin_file() writes, which TrackerInfo::read_bin_file() reads");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "Geometry", dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const EventFileGeometry &g) {
        key.set(ev, p);
        *md5 = g.md5;
        *version = g.version;
        *bin = g.bin;
        writer->Fill();
      }
    };

    // As CmsJuice's JuiceWriter's HitOriginTuple: the same fields and descriptions.
    struct HitOriginTuple {
      KeyFields key;
      std::shared_ptr<std::int32_t> layer, n_hits;
      std::shared_ptr<std::vector<std::int32_t>> hit, sim, sec_pdg, sec_proc;
      std::shared_ptr<std::vector<float>> f_own, f_sec, f_pu, f_unm;
      std::shared_ptr<std::vector<std::uint8_t>> cls;
      std::shared_ptr<std::vector<float>> f_pu_own, f_pu_sec, f_pu_unm;
      std::shared_ptr<std::vector<std::uint8_t>> cls_all;
      std::shared_ptr<std::vector<std::int32_t>> sim_all, sec_pdg_all, sec_proc_all;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        layer = model->MakeField<std::int32_t>("layer");
        n_hits = model->MakeField<std::int32_t>("n_hits", "the number of the layer's hits in Hits");
        hit = model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits with simulated charge");
        sim = model->MakeField<std::vector<std::int32_t>>(
            "sim", "the sim track (index into SimTracks) of the signal SimTrack with most of the charge, -1 none");
        f_own = model->MakeField<std::vector<float>>("f_own", "charge fraction from a SimTrack's own particle");
        f_sec = model->MakeField<std::vector<float>>("f_sec", "charge fraction from a secondary that is no SimTrack");
        f_pu = model->MakeField<std::vector<float>>("f_pu", "charge fraction from pileup (no sim hits in the job)");
        f_unm = model->MakeField<std::vector<float>>("f_unm", "signal charge fraction whose sim hit was not found");
        cls = model->MakeField<std::vector<std::uint8_t>>("cls", "the largest of 1 own, 2 secondary, 3 unknown; 0 none");
        sec_pdg = model->MakeField<std::vector<std::int32_t>>("sec_pdg", "particle type of the largest secondary, 0 none");
        sec_proc = model->MakeField<std::vector<std::int32_t>>("sec_proc", "its creating process (G4 subtype), 0 none");
        f_pu_own = model->MakeField<std::vector<float>>("f_pu_own", "charge fraction from a pileup SimTrack's own particle");
        f_pu_sec =
            model->MakeField<std::vector<float>>("f_pu_sec", "charge fraction from a pileup secondary that is no SimTrack");
        f_pu_unm = model->MakeField<std::vector<float>>("f_pu_unm",
                                                        "pileup charge fraction whose sim hit was not found or not given");
        cls_all = model->MakeField<std::vector<std::uint8_t>>(
            "cls_all", "the largest of 1 own, 2 secondary, 3 unknown over signal and pileup charge; 0 none");
        sim_all = model->MakeField<std::vector<std::int32_t>>(
            "sim_all", "as sim, over the signal and the pileup SimTracks with classified charge");
        sec_pdg_all = model->MakeField<std::vector<std::int32_t>>(
            "sec_pdg_all", "particle type of the largest signal or pileup secondary, 0 none");
        sec_proc_all =
            model->MakeField<std::vector<std::int32_t>>("sec_proc_all", "its creating process (G4 subtype), 0 none");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "TruthHitOrigin", dir, write_options());
      }
      void fill(const EventFileEvent &ev, int p, const std::vector<EventFileHitOrigin::LayerHits> &v) {
        key.set(ev, p);
        for (const auto &l : v) {
          *layer = l.layer;
          *n_hits = l.n_hits;
          hit->assign(l.hit.begin(), l.hit.end());
          sim->assign(l.sim.begin(), l.sim.end());
          *f_own = l.f_own;
          *f_sec = l.f_sec;
          *f_pu = l.f_pu;
          *f_unm = l.f_unm;
          *cls = l.cls;
          sec_pdg->assign(l.sec_pdg.begin(), l.sec_pdg.end());
          sec_proc->assign(l.sec_proc.begin(), l.sec_proc.end());
          *f_pu_own = l.f_pu_own;
          *f_pu_sec = l.f_pu_sec;
          *f_pu_unm = l.f_pu_unm;
          *cls_all = l.cls_all;
          sim_all->assign(l.sim_all.begin(), l.sim_all.end());
          sec_pdg_all->assign(l.sec_pdg_all.begin(), l.sec_pdg_all.end());
          sec_proc_all->assign(l.sec_proc_all.begin(), l.sec_proc_all.end());
          writer->Fill();
        }
      }
    };

  }  // namespace

  //==============================================================================
  // TraceFileWriter
  //==============================================================================

  struct TraceFileWriter::Impl {
    std::unique_ptr<TFile> file;

    std::unique_ptr<ROOT::RNTupleWriter> format;

    RecordTuple<TrCandMeta> metas;
    RecordTuple<TrCandStage> stages;
    RecordTuple<TrCandState> states;
    RecordTuple<TrLayerSearch> searches;
    RecordTuple<TrHitMatch> hitMatches;
    RecordTuple<TrKalmanUpdate> kalmanUpdates;
    RecordTuple<TrBkFitUpdate> bkFitUpdates;

    KeyFields evKey;
    std::shared_ptr<std::int32_t> nSeedsIn, nSeeds, nTracks;
    std::shared_ptr<std::int32_t> nRec[7];
    std::shared_ptr<std::vector<std::int32_t>> outLabels;
    std::unique_ptr<ROOT::RNTupleWriter> events;

    TrackTuple seeds, tracks, simTracks;
    TruthHitsTuple truthHits;
    TruthSeedsTuple truthSeeds;
    HitsTuple hits;
    InputsTuple inputs;
    GeometryTuple geometry;
    HitOriginTuple hitOrigin;

    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>, int> passes, truthPasses,
        inputPasses, originPasses;
    std::set<std::string> geomMd5s;
  };

  TraceFileWriter::TraceFileWriter(const std::string &fname) : m_impl(std::make_unique<Impl>()) {
    TDirectory::TContext context;  // TFile::Open makes the new file gDirectory; restore it on return
    m_impl->file.reset(TFile::Open(fname.c_str(), "RECREATE"));
    if (!m_impl->file || m_impl->file->IsZombie())
      throw std::runtime_error("TraceFileWriter: cannot create " + fname);
    TDirectory &dir = *m_impl->file;

    // Format first, with its one entry, as CmsJuice's JuiceWriter writes it.
    {
      auto model = ROOT::RNTupleModel::Create();
      auto version =
          model->MakeField<std::int32_t>("version", "the version of the file's layout, JuiceWriter::kFormatVersion");
      auto hit_index = model->MakeField<std::string>(
          "hit_index",
          "what a hit index in the file is, JuiceWriter::kHitIndex: the hit's position in the Hits row of its layer, "
          "event and module");
      m_impl->format = ROOT::RNTupleWriter::Append(std::move(model), kEventFileFormatName, dir, write_options());
      *version = kEventFileFormatVersion;
      *hit_index = kEventFileHitIndex;
      m_impl->format->Fill();
    }

    m_impl->metas.open(kTraceFileRecordNames[0], dir);
    m_impl->stages.open(kTraceFileRecordNames[1], dir);
    m_impl->states.open(kTraceFileRecordNames[2], dir);
    m_impl->searches.open(kTraceFileRecordNames[3], dir);
    m_impl->hitMatches.open(kTraceFileRecordNames[4], dir);
    m_impl->kalmanUpdates.open(kTraceFileRecordNames[5], dir);
    m_impl->bkFitUpdates.open(kTraceFileRecordNames[6], dir);

    auto model = ROOT::RNTupleModel::Create();
    m_impl->evKey.make(*model);
    m_impl->nSeedsIn = model->MakeField<std::int32_t>("n_seeds_in", "seeds given to mkFit");
    m_impl->nSeeds = model->MakeField<std::int32_t>("n_seeds", "seeds after cleaning; TrCandMeta::seed indexes them");
    m_impl->nTracks = model->MakeField<std::int32_t>("n_tracks", "mkFit's output tracks, after the duplicate cleaner");
    for (int i = 0; i < 7; ++i)
      m_impl->nRec[i] = model->MakeField<std::int32_t>(kEventFileRecordCountNames[i]);
    m_impl->outLabels =
        model->MakeField<std::vector<std::int32_t>>("out_labels", "labels (input seed indices) of the output tracks");
    m_impl->events = ROOT::RNTupleWriter::Append(std::move(model), kEventFileEventsName, dir, write_options());

    m_impl->seeds.open("Seeds", "the seed's index after mkFit's seed cleaning, TrCandMeta::seed", dir);
    m_impl->tracks.open("Tracks", "the track's index in mkFit's output", dir, true);
    m_impl->truthHits.open(dir);
    m_impl->simTracks.open("SimTracks", "the sim track's index, also its label", dir);
    m_impl->truthSeeds.open(dir);
    m_impl->hits.open(dir);
    m_impl->inputs.open(dir);
    m_impl->geometry.open(dir);
    m_impl->hitOrigin.open(dir);
  }

  TraceFileWriter::~TraceFileWriter() { close(); }

  int TraceFileWriter::write(const TraceStore &s, const EventFileEvent &ev, const EventFileExtras *x) {
    if (!m_impl->file)
      throw std::runtime_error("TraceFileWriter::write after close");
    TDirectory::TContext context;
    Impl &I = *m_impl;

    const int p = I.passes[{ev.run, ev.lumi, ev.event, ev.module}]++;

    I.metas.fill(ev, p, s.trCandMetas_);
    I.stages.fill(ev, p, s.trCandStages_);
    I.states.fill(ev, p, s.trCandStates_);
    I.searches.fill(ev, p, s.trLayerSearches_);
    I.hitMatches.fill(ev, p, s.trHitMatches_);
    I.kalmanUpdates.fill(ev, p, s.trKalmanUpdates_);
    I.bkFitUpdates.fill(ev, p, s.trBkFitUpdates_);

    I.evKey.set(ev, p);
    *I.nSeedsIn = ev.n_seeds_in;
    *I.nSeeds = ev.n_seeds;
    *I.nTracks = ev.n_tracks;
    const std::size_t sizes[7] = {s.trCandMetas_.size(),
                                  s.trCandStages_.size(),
                                  s.trCandStates_.size(),
                                  s.trLayerSearches_.size(),
                                  s.trHitMatches_.size(),
                                  s.trKalmanUpdates_.size(),
                                  s.trBkFitUpdates_.size()};
    for (int i = 0; i < 7; ++i)
      *I.nRec[i] = sizes[i];
    I.outLabels->assign(ev.out_labels.begin(), ev.out_labels.end());
    I.events->Fill();

    if (x && x->has_seeds)
      I.seeds.fill(ev, p, x->seeds);
    if (x && x->has_tracks)
      I.tracks.fill(ev, p, x->tracks, &x->track_seed_idx);
    if (x && x->has_truth) {
      const int tp = I.truthPasses[{ev.run, ev.lumi, ev.event, ev.module}]++;
      I.truthHits.fill(ev, tp, x->truth.layers);
      I.simTracks.fill(ev, tp, x->truth.simTracks);
      I.truthSeeds.fill(ev, tp, x->truth.seeds);
    }
    if (x && (x->has_hits || x->has_inputs)) {
      const int ip = I.inputPasses[{ev.run, ev.lumi, ev.event, ev.module}]++;
      if (x->has_hits)
        I.hits.fill(ev, ip, x->inputs.layers);
      if (x->has_inputs)
        I.inputs.fill(ev, ip, x->inputs);
    }
    if (x && x->has_hit_origin) {
      const int op = I.originPasses[{ev.run, ev.lumi, ev.event, ev.module}]++;
      I.hitOrigin.fill(ev, op, x->hit_origin.layers);
    }
    return p;
  }

  void TraceFileWriter::write_geometry(const EventFileEvent &ev, const EventFileGeometry &geom) {
    if (!m_impl->file)
      throw std::runtime_error("TraceFileWriter::write_geometry after close");
    Impl &I = *m_impl;
    if (!I.geomMd5s.insert(geom.md5).second)
      return;
    TDirectory::TContext context;
    // As CmsJuice's JuiceWriter: keyed by the event whose inputs brought the geometry, with their pass.
    auto it = I.inputPasses.find({ev.run, ev.lumi, ev.event, ev.module});
    I.geometry.fill(ev, it == I.inputPasses.end() ? 0 : it->second - 1, geom);
  }

  void TraceFileWriter::close() {
    if (!m_impl || !m_impl->file)
      return;
    TDirectory::TContext context;
    Impl &I = *m_impl;
    // Destroying a writer commits its RNTuple into the file.
    I.format.reset();
    I.metas.writer.reset();
    I.stages.writer.reset();
    I.states.writer.reset();
    I.searches.writer.reset();
    I.hitMatches.writer.reset();
    I.kalmanUpdates.writer.reset();
    I.bkFitUpdates.writer.reset();
    I.events.reset();
    I.seeds.writer.reset();
    I.tracks.writer.reset();
    I.truthHits.writer.reset();
    I.simTracks.writer.reset();
    I.truthSeeds.writer.reset();
    I.hits.writer.reset();
    I.inputs.writer.reset();
    I.geometry.writer.reset();
    I.hitOrigin.writer.reset();
    I.file->Close();
    I.file.reset();
  }

  //==============================================================================
  // Reading
  //==============================================================================

  namespace {

    // Reads the RNTuple of record type R into the vector vec of the stores. The
    // records of one event are contiguous in a file of CmsJuice's JuiceWriter, so
    // the key is looked up only when it changes; any order would load correctly.
    template <class R>
    void load_records(const std::string &fname,
                      int k,
                      std::vector<R> TraceStore::*vec,
                      const std::vector<EventFileEvent> &events,
                      const std::map<Key, int> &index,
                      const std::vector<TraceStore *> &stores,
                      TraceFileLoadInfo &info) {
      for (std::size_t e = 0; e < stores.size(); ++e) {
        auto &v = stores[e]->*vec;
        v.clear();
        v.reserve(events[e].n_rec[k]);
      }
      auto reader = ROOT::RNTupleReader::Open(kTraceFileRecordNames[k], fname);
      auto vRun = reader->GetView<std::uint32_t>("run");
      auto vLumi = reader->GetView<std::uint32_t>("lumi");
      auto vEvent = reader->GetView<std::uint64_t>("event");
      auto vModule = reader->GetView<std::string>("module");
      auto vPass = reader->GetView<std::int32_t>("pass");
      auto vRec = reader->GetView<R>("rec");

      int idx = -1;
      for (auto i : reader->GetEntryRange()) {
        const std::uint32_t run = vRun(i), lumi = vLumi(i);
        const std::uint64_t event = vEvent(i);
        const int pass = vPass(i);
        const std::string &module = vModule(i);
        if (idx < 0 || run != events[idx].run || lumi != events[idx].lumi || event != events[idx].event ||
            pass != events[idx].pass || module != events[idx].module) {
          auto it = index.find(Key{run, lumi, event, module, pass});
          if (it == index.end())
            throw std::runtime_error(std::string("trace_file_load: a record in ") + kTraceFileRecordNames[k] +
                                     " has no entry in Events");
          idx = it->second;
        }
        auto &v = stores[idx]->*vec;
        const R &r = vRec(i);
        if (r.id != (int)v.size())
          ++info.n_id_misplaced;
        v.push_back(r);
      }
      info.n_records += reader->GetNEntries();

      for (std::size_t e = 0; e < stores.size(); ++e) {
        if ((long long)(stores[e]->*vec).size() != events[e].n_rec[k])
          throw std::runtime_error(std::string("trace_file_load: ") + kTraceFileRecordNames[k] + " of " +
                                   events[e].key_string() + ": " + std::to_string((stores[e]->*vec).size()) +
                                   " records, Events says " + std::to_string(events[e].n_rec[k]));
      }
    }

  }  // namespace

  TraceFileLoadInfo trace_file_load(const std::string &fname,
                                    const std::vector<EventFileEvent> &events,
                                    const std::function<TraceStore *(int)> &store_for) {
    const auto t0 = std::chrono::steady_clock::now();
    event_file_check_format(fname);
    TraceFileLoadInfo info;

    std::map<Key, int> index;
    std::vector<TraceStore *> stores;
    for (int e = 0; e < (int)events.size(); ++e) {
      const EventFileEvent &ev = events[e];
      if (!ev.has_trace)
        throw std::runtime_error("trace_file_load: " + ev.key_string() + " is not an entry of Events; " + fname +
                                 " has no trace");
      if (!index.emplace(Key{ev.run, ev.lumi, ev.event, ev.module, ev.pass}, e).second)
        throw std::runtime_error("trace_file_load: " + ev.key_string() + " appears twice in Events");
      stores.push_back(store_for(e));
      if (stores.back() == nullptr)
        throw std::runtime_error("trace_file_load: no store for " + ev.key_string());
    }

    load_records(fname, 0, &TraceStore::trCandMetas_, events, index, stores, info);
    load_records(fname, 1, &TraceStore::trCandStages_, events, index, stores, info);
    load_records(fname, 2, &TraceStore::trCandStates_, events, index, stores, info);
    load_records(fname, 3, &TraceStore::trLayerSearches_, events, index, stores, info);
    load_records(fname, 4, &TraceStore::trHitMatches_, events, index, stores, info);
    load_records(fname, 5, &TraceStore::trKalmanUpdates_, events, index, stores, info);
    load_records(fname, 6, &TraceStore::trBkFitUpdates_, events, index, stores, info);

    info.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return info;
  }

  EventFileExtras trace_file_extras_of(const Event &ev) {
    if (ev.iterations_.size() != 1)
      throw std::runtime_error("trace_file_extras_of: an event with " + std::to_string(ev.iterations_.size()) +
                               " iteration records; a file's event holds one");
    const IterationRecord &rec = ev.iterations_.front();
    EventFileExtras x;
    x.has_seeds = x.has_tracks = true;
    x.seeds = rec.seeds;
    x.tracks = rec.finalTracks;
    x.track_seed_idx = rec.finalSeedIdx;

    // The inputs: every hit of the Event, its beam spot, Config::TrkInfo's md5; the standalone keeps no dead bins
    // per event.
    {
      static const EventFileGeometry geom = event_file_geometry_of_config();
      EventFileInputs &in = x.inputs;
      const int n_layers = ev.layerHits_.size();
      for (int l = 0; l < n_layers; ++l) {
        const HitVec &hv = ev.layerHits_[l];
        const LayerInfo &li = Config::TrkInfo[l];
        (li.is_pixel() ? in.n_hits_pixel : in.n_hits_outer) += hv.size();
        EventFileInputs::LayerHits &r = in.layers.emplace_back();
        r.layer = l;
        r.n_hits = hv.size();
        for (int i = 0; i < (int)hv.size(); ++i) {
          const Hit &h = hv[i];
          const float *e = h.errArray();
          r.idx.push_back(i);
          r.x.push_back(h.x());
          r.y.push_back(h.y());
          r.z.push_back(h.z());
          r.err.push_back({{e[0], e[1], e[2], e[3], e[4], e[5]}});
          r.detid.push_back((int)h.detIDinLayer() < li.n_modules() ? li.module_info(h.detIDinLayer()).detid : 0);
          r.det_in_layer.push_back(h.detIDinLayer());
          r.charge_slot.push_back(h.chargeSlot());
          r.span_rows.push_back(h.spanRows());
          r.span_cols.push_back(h.spanCols());
        }
      }
      in.beam_spot = ev.beamSpot_;
      in.n_phi_bins = LayerOfHits::axis_phi_t::c_N_end;
      in.geom_md5 = geom.md5;
      in.geom_version = geom.version;
      x.has_hits = x.has_inputs = true;
    }

    x.has_truth = !ev.simTracks_.empty();
    if (!x.has_truth)
      return x;
    EventFileTruth &t = x.truth;
    for (int l = 0; l < (int)ev.layerHits_.size(); ++l) {
      EventFileTruth::LayerHits &lh = t.layers.emplace_back();
      lh.layer = l;
      lh.n_hits = ev.layerHits_[l].size();
      for (int h = 0; h < lh.n_hits; ++h) {
        const int mc = ev.layerHits_[l][h].mcHitID();
        const int sim = mc >= 0 && mc < (int)ev.simHitsInfo_.size() ? ev.simHitsInfo_[mc].mcTrackID() : -1;
        if (sim >= 0) {
          lh.hit.push_back(h);
          lh.sim.push_back(sim);
        }
      }
    }
    t.simTracks = ev.simTracks_;
    for (int i = 0; i < (int)ev.seedTracks_.size(); ++i) {
      EventFileTruth::SeedSim &s = t.seeds.emplace_back();
      s.seed = i;
      s.sim = ev.seedTracks_[i].label();
    }
    return x;
  }

}  // namespace mkfit
