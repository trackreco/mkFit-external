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
#include "TKey.h"
#include "TMD5.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unistd.h>

namespace mkfit {

  const std::array<const char *, 7> kTraceFileRecordNames{
      {"TrCandMeta", "TrCandStage", "TrCandState", "TrLayerSearch", "TrHitMatch", "TrKalmanUpdate", "TrBkFitUpdate"}};

  namespace {

    constexpr const char *kEventsName = "Events";

    const std::array<const char *, 7> kCountNames{{"n_TrCandMeta",
                                                   "n_TrCandStage",
                                                   "n_TrCandState",
                                                   "n_TrLayerSearch",
                                                   "n_TrHitMatch",
                                                   "n_TrKalmanUpdate",
                                                   "n_TrBkFitUpdate"}};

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
      void set(const TraceFileEvent &ev, int p) {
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
      void fill(const TraceFileEvent &ev, int p, const std::vector<R> &v) {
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
      void fill(const TraceFileEvent &ev, int p, const TrackVec &v, const std::vector<int> *seeds_of = nullptr) {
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
        n_hits = model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
        hit = model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits that have a sim track");
        sim = model->MakeField<std::vector<std::int32_t>>("sim", "their sim track, an index into SimTracks");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "TruthHits", dir, write_options());
      }
      void fill(const TraceFileEvent &ev, int p, const std::vector<TraceFileTruth::LayerHits> &v) {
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
      void fill(const TraceFileEvent &ev, int p, const std::vector<TraceFileTruth::SeedSim> &v) {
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

    // The packed charge slot back from Hit::stripChargePerCM(), which is 0 for slot 0 and ((slot - 1) << 3) +
    // kStripMinChargePerCM otherwise (Hit has no accessor for the slot), as CmsJuice's MkFitJuiceInputs recovers it.
    std::uint8_t charge_slot_of_pcm(unsigned int cpcm) {
      return cpcm == 0 ? 0 : ((cpcm - Hit::stripMinChargePerCM()) >> 3) + 1;
    }

    // Hits, Inputs and Geometry. Names, types and descriptions as in CmsJuice's JuiceWriter.
    struct HitsTuple {
      KeyFields key;
      std::shared_ptr<std::int32_t> layer, n_hits;
      std::shared_ptr<std::vector<std::int32_t>> idx;
      std::shared_ptr<std::vector<float>> x, y, z;
      std::shared_ptr<std::vector<std::array<float, 6>>> err;
      std::shared_ptr<std::vector<std::uint32_t>> detid;
      std::shared_ptr<std::vector<std::uint16_t>> det_in_layer, charge_pcm;
      std::shared_ptr<std::vector<std::uint8_t>> span_rows, span_cols, charge_raw;
      std::unique_ptr<ROOT::RNTupleWriter> writer;

      void open(TDirectory &dir) {
        auto model = ROOT::RNTupleModel::Create();
        key.make(*model);
        layer = model->MakeField<std::int32_t>("layer");
        n_hits = model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
        idx = model->MakeField<std::vector<std::int32_t>>(
            "idx", "the hit's index as the records use it, the cluster's index in its cluster collection");
        x = model->MakeField<std::vector<float>>("x", "Hit::x()");
        y = model->MakeField<std::vector<float>>("y", "Hit::y()");
        z = model->MakeField<std::vector<float>>("z", "Hit::z()");
        err = model->MakeField<std::vector<std::array<float, 6>>>(
            "err", "Hit::errArray(), the symmetric 3x3 covariance: xx, xy, yy, xz, yz, zz");
        detid = model->MakeField<std::vector<std::uint32_t>>("detid", "the CMSSW DetId of the hit's module");
        det_in_layer = model->MakeField<std::vector<std::uint16_t>>("det_in_layer", "Hit::detIDinLayer()");
        charge_pcm = model->MakeField<std::vector<std::uint16_t>>("charge_pcm", "Hit::stripChargePerCM()");
        span_rows = model->MakeField<std::vector<std::uint8_t>>("span_rows", "Hit::spanRows()");
        span_cols = model->MakeField<std::vector<std::uint8_t>>("span_cols", "Hit::spanCols()");
        charge_raw = model->MakeField<std::vector<std::uint8_t>>(
            "charge_raw",
            "the packed charge slot charge_pcm decodes; pixels: charge per cm in units of Hit::kPixelChargeUnit, 254 "
            "that or more, 255 unknown");
        writer = ROOT::RNTupleWriter::Append(std::move(model), "Hits", dir, write_options());
      }
      void fill(const TraceFileEvent &ev, int p, const std::vector<TraceFileInputs::LayerHits> &v) {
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
          *charge_pcm = l.charge_pcm;
          *span_rows = l.span_rows;
          *span_cols = l.span_cols;
          // From charge_pcm, which decodes the same slot one to one, so that the row is whole also for hits that
          // came without charge_raw.
          charge_raw->resize(l.charge_pcm.size());
          for (std::size_t k = 0; k < l.charge_pcm.size(); ++k)
            (*charge_raw)[k] = charge_slot_of_pcm(l.charge_pcm[k]);
          writer->Fill();
        }
      }
    };

    const std::array<const char *, 8> kBsNames{
        {"bs_x", "bs_y", "bs_z", "bs_sigma_z", "bs_width_x", "bs_width_y", "bs_dxdz", "bs_dydz"}};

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
          bs[i] = model->MakeField<float>(kBsNames[i], "the beam spot of mkFit's EventOfHits (mkfit::BeamSpot)");
        n_hits_pixel =
            model->MakeField<std::int32_t>("n_hits_pixel", "size of the pixel hit vector, the pixel layers' index space");
        n_hits_outer = model->MakeField<std::int32_t>(
            "n_hits_outer", "size of the outer-tracker hit vector, the outer layers' index space");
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
      void fill(const TraceFileEvent &ev, int p, const TraceFileInputs &in) {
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
      void fill(const TraceFileEvent &ev, int p, const TraceFileGeometry &g) {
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
        n_hits = model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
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
      void fill(const TraceFileEvent &ev, int p, const std::vector<TraceFileHitOrigin::LayerHits> &v) {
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

  std::string TraceFileEvent::key_string() const {
    char buf[512];
    std::snprintf(buf, sizeof(buf), "%u:%u:%llu %s pass=%d", run, lumi, (unsigned long long)event, module.c_str(), pass);
    return buf;
  }

  //==============================================================================
  // TraceFileWriter
  //==============================================================================

  struct TraceFileWriter::Impl {
    std::unique_ptr<TFile> file;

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
      m_impl->nRec[i] = model->MakeField<std::int32_t>(kCountNames[i]);
    m_impl->outLabels =
        model->MakeField<std::vector<std::int32_t>>("out_labels", "labels (input seed indices) of the output tracks");
    m_impl->events = ROOT::RNTupleWriter::Append(std::move(model), kEventsName, dir, write_options());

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

  int TraceFileWriter::write(const TraceStore &s, const TraceFileEvent &ev, const TraceFileExtras *x) {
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

  void TraceFileWriter::write_geometry(const TraceFileEvent &ev, const TraceFileGeometry &geom) {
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

  std::vector<TraceFileEvent> trace_file_events(const std::string &fname) {
    std::vector<TraceFileEvent> evs;
    auto reader = ROOT::RNTupleReader::Open(kEventsName, fname);
    auto vRun = reader->GetView<std::uint32_t>("run");
    auto vLumi = reader->GetView<std::uint32_t>("lumi");
    auto vEvent = reader->GetView<std::uint64_t>("event");
    auto vModule = reader->GetView<std::string>("module");
    auto vPass = reader->GetView<std::int32_t>("pass");
    auto vSeedsIn = reader->GetView<std::int32_t>("n_seeds_in");
    auto vSeeds = reader->GetView<std::int32_t>("n_seeds");
    auto vTracks = reader->GetView<std::int32_t>("n_tracks");
    std::vector<ROOT::RNTupleView<std::int32_t>> vCount;
    for (int k = 0; k < 7; ++k)
      vCount.push_back(reader->GetView<std::int32_t>(kCountNames[k]));
    auto vOut = reader->GetView<std::vector<std::int32_t>>("out_labels");
    for (auto i : reader->GetEntryRange()) {
      TraceFileEvent ev;
      ev.run = vRun(i);
      ev.lumi = vLumi(i);
      ev.event = vEvent(i);
      ev.module = vModule(i);
      ev.pass = vPass(i);
      ev.n_seeds_in = vSeedsIn(i);
      ev.n_seeds = vSeeds(i);
      ev.n_tracks = vTracks(i);
      for (int k = 0; k < 7; ++k)
        ev.n_rec[k] = vCount[k](i);
      const auto &out = vOut(i);
      ev.out_labels.assign(out.begin(), out.end());
      evs.push_back(std::move(ev));
    }
    return evs;
  }

  namespace {

    // Reads the RNTuple of record type R into the vector vec of the stores. The
    // records of one event are contiguous in a file of CmsJuice's JuiceWriter, so
    // the key is looked up only when it changes; any order would load correctly.
    template <class R>
    void load_records(const std::string &fname,
                      int k,
                      std::vector<R> TraceStore::*vec,
                      const std::vector<TraceFileEvent> &events,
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
                                    const std::vector<TraceFileEvent> &events,
                                    const std::function<TraceStore *(int)> &store_for) {
    const auto t0 = std::chrono::steady_clock::now();
    TraceFileLoadInfo info;

    std::map<Key, int> index;
    std::vector<TraceStore *> stores;
    for (int e = 0; e < (int)events.size(); ++e) {
      const TraceFileEvent &ev = events[e];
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

  //==============================================================================
  // Seeds, Tracks and the truth
  //==============================================================================

  namespace {

    bool file_has_rntuple(TFile &f, const char *name) {
      const TKey *k = f.GetKey(name);
      return k && std::strcmp(k->GetClassName(), "ROOT::RNTuple") == 0;
    }

    // A track from its row of Seeds, Tracks or SimTracks.
    Track make_track(int label,
                     const TrackState &state,
                     float chi2,
                     float score,
                     std::uint32_t status,
                     int n_found,
                     const std::vector<std::int32_t> &lyr,
                     const std::vector<std::int32_t> &idx) {
      Track t(state, chi2, label, 0, nullptr);
      const int n = lyr.size();
      t.resizeHits(n, n_found);
      for (int h = 0; h < n; ++h)
        t.setHitIdxAtPos(h, HitOnTrack(idx[h], lyr[h]));
      t.setScore(score);
      Track::Status st;
      std::memcpy(static_cast<void *>(&st), &status, sizeof(std::uint32_t));
      t.setStatus(st);
      return t;
    }

    // Calls row(event index, entry) for every entry of the RNTuple name, the event found by the entry's key; entries
    // whose key has no event are counted in n_orphans, or throw when orphans_throw.
    template <class F>
    void for_each_row(ROOT::RNTupleReader &reader,
                      const char *name,
                      const std::map<Key, int> &index,
                      bool orphans_throw,
                      long long &n_orphans,
                      F &&row) {
      auto vRun = reader.GetView<std::uint32_t>("run");
      auto vLumi = reader.GetView<std::uint32_t>("lumi");
      auto vEvent = reader.GetView<std::uint64_t>("event");
      auto vModule = reader.GetView<std::string>("module");
      auto vPass = reader.GetView<std::int32_t>("pass");
      Key last;
      int idx = -2;
      for (auto i : reader.GetEntryRange()) {
        Key k{vRun(i), vLumi(i), vEvent(i), vModule(i), vPass(i)};
        if (idx == -2 || k != last) {
          auto it = index.find(k);
          idx = it == index.end() ? -1 : it->second;
          last = k;
        }
        if (idx < 0) {
          if (orphans_throw)
            throw std::runtime_error(std::string("trace_file_load_extras: an entry of ") + name +
                                     " has no entry in Events");
          ++n_orphans;
          continue;
        }
        row(idx, i);
      }
    }

    // Reads Seeds, Tracks or SimTracks into (extras[e].*member)(...) via get(e).
    template <class G>
    void load_tracks(const std::string &fname,
                     const char *name,
                     const std::map<Key, int> &index,
                     bool orphans_throw,
                     long long &n_orphans,
                     G &&get) {
      auto reader = ROOT::RNTupleReader::Open(name, fname);
      auto vIdx = reader->GetView<std::int32_t>("idx");
      auto vLabel = reader->GetView<std::int32_t>("label");
      auto vState = reader->GetView<TrackState>("state");
      auto vChi2 = reader->GetView<float>("chi2");
      auto vScore = reader->GetView<float>("score");
      auto vStatus = reader->GetView<std::uint32_t>("status");
      auto vNFound = reader->GetView<std::int32_t>("n_found");
      auto vLyr = reader->GetView<std::vector<std::int32_t>>("hit_lyr");
      auto vHit = reader->GetView<std::vector<std::int32_t>>("hit_idx");
      for_each_row(*reader, name, index, orphans_throw, n_orphans, [&](int e, ROOT::NTupleSize_t i) {
        TrackVec &v = get(e);
        if (vIdx(i) != (int)v.size())
          throw std::runtime_error(std::string("trace_file_load_extras: ") + name + " entry " + std::to_string(i) +
                                   " has idx " + std::to_string(vIdx(i)) + ", expected " + std::to_string(v.size()));
        v.push_back(make_track(vLabel(i), vState(i), vChi2(i), vScore(i), vStatus(i), vNFound(i), vLyr(i), vHit(i)));
      });
    }

  }  // namespace

  std::vector<std::string> trace_file_truth_sources(const std::string &fname) {
    std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
    if (!f || f->IsZombie())
      throw std::runtime_error("trace_file_truth_sources: cannot open " + fname);
    std::vector<std::string> out;
    if (file_has_rntuple(*f, "TruthHits") && file_has_rntuple(*f, "SimTracks") && file_has_rntuple(*f, "TruthSeeds"))
      out.push_back("tp");
    std::set<std::string> named;
    for (TObject *o : *f->GetListOfKeys()) {
      const std::string n = o->GetName();
      if (n.rfind("TruthHits_", 0) != 0)
        continue;
      const std::string src = n.substr(10);
      if (file_has_rntuple(*f, n.c_str()) && file_has_rntuple(*f, ("SimTracks_" + src).c_str()) &&
          file_has_rntuple(*f, ("TruthSeeds_" + src).c_str()))
        named.insert(src);
    }
    out.insert(out.end(), named.begin(), named.end());
    return out;
  }

  TraceFileExtrasInfo trace_file_load_extras(const std::string &fname,
                                             const std::vector<TraceFileEvent> &events,
                                             std::vector<TraceFileExtras> &extras,
                                             const std::string &truth_source) {
    const auto t0 = std::chrono::steady_clock::now();
    TraceFileExtrasInfo info;
    extras.clear();
    extras.resize(events.size());

    std::map<Key, int> index;
    for (int e = 0; e < (int)events.size(); ++e)
      index.emplace(Key{events[e].run, events[e].lumi, events[e].event, events[e].module, events[e].pass}, e);

    std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
    if (!f || f->IsZombie())
      throw std::runtime_error("trace_file_load_extras: cannot open " + fname);

    info.file_has_tracks = file_has_rntuple(*f, "Seeds") && file_has_rntuple(*f, "Tracks");
    // The truth source: "tp" is TruthHits, SimTracks, TruthSeeds; another is TruthHits_<source> ... .
    const bool named = !truth_source.empty() && truth_source != "tp";
    const std::string sfx = named ? "_" + truth_source : "";
    const std::string nTruthHits = "TruthHits" + sfx, nSimTracks = "SimTracks" + sfx, nTruthSeeds = "TruthSeeds" + sfx,
                      nSimHitStates = "SimHitStates" + sfx;
    info.file_has_truth = file_has_rntuple(*f, nTruthHits.c_str()) && file_has_rntuple(*f, nSimTracks.c_str()) &&
                          file_has_rntuple(*f, nTruthSeeds.c_str());
    if (!info.file_has_truth) {
      const std::vector<std::string> srcs = trace_file_truth_sources(fname);
      if (named || !srcs.empty()) {
        std::string have;
        for (const auto &x : srcs)
          have += (have.empty() ? "" : ", ") + x;
        throw std::runtime_error("trace_file_load_extras: " + fname + " has no truth source '" +
                                 (truth_source.empty() ? std::string("tp") : truth_source) + "'; it has: " +
                                 (have.empty() ? std::string("none") : have));
      }
    } else {
      info.truth_source = named ? truth_source : "tp";
    }

    if (info.file_has_tracks) {
      long long none = 0;
      load_tracks(fname, "Seeds", index, true, none, [&](int e) -> TrackVec & { return extras[e].seeds; });
      load_tracks(fname, "Tracks", index, true, none, [&](int e) -> TrackVec & { return extras[e].tracks; });
      {
        auto reader = ROOT::RNTupleReader::Open("Tracks", fname);
        if (reader->GetDescriptor().FindFieldId("seed_idx") != ROOT::kInvalidDescriptorId) {
          auto vSeedIdx = reader->GetView<std::int32_t>("seed_idx");
          for_each_row(*reader, "Tracks", index, true, none, [&](int e, ROOT::NTupleSize_t i) {
            extras[e].track_seed_idx.push_back(vSeedIdx(i));
          });
        }
      }
      for (int e = 0; e < (int)events.size(); ++e) {
        TraceFileExtras &x = extras[e];
        if ((int)x.seeds.size() != events[e].n_seeds || (int)x.tracks.size() != events[e].n_tracks)
          throw std::runtime_error("trace_file_load_extras: " + events[e].key_string() + ": " +
                                   std::to_string(x.seeds.size()) + " seeds and " + std::to_string(x.tracks.size()) +
                                   " tracks, Events says " + std::to_string(events[e].n_seeds) + " and " +
                                   std::to_string(events[e].n_tracks));
        x.has_seeds = x.has_tracks = true;
        ++info.n_with_seeds;
        ++info.n_with_tracks;
      }
    }

    if (info.file_has_truth) {
      // The truth's passes are its own; an event takes the truth of the same pass.
      load_tracks(fname, nSimTracks.c_str(), index, false, info.n_orphans, [&](int e) -> TrackVec & {
        extras[e].has_truth = true;
        return extras[e].truth.simTracks;
      });
      for (auto &x : extras)
        x.truth.source = info.truth_source;
      {
        auto reader = ROOT::RNTupleReader::Open(nTruthHits, fname);
        auto vLayer = reader->GetView<std::int32_t>("layer");
        auto vNHits = reader->GetView<std::int32_t>("n_hits");
        auto vHit = reader->GetView<std::vector<std::int32_t>>("hit");
        auto vSim = reader->GetView<std::vector<std::int32_t>>("sim");
        for_each_row(*reader, nTruthHits.c_str(), index, false, info.n_orphans, [&](int e, ROOT::NTupleSize_t i) {
          extras[e].has_truth = true;
          TraceFileTruth::LayerHits &l = extras[e].truth.layers.emplace_back();
          l.layer = vLayer(i);
          l.n_hits = vNHits(i);
          const auto &h = vHit(i);
          const auto &sm = vSim(i);
          l.hit.assign(h.begin(), h.end());
          l.sim.assign(sm.begin(), sm.end());
        });
      }
      {
        auto reader = ROOT::RNTupleReader::Open(nTruthSeeds, fname);
        auto vSeed = reader->GetView<std::int32_t>("seed");
        auto vSim = reader->GetView<std::int32_t>("sim");
        auto vSimFrac = reader->GetView<float>("sim_frac");
        auto vBest = reader->GetView<std::int32_t>("best_sim");
        auto vBestFrac = reader->GetView<float>("best_frac");
        // A named source's TruthSeeds also has the seeds' hits.
        const bool seedHits = named;
        std::unique_ptr<ROOT::RNTupleView<std::vector<std::int32_t>>> vLyr, vIdx;
        if (seedHits) {
          vLyr = std::make_unique<ROOT::RNTupleView<std::vector<std::int32_t>>>(
              reader->GetView<std::vector<std::int32_t>>("hit_lyr"));
          vIdx = std::make_unique<ROOT::RNTupleView<std::vector<std::int32_t>>>(
              reader->GetView<std::vector<std::int32_t>>("hit_idx"));
        }
        for_each_row(*reader, nTruthSeeds.c_str(), index, false, info.n_orphans, [&](int e, ROOT::NTupleSize_t i) {
          TraceFileTruth::SeedSim &t = extras[e].truth.seeds.emplace_back();
          t.seed = vSeed(i);
          t.sim = vSim(i);
          t.sim_frac = vSimFrac(i);
          t.best_sim = vBest(i);
          t.best_frac = vBestFrac(i);
          if (seedHits) {
            const auto &l = (*vLyr)(i);
            const auto &x = (*vIdx)(i);
            t.hit_lyr.assign(l.begin(), l.end());
            t.hit_idx.assign(x.begin(), x.end());
          }
        });
      }
      if (named && file_has_rntuple(*f, nSimHitStates.c_str())) {
        auto reader = ROOT::RNTupleReader::Open(nSimHitStates, fname);
        auto vLayer = reader->GetView<std::int32_t>("layer");
        auto vNHits = reader->GetView<std::int32_t>("n_hits");
        auto vHit = reader->GetView<std::vector<std::int32_t>>("hit");
        auto vSh = reader->GetView<std::vector<std::int32_t>>("sh_idx");
        auto vX = reader->GetView<std::vector<float>>("x");
        auto vY = reader->GetView<std::vector<float>>("y");
        auto vZ = reader->GetView<std::vector<float>>("z");
        auto vPx = reader->GetView<std::vector<float>>("px");
        auto vPy = reader->GetView<std::vector<float>>("py");
        auto vPz = reader->GetView<std::vector<float>>("pz");
        auto vQ = reader->GetView<std::vector<std::int8_t>>("ts_q");
        auto vPar = reader->GetView<std::vector<std::array<float, 6>>>("ts_par");
        auto vLinked = reader->GetView<std::vector<std::int8_t>>("linked");
        for_each_row(*reader, nSimHitStates.c_str(), index, false, info.n_orphans, [&](int e, ROOT::NTupleSize_t i) {
          extras[e].truth.has_sim_hit_states = true;
          TraceFileTruth::LayerSimHitStates &l = extras[e].truth.sim_hit_states.emplace_back();
          l.layer = vLayer(i);
          l.n_hits = vNHits(i);
          auto cp = [](auto &to, const auto &from) { to.assign(from.begin(), from.end()); };
          cp(l.hit, vHit(i));
          cp(l.sh_idx, vSh(i));
          cp(l.x, vX(i));
          cp(l.y, vY(i));
          cp(l.z, vZ(i));
          cp(l.px, vPx(i));
          cp(l.py, vPy(i));
          cp(l.pz, vPz(i));
          cp(l.ts_q, vQ(i));
          cp(l.ts_par, vPar(i));
          cp(l.linked, vLinked(i));
          const std::size_t n = l.hit.size();
          for (std::size_t sz : {l.sh_idx.size(), l.x.size(), l.px.size(), l.ts_q.size(), l.ts_par.size(),
                                 l.linked.size()})
            if (sz != n)
              throw std::runtime_error("trace_file_load_extras: a " + nSimHitStates +
                                       " entry with fields of different lengths");
        });
      }
      for (const TraceFileExtras &x : extras)
        info.n_with_truth += x.has_truth;
    }

    info.file_has_inputs = file_has_rntuple(*f, "Hits") && file_has_rntuple(*f, "Inputs");
    if (info.file_has_inputs) {
      // The inputs' passes are their own; an event takes the inputs of the same pass.
      {
        auto reader = ROOT::RNTupleReader::Open("Hits", fname);
        auto vLayer = reader->GetView<std::int32_t>("layer");
        auto vNHits = reader->GetView<std::int32_t>("n_hits");
        auto vIdx = reader->GetView<std::vector<std::int32_t>>("idx");
        auto vX = reader->GetView<std::vector<float>>("x");
        auto vY = reader->GetView<std::vector<float>>("y");
        auto vZ = reader->GetView<std::vector<float>>("z");
        auto vErr = reader->GetView<std::vector<std::array<float, 6>>>("err");
        auto vDetId = reader->GetView<std::vector<std::uint32_t>>("detid");
        auto vDet = reader->GetView<std::vector<std::uint16_t>>("det_in_layer");
        auto vCharge = reader->GetView<std::vector<std::uint16_t>>("charge_pcm");
        auto vRows = reader->GetView<std::vector<std::uint8_t>>("span_rows");
        auto vCols = reader->GetView<std::vector<std::uint8_t>>("span_cols");
        // The packed charge slot, when the file has it (written since 2026-12-15, CMSSW 29d7661b855).
        const bool has_raw = reader->GetDescriptor().FindFieldId("charge_raw") != ROOT::kInvalidDescriptorId;
        using VU8 = ROOT::RNTupleView<std::vector<std::uint8_t>>;
        std::unique_ptr<VU8> vRaw;
        if (has_raw)
          vRaw = std::make_unique<VU8>(reader->GetView<std::vector<std::uint8_t>>("charge_raw"));
        for_each_row(*reader, "Hits", index, false, info.n_orphans, [&](int e, ROOT::NTupleSize_t i) {
          extras[e].has_hits = true;
          TraceFileInputs::LayerHits &l = extras[e].inputs.layers.emplace_back();
          l.layer = vLayer(i);
          l.n_hits = vNHits(i);
          const auto &idx = vIdx(i);
          l.idx.assign(idx.begin(), idx.end());
          l.x = vX(i);
          l.y = vY(i);
          l.z = vZ(i);
          l.err = vErr(i);
          l.detid = vDetId(i);
          l.det_in_layer = vDet(i);
          l.charge_pcm = vCharge(i);
          l.span_rows = vRows(i);
          l.span_cols = vCols(i);
          if (has_raw)
            l.charge_raw = (*vRaw)(i);
          const std::size_t n = l.idx.size();
          for (std::size_t s : {l.x.size(), l.y.size(), l.z.size(), l.err.size(), l.detid.size(), l.det_in_layer.size(),
                                l.charge_pcm.size(), l.span_rows.size(), l.span_cols.size(),
                                has_raw ? l.charge_raw.size() : n})
            if (s != n)
              throw std::runtime_error("trace_file_load_extras: a Hits entry with fields of different lengths");
        });
      }
      {
        auto reader = ROOT::RNTupleReader::Open("Inputs", fname);
        std::vector<ROOT::RNTupleView<float>> vBs;
        for (const char *n : kBsNames)
          vBs.push_back(reader->GetView<float>(n));
        auto vPix = reader->GetView<std::int32_t>("n_hits_pixel");
        auto vOut = reader->GetView<std::int32_t>("n_hits_outer");
        auto vNPhi = reader->GetView<std::int32_t>("n_phi_bins");
        auto vDL = reader->GetView<std::vector<std::int32_t>>("dead_layer");
        auto vDQ = reader->GetView<std::vector<std::int32_t>>("dead_q_bin");
        auto vDP = reader->GetView<std::vector<std::int32_t>>("dead_phi_bin");
        auto vMd5 = reader->GetView<std::string>("geom_md5");
        auto vVer = reader->GetView<std::string>("geom_version");
        for_each_row(*reader, "Inputs", index, false, info.n_orphans, [&](int e, ROOT::NTupleSize_t i) {
          TraceFileExtras &x = extras[e];
          x.has_inputs = true;
          TraceFileInputs &in = x.inputs;
          in.beam_spot = BeamSpot(vBs[0](i), vBs[1](i), vBs[2](i), vBs[3](i), vBs[4](i), vBs[5](i), vBs[6](i), vBs[7](i));
          in.n_hits_pixel = vPix(i);
          in.n_hits_outer = vOut(i);
          in.n_phi_bins = vNPhi(i);
          const auto &dl = vDL(i), &dq = vDQ(i), &dp = vDP(i);
          in.dead_layer.assign(dl.begin(), dl.end());
          in.dead_q_bin.assign(dq.begin(), dq.end());
          in.dead_phi_bin.assign(dp.begin(), dp.end());
          in.geom_md5 = vMd5(i);
          in.geom_version = vVer(i);
        });
      }
      for (const TraceFileExtras &x : extras) {
        info.n_with_hits += x.has_hits;
        info.n_with_inputs += x.has_inputs;
      }
    }

    info.file_has_hit_origin = file_has_rntuple(*f, "TruthHitOrigin");
    if (info.file_has_hit_origin) {
      auto reader = ROOT::RNTupleReader::Open("TruthHitOrigin", fname);
      auto vLayer = reader->GetView<std::int32_t>("layer");
      auto vNHits = reader->GetView<std::int32_t>("n_hits");
      auto vHit = reader->GetView<std::vector<std::int32_t>>("hit");
      auto vSim = reader->GetView<std::vector<std::int32_t>>("sim");
      auto vOwn = reader->GetView<std::vector<float>>("f_own");
      auto vSec = reader->GetView<std::vector<float>>("f_sec");
      auto vPu = reader->GetView<std::vector<float>>("f_pu");
      auto vUnm = reader->GetView<std::vector<float>>("f_unm");
      auto vCls = reader->GetView<std::vector<std::uint8_t>>("cls");
      auto vPdg = reader->GetView<std::vector<std::int32_t>>("sec_pdg");
      auto vProc = reader->GetView<std::vector<std::int32_t>>("sec_proc");
      // The pileup's fields, when the file has them (written since 2026-11-24, truth-way2-pu).
      const bool puf = reader->GetDescriptor().FindFieldId("cls_all") != ROOT::kInvalidDescriptorId;
      using VF = ROOT::RNTupleView<std::vector<float>>;
      using VU8 = ROOT::RNTupleView<std::vector<std::uint8_t>>;
      using VI = ROOT::RNTupleView<std::vector<std::int32_t>>;
      std::unique_ptr<VF> vPuOwn, vPuSec, vPuUnm;
      std::unique_ptr<VU8> vClsAll;
      std::unique_ptr<VI> vSimAll, vPdgAll, vProcAll;
      if (puf) {
        vPuOwn = std::make_unique<VF>(reader->GetView<std::vector<float>>("f_pu_own"));
        vPuSec = std::make_unique<VF>(reader->GetView<std::vector<float>>("f_pu_sec"));
        vPuUnm = std::make_unique<VF>(reader->GetView<std::vector<float>>("f_pu_unm"));
        vClsAll = std::make_unique<VU8>(reader->GetView<std::vector<std::uint8_t>>("cls_all"));
        vSimAll = std::make_unique<VI>(reader->GetView<std::vector<std::int32_t>>("sim_all"));
        vPdgAll = std::make_unique<VI>(reader->GetView<std::vector<std::int32_t>>("sec_pdg_all"));
        vProcAll = std::make_unique<VI>(reader->GetView<std::vector<std::int32_t>>("sec_proc_all"));
      }
      for_each_row(*reader, "TruthHitOrigin", index, false, info.n_orphans, [&](int e, ROOT::NTupleSize_t i) {
        extras[e].has_hit_origin = true;
        extras[e].hit_origin.has_pileup_fields = puf;
        TraceFileHitOrigin::LayerHits &l = extras[e].hit_origin.layers.emplace_back();
        l.layer = vLayer(i);
        l.n_hits = vNHits(i);
        const auto &h = vHit(i), &sm = vSim(i), &pdg = vPdg(i), &proc = vProc(i);
        l.hit.assign(h.begin(), h.end());
        l.sim.assign(sm.begin(), sm.end());
        l.f_own = vOwn(i);
        l.f_sec = vSec(i);
        l.f_pu = vPu(i);
        l.f_unm = vUnm(i);
        l.cls = vCls(i);
        l.sec_pdg.assign(pdg.begin(), pdg.end());
        l.sec_proc.assign(proc.begin(), proc.end());
        if (puf) {
          l.f_pu_own = (*vPuOwn)(i);
          l.f_pu_sec = (*vPuSec)(i);
          l.f_pu_unm = (*vPuUnm)(i);
          l.cls_all = (*vClsAll)(i);
          const auto &sa = (*vSimAll)(i), &pa = (*vPdgAll)(i), &ra = (*vProcAll)(i);
          l.sim_all.assign(sa.begin(), sa.end());
          l.sec_pdg_all.assign(pa.begin(), pa.end());
          l.sec_proc_all.assign(ra.begin(), ra.end());
        } else {
          // What a writing job without the pileup's sim hits writes.
          l.f_pu_own.assign(l.hit.size(), 0.f);
          l.f_pu_sec.assign(l.hit.size(), 0.f);
          l.f_pu_unm = l.f_pu;
          l.cls_all = l.cls;
          l.sim_all = l.sim;
          l.sec_pdg_all = l.sec_pdg;
          l.sec_proc_all = l.sec_proc;
        }
        const std::size_t n = l.hit.size();
        for (std::size_t s : {l.sim.size(), l.f_own.size(), l.f_sec.size(), l.f_pu.size(), l.f_unm.size(), l.cls.size(),
                              l.sec_pdg.size(), l.sec_proc.size(), l.f_pu_own.size(), l.f_pu_sec.size(),
                              l.f_pu_unm.size(), l.cls_all.size(), l.sim_all.size(), l.sec_pdg_all.size(),
                              l.sec_proc_all.size()})
          if (s != n)
            throw std::runtime_error("trace_file_load_extras: a TruthHitOrigin entry with fields of different lengths");
      });
      for (const TraceFileExtras &x : extras)
        info.n_with_hit_origin += x.has_hit_origin;
    }

    info.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return info;
  }

  std::vector<TraceFileGeometry> trace_file_geometries(const std::string &fname) {
    std::vector<TraceFileGeometry> geoms;
    {
      std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
      if (!f || f->IsZombie())
        throw std::runtime_error("trace_file_geometries: cannot open " + fname);
      if (!file_has_rntuple(*f, "Geometry"))
        return geoms;
    }
    auto reader = ROOT::RNTupleReader::Open("Geometry", fname);
    auto vMd5 = reader->GetView<std::string>("md5");
    auto vVer = reader->GetView<std::string>("version");
    auto vBin = reader->GetView<std::vector<std::uint8_t>>("bin");
    for (auto i : reader->GetEntryRange()) {
      TraceFileGeometry &g = geoms.emplace_back();
      g.md5 = vMd5(i);
      g.version = vVer(i);
      g.bin = vBin(i);
    }
    return geoms;
  }

  std::string trace_file_md5(const std::vector<std::uint8_t> &bytes) {
    TMD5 m;
    m.Update(bytes.data(), bytes.size());
    m.Final();
    return m.AsString();
  }

  TraceFileGeometry trace_file_geometry_of_config() {
    TraceFileGeometry g;
    g.version = Config::TrkInfo.geom_version();
    // TrackerInfo writes only into a file: a temporary one, read back and removed.
    char tmpl[] = "/tmp/mkfit-trace-geom-XXXXXX";
    const int fd = mkstemp(tmpl);
    if (fd < 0)
      throw std::runtime_error("trace_file_geometry_of_config: cannot create a temporary file");
    ::close(fd);
    try {
      Config::TrkInfo.write_bin_file(tmpl, g.version);
      std::ifstream in(tmpl, std::ios::binary);
      g.bin.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    } catch (...) {
      std::remove(tmpl);
      throw;
    }
    std::remove(tmpl);
    g.md5 = trace_file_md5(g.bin);
    return g;
  }

  Hit TraceFileInputs::make_hit(const LayerHits &lr, int k, bool is_pixel, int mc_hit_id) const {
    SMatrixSym33 err;
    float *a = err.Array();
    for (int i = 0; i < 6; ++i)
      a[i] = lr.err[k][i];
    Hit h(SVector3(lr.x[k], lr.y[k], lr.z[k]), err, mc_hit_id);
    if (is_pixel) {
      // setupAsPixel() stores the charge over kPixelChargeUnit, rounded, so slot x kPixelChargeUnit stores the slot
      // for 0 to kPixelChargeMax, and a negative charge stores kPixelChargeUnknown.
      const int slot = lr.charge_raw.empty() ? Hit::kPixelChargeUnknown : lr.charge_raw[k];
      h.setupAsPixel(lr.det_in_layer[k],
                     lr.span_rows[k],
                     lr.span_cols[k],
                     slot == Hit::kPixelChargeUnknown ? -1.f : slot * Hit::kPixelChargeUnit);
    } else
      h.setupAsStrip(lr.det_in_layer[k], lr.charge_pcm[k], lr.span_rows[k]);
    return h;
  }

  std::string trace_file_hits_digest(const Event &ev) {
    // FNV-1a over the bytes of each hit's fields.
    std::uint64_t h = 0xcbf29ce484222325ull;
    auto add = [&](const void *p, std::size_t n) {
      const unsigned char *c = static_cast<const unsigned char *>(p);
      for (std::size_t i = 0; i < n; ++i) {
        h ^= c[i];
        h *= 0x100000001b3ull;
      }
    };
    long long n = 0;
    for (int l = 0; l < (int)ev.layerHits_.size(); ++l) {
      for (int i = 0; i < (int)ev.layerHits_[l].size(); ++i) {
        const Hit &hit = ev.layerHits_[l][i];
        const unsigned int packed[4] = {hit.detIDinLayer(), hit.stripChargePerCM(), hit.spanRows(), hit.spanCols()};
        add(&l, sizeof(l));
        add(&i, sizeof(i));
        add(hit.posArray(), 3 * sizeof(float));
        add(hit.errArray(), 6 * sizeof(float));
        add(packed, sizeof(packed));
        ++n;
      }
    }
    char buf[128];
    std::snprintf(buf, sizeof(buf), "hits=%lld hash=%016llx", n, (unsigned long long)h);
    return buf;
  }

  namespace {
    // The file's event as one iteration record (index 0): the cleaned seeds, the output tracks as the final tracks,
    // each with its seed. Made by hand, not by Event::begin_iteration(), which makes the seeds the current ones and so
    // computes their sim information from hits the Event does not have yet. Metas loaded with iteration -1 (a file
    // from before TrCandMeta::iteration) get 0, and so do stages with iteration_idx -1.
    void set_iteration_record(Event &ev, const TraceFileExtras &x) {
      std::vector<int> seed_of(x.tracks.size(), -1);
      if (!x.track_seed_idx.empty()) {
        if (x.track_seed_idx.size() != x.tracks.size())
          throw std::runtime_error("trace_file_set_event: " + std::to_string(x.track_seed_idx.size()) +
                                   " seed indices for " + std::to_string(x.tracks.size()) + " tracks");
        seed_of = x.track_seed_idx;
      } else {
        // A file without seed_idx: the seed with the track's label, which must be one seed (cmsRun labels each seed
        // by its index in the input seed collection).
        std::map<int, int> by_label;
        for (int i = 0; i < (int)x.seeds.size(); ++i)
          if (!by_label.emplace(x.seeds[i].label(), i).second)
            by_label[x.seeds[i].label()] = -2;
        for (int i = 0; i < (int)x.tracks.size(); ++i) {
          auto it = by_label.find(x.tracks[i].label());
          seed_of[i] = it == by_label.end() ? -1 : it->second;
        }
      }
      for (int i = 0; i < (int)seed_of.size(); ++i)
        if (seed_of[i] < 0 || seed_of[i] >= (int)x.seeds.size())
          throw std::runtime_error("trace_file_set_event: track " + std::to_string(i) + " with label " +
                                   std::to_string(x.tracks[i].label()) + " has no single seed");

      ev.iterations_.clear();
      IterationRecord &rec = ev.iterations_.emplace_back();
      rec.seeds = x.seeds;
      rec.finalTracks = x.tracks;
      rec.finalSeedIdx = std::move(seed_of);
      ev.currentIteration_ = 0;
      ev.set_trace_iteration(0);

      int n_stamped = 0;
      for (TrCandMeta &m : ev.trCandMetas_)
        if (m.iteration < 0) {
          m.iteration = 0;
          ++n_stamped;
        }
      for (TrCandStage &s : ev.trCandStages_)
        if (s.iteration_idx < 0)
          s.iteration_idx = 0;
      if (n_stamped > 0)
        printf("trace_file_set_event: event %d: %d metas without an iteration set to 0\n", ev.evtID(), n_stamped);
    }

    // trSeeds_, trSeedIdxByMeta_ and trMetaBySeed_ from the iteration records, as Event::build_trace_maps_etc()
    // fills them, for an event without truth.
    void set_seed_maps(Event &ev) {
      ev.trSeeds_ = ev.allSeeds();
      std::vector<int> seed_offset;
      ev.trMetaBySeed_.clear();
      int n = 0;
      for (const auto &r : ev.iterations_) {
        seed_offset.push_back(n);
        n += r.seeds.size();
        ev.trMetaBySeed_.emplace_back(r.seeds.size(), -1);
      }
      ev.trSeedIdxByMeta_.assign(ev.trCandMetas_.size(), -1);
      for (int i = 0; i < (int)ev.trCandMetas_.size(); ++i) {
        const TrCandMeta &c = ev.trCandMetas_[i];
        if (c.iteration < 0 || c.iteration >= (int)ev.iterations_.size() || c.seed < 0 ||
            c.seed >= (int)ev.iterations_[c.iteration].seeds.size())
          continue;
        ev.trSeedIdxByMeta_[i] = seed_offset[c.iteration] + c.seed;
        ev.trMetaBySeed_[c.iteration][c.seed] = i;
      }
    }
  }  // namespace

  void trace_file_set_event(Event &ev, TraceFileExtras &x, int n_layers) {
    ev.seedTracks_ = x.seeds;
    if (x.has_seeds)
      set_iteration_record(ev, x);
    if (x.has_inputs)
      ev.beamSpot_ = x.inputs.beam_spot;
    if (!x.has_truth && !x.has_hits) {
      ev.build_trace_maps();
      set_seed_maps(ev);
      return;
    }

    // The index space of each layer: what the truth and the hits say, enlarged to every hit index a track or a
    // record holds.
    std::vector<int> size(n_layers, 0);
    auto need = [&](int lyr, int idx) {
      if (lyr >= 0 && lyr < n_layers && idx >= 0)
        size[lyr] = std::max(size[lyr], idx + 1);
    };
    for (const auto &l : x.truth.layers)
      if (l.layer >= 0 && l.layer < n_layers)
        size[l.layer] = std::max(size[l.layer], l.n_hits);
    for (const auto &l : x.inputs.layers)
      if (l.layer >= 0 && l.layer < n_layers)
        size[l.layer] = std::max(size[l.layer], l.n_hits);
    for (const TrackVec *tv : {&x.seeds, &x.tracks, &x.truth.simTracks})
      for (const Track &t : *tv)
        for (int h = 0; h < t.nTotalHits(); ++h)
          need(t.getHitLyr(h), t.getHitIdx(h));
    for (const TrHitMatch &m : ev.trHitMatches_)
      need(m.layer, m.hit);
    for (const TrBkFitUpdate &u : ev.trBkFitUpdates_)
      need(u.layer, u.hit);

    // A hit without a sim track points at one shared entry with mcTrackID -1; a hit with one at its own entry.
    ev.simHitsInfo_.clear();
    ev.simHitsInfo_.emplace_back(-1, -1, -1, 0);
    std::vector<std::vector<int>> mc(n_layers);
    for (const auto &l : x.truth.sim_hit_states)
      if (l.layer >= 0 && l.layer < n_layers)
        size[l.layer] = std::max(size[l.layer], l.n_hits);
    for (int l = 0; l < n_layers; ++l)
      mc[l].assign(size[l], 0);
    for (const auto &l : x.truth.layers) {
      if (l.layer < 0 || l.layer >= n_layers)
        continue;
      for (std::size_t k = 0; k < l.hit.size(); ++k) {
        const int id = ev.simHitsInfo_.size();
        ev.simHitsInfo_.emplace_back(l.sim[k], l.layer, l.hit[k], id);
        mc[l.layer][l.hit[k]] = id;
      }
    }
    // The source's sim hit states: a hit with a state and no sim track gets its own entry too (mcTrackID -1); the
    // states are parallel to simHitsInfo_, invalid (zero) where there is none.
    ev.simHitStates_.clear();
    ev.simTrackStates_.clear();
    if (x.truth.has_sim_hit_states) {
      for (const auto &l : x.truth.sim_hit_states) {
        if (l.layer < 0 || l.layer >= n_layers)
          continue;
        for (std::size_t k = 0; k < l.hit.size(); ++k)
          if (mc[l.layer][l.hit[k]] == 0) {
            const int id = ev.simHitsInfo_.size();
            ev.simHitsInfo_.emplace_back(-1, l.layer, l.hit[k], id);
            mc[l.layer][l.hit[k]] = id;
          }
      }
      ev.simHitStates_.assign(ev.simHitsInfo_.size(), SimHitState());
      ev.simTrackStates_.assign(ev.simHitsInfo_.size(), TrackState());
      for (const auto &l : x.truth.sim_hit_states) {
        if (l.layer < 0 || l.layer >= n_layers)
          continue;
        for (std::size_t k = 0; k < l.hit.size(); ++k) {
          const int id = mc[l.layer][l.hit[k]];
          ev.simHitStates_[id] = SimHitState(l.x[k], l.y[k], l.z[k], l.px[k], l.py[k], l.pz[k]);
          TrackState &ts = ev.simTrackStates_[id];
          ts.charge = l.ts_q[k];
          for (int p = 0; p < 6; ++p)
            ts.parameters[p] = l.ts_par[k][p];
        }
      }
    }
    // The hits: those of Hits as the writing job had them, an empty Hit at every other index.
    ev.layerHits_.assign(n_layers, HitVec());
    for (int l = 0; l < n_layers; ++l) {
      ev.layerHits_[l].reserve(size[l]);
      for (int i = 0; i < size[l]; ++i)
        ev.layerHits_[l].emplace_back(SVector3(), SMatrixSym33(), mc[l][i]);
    }
    for (const auto &l : x.inputs.layers) {
      if (l.layer < 0 || l.layer >= n_layers)
        continue;
      const bool pix = l.layer < Config::TrkInfo.n_layers() && Config::TrkInfo[l.layer].is_pixel();
      for (int k = 0; k < (int)l.idx.size(); ++k)
        ev.layerHits_[l.layer][l.idx[k]] = x.inputs.make_hit(l, k, pix, mc[l.layer][l.idx[k]]);
    }

    if (!x.has_truth) {
      ev.build_trace_maps();
      set_seed_maps(ev);
      return;
    }
    ev.simTracks_ = x.truth.simTracks;

    // As Shell::ProcessEventStd() leaves the Event: the record's seeds are the current ones.
    ev.filterOutMislabeledHitsInSimTracks();
    if (!ev.iterations_.empty())
      ev.setCurrentSeedTracks(ev.iterations_.front().seeds);
    apply_trace_truth(ev, ev);
    ev.build_trace_maps_etc();
  }

  long long trace_file_apply_hit_origin_rule(TraceFileExtras &x, int rule) {
    if (rule == 0)
      return 0;
    if (rule != 1 && rule != 2)
      throw std::runtime_error("trace_file_apply_hit_origin_rule: unknown rule " + std::to_string(rule));
    if (!x.has_hit_origin)
      throw std::runtime_error("trace_file_apply_hit_origin_rule: rules 1 and 2 need the hit origin (TruthHitOrigin)");
    std::set<std::pair<int, int>> secondary;  // (layer, hit)
    for (const auto &l : x.hit_origin.layers)
      for (std::size_t k = 0; k < l.hit.size(); ++k)
        if (l.cls_all[k] == TraceFileHitOrigin::kSecondary && (rule == 1 || l.f_own[k] + l.f_pu_own[k] <= 0.f))
          secondary.emplace(l.layer, l.hit[k]);
    long long n = 0;
    for (auto &l : x.truth.layers) {
      std::size_t w = 0;
      for (std::size_t k = 0; k < l.hit.size(); ++k) {
        if (secondary.count({l.layer, l.hit[k]})) {
          ++n;
          continue;
        }
        l.hit[w] = l.hit[k];
        l.sim[w] = l.sim[k];
        ++w;
      }
      l.hit.resize(w);
      l.sim.resize(w);
    }
    return n;
  }

  TraceFileExtras trace_file_extras_of(const Event &ev) {
    if (ev.iterations_.size() != 1)
      throw std::runtime_error("trace_file_extras_of: an event with " + std::to_string(ev.iterations_.size()) +
                               " iteration records; a file's event holds one");
    const IterationRecord &rec = ev.iterations_.front();
    TraceFileExtras x;
    x.has_seeds = x.has_tracks = true;
    x.seeds = rec.seeds;
    x.tracks = rec.finalTracks;
    x.track_seed_idx = rec.finalSeedIdx;

    // The inputs: every hit of the Event, its beam spot, Config::TrkInfo's md5; the standalone keeps no dead bins
    // per event.
    {
      static const TraceFileGeometry geom = trace_file_geometry_of_config();
      TraceFileInputs &in = x.inputs;
      const int n_layers = ev.layerHits_.size();
      for (int l = 0; l < n_layers; ++l) {
        const HitVec &hv = ev.layerHits_[l];
        const LayerInfo &li = Config::TrkInfo[l];
        (li.is_pixel() ? in.n_hits_pixel : in.n_hits_outer) += hv.size();
        TraceFileInputs::LayerHits &r = in.layers.emplace_back();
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
          r.charge_pcm.push_back(h.stripChargePerCM());
          r.span_rows.push_back(h.spanRows());
          r.span_cols.push_back(h.spanCols());
          r.charge_raw.push_back(charge_slot_of_pcm(h.stripChargePerCM()));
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
    TraceFileTruth &t = x.truth;
    for (int l = 0; l < (int)ev.layerHits_.size(); ++l) {
      TraceFileTruth::LayerHits &lh = t.layers.emplace_back();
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
      TraceFileTruth::SeedSim &s = t.seeds.emplace_back();
      s.seed = i;
      s.sim = ev.seedTracks_[i].label();
    }
    return x;
  }

}  // namespace mkfit
