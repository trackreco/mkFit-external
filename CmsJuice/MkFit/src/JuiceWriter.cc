#include "CmsJuice/MkFit/interface/JuiceWriter.h"

#include "RecoTracker/MkFitCore/interface/Track.h"
#include "RecoTracker/MkFitCore/interface/Trace.h"

#include "ROOT/RNTupleFillStatus.hxx"
#include "ROOT/RNTupleModel.hxx"
#include "ROOT/RNTupleWriteOptions.hxx"
#include "ROOT/RNTupleWriter.hxx"
#include "ROOT/RRawPtrWriteEntry.hxx"
#include "TDirectory.h"
#include "TFile.h"
#include "TROOT.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <deque>
#include <exception>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

namespace juice {

  namespace {

    using Clock = std::chrono::steady_clock;

    double msSince(Clock::time_point t0) {
      return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    }

    // A track as the RNTuples Seeds, Tracks and SimTracks keep it.
    struct TrackRow {
      std::int32_t idx = 0;
      std::int32_t label = -1;
      mkfit::TrackState state;
      float chi2 = 0, score = 0;
      std::uint32_t status = 0;
      std::int32_t nFound = 0;
      std::vector<std::int32_t> hitLyr, hitIdx;

      void set(int i, const mkfit::Track& t) {
        static_assert(sizeof(mkfit::Track::Status) == sizeof(std::uint32_t));
        idx = i;
        label = t.label();
        state = t.state();
        chi2 = t.chi2();
        score = t.score();
        const mkfit::Track::Status st = t.getStatus();
        std::memcpy(&status, &st, sizeof(status));
        nFound = t.nFoundHits();
        const int n = t.nTotalHits();
        hitLyr.resize(n);
        hitIdx.resize(n);
        for (int h = 0; h < n; ++h) {
          const mkfit::HitOnTrack hot = t.getHitOnTrack(h);
          hitLyr[h] = hot.layer;
          hitIdx[h] = hot.index;
        }
      }
    };

    void setRows(std::vector<TrackRow>& rows, const std::vector<mkfit::Track>* tracks) {
      const std::size_t n = tracks ? tracks->size() : 0;
      rows.resize(n);
      for (std::size_t i = 0; i < n; ++i)
        rows[i].set(i, (*tracks)[i]);
    }

    // One event as the RNTuples see it: the key, the Events fields, and where its records are.
    struct Batch {
      // The records, swapped out of the caller's store (threads > 0). Unused when writing in the caller.
      mkfit::TraceStore recs;
      // The records to write: &recs, or the caller's store.
      const mkfit::TraceStore* src = nullptr;

      std::uint32_t run = 0, lumi = 0;
      std::uint64_t event = 0;
      std::string module;
      std::int32_t pass = 0;
      std::int32_t nSeedsIn = 0, nSeeds = 0, nTracks = 0;
      std::int32_t nRec[7] = {};
      std::vector<std::int32_t> outLabels;
      // The cleaned seeds and the output tracks, copied in write().
      std::vector<TrackRow> seeds, tracks;
      // The seeds given to mkFit and the producer's output tracks, in writeInputs() only.
      std::vector<TrackRow> inputSeeds, outputTracks;
      // writeInputs(): the ModuleConfig RNTuple gets the tables' settings.
      bool writeConfig = false;
      // The truth, in writeTruth() only: the tables, and their sim tracks as rows.
      const JuiceTruthTables* truth = nullptr;
      std::vector<TrackRow> simTracks;
      // mkFit's inputs, in writeInputs() only; writeGeom: the Geometry RNTuple gets the tables' geometry.
      const JuiceInputTables* inputs = nullptr;
      bool writeGeom = false;
      // The hit origin, in writeHitOrigin() only.
      const JuiceHitOriginTables* origin = nullptr;

      Clock::time_point tCall;
      double takeMs = 0;
      mutable std::atomic<long long> writeNs{0};  // summed over the RNTuples, which fill a const batch
      std::atomic<int> pending{0};                // writer threads still to fill it

      void release() {
        // Keeps the capacity: the vectors go back into a store at a later write().
        recs.clear_trace();
        outLabels.clear();
        seeds.clear();
        tracks.clear();
        src = nullptr;
        writeNs = 0;
      }
    };

    ROOT::RNTupleWriteOptions writeOptions(const JuiceWriter::Options& o) {
      ROOT::RNTupleWriteOptions opt;
      // A hang was seen in cmsRun with implicit MT in ROOT I/O called from a framework thread
      // (mkfit-notes hgcal-showers, "Several events in flight"). The writer threads give the parallelism instead.
      opt.SetUseImplicitMT(ROOT::RNTupleWriteOptions::EImplicitMT::kOff);
      opt.SetCompression(o.compression);
      opt.SetMaxUnzippedPageSize(o.maxUnzippedPageSize);
      return opt;
    }

    // The key fields every RNTuple of the file starts with. The entry binds them to the batch's values.
    void makeKeyFields(ROOT::RNTupleModel& m) {
      m.MakeField<std::uint32_t>("run");
      m.MakeField<std::uint32_t>("lumi");
      m.MakeField<std::uint64_t>("event");
      m.MakeField<std::string>("module", "label of the MkFitProducer");
      m.MakeField<std::int32_t>("pass", "how often this (run, lumi, event, module) was written before");
    }

    void bindKey(ROOT::Detail::RRawPtrWriteEntry& e, const Batch& b) {
      e.BindRawPtr("run", &b.run);
      e.BindRawPtr("lumi", &b.lumi);
      e.BindRawPtr("event", &b.event);
      e.BindRawPtr("module", &b.module);
      e.BindRawPtr("pass", &b.pass);
    }

    // One RNTuple of the file, with one entry reused for every row.
    class Tuple {
    public:
      virtual ~Tuple() = default;

      // Fills the batch's rows. Writes a full cluster into the file under fileMutex.
      void fill(const Batch& b, std::mutex& fileMutex) {
        const auto t0 = Clock::now();
        fillRows(b, fileMutex);
        b.writeNs += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - t0).count();
      }
      // Compresses the pages not yet compressed; no file access.
      void flushColumns() {
        if (m_writer)
          m_writer->FlushColumns();
      }
      // Writes the rest and commits the RNTuple into the file. Call under the file mutex.
      void commit() { m_writer.reset(); }

    protected:
      void open(std::unique_ptr<ROOT::RNTupleModel> model,
                const char* name,
                TDirectory& dir,
                const JuiceWriter::Options& o) {
        m_writer = ROOT::RNTupleWriter::Append(std::move(model), name, dir, writeOptions(o));
        m_entry = m_writer->CreateRawPtrWriteEntry();
      }
      void fillOne(std::mutex& fileMutex) {
        m_writer->FillNoFlush(*m_entry, m_status);
        if (m_status.ShouldFlushCluster()) {
          m_writer->FlushColumns();  // compression, outside the lock
          std::lock_guard<std::mutex> lock(fileMutex);
          TDirectory::TContext context;
          m_writer->FlushCluster();
        }
      }
      virtual void fillRows(const Batch& b, std::mutex& fileMutex) = 0;

      std::unique_ptr<ROOT::RNTupleWriter> m_writer;
      std::unique_ptr<ROOT::Detail::RRawPtrWriteEntry> m_entry;
      ROOT::RNTupleFillStatus m_status;
    };

    template <class R>
    class RecordTuple : public Tuple {
    public:
      using Member = std::vector<R> mkfit::TraceStore::*;

      RecordTuple(const char* name, Member member, TDirectory& dir, const JuiceWriter::Options& o) : m_member(member) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->template MakeField<R>("rec");
        open(std::move(model), name, dir, o);
        m_rec = m_entry->GetToken("rec");
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const R& r : b.src->*m_member) {
          m_entry->BindRawPtr(m_rec, &r);
          fillOne(fileMutex);
        }
      }

      Member m_member;
      ROOT::RFieldToken m_rec;
    };

    class EventsTuple : public Tuple {
    public:
      static constexpr const char* kRecNames[7] = {"n_TrCandMeta",
                                                   "n_TrCandStage",
                                                   "n_TrCandState",
                                                   "n_TrLayerSearch",
                                                   "n_TrHitMatch",
                                                   "n_TrKalmanUpdate",
                                                   "n_TrBkFitUpdate"};

      EventsTuple(TDirectory& dir, const JuiceWriter::Options& o) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("n_seeds_in", "seeds given to mkFit");
        model->MakeField<std::int32_t>("n_seeds", "seeds after cleaning; TrCandMeta::seed indexes them");
        model->MakeField<std::int32_t>("n_tracks", "mkFit's output tracks, after the duplicate cleaner");
        for (int i = 0; i < 7; ++i)
          model->MakeField<std::int32_t>(kRecNames[i]);
        model->MakeField<std::vector<std::int32_t>>("out_labels", "labels (input seed indices) of the output tracks");
        open(std::move(model), JuiceWriter::kEventsName, dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        m_entry->BindRawPtr("n_seeds_in", &b.nSeedsIn);
        m_entry->BindRawPtr("n_seeds", &b.nSeeds);
        m_entry->BindRawPtr("n_tracks", &b.nTracks);
        for (int i = 0; i < 7; ++i)
          m_entry->BindRawPtr(kRecNames[i], &b.nRec[i]);
        m_entry->BindRawPtr("out_labels", &b.outLabels);
        fillOne(fileMutex);
      }
    };

    // Seeds, Tracks or SimTracks: one entry per TrackRow of the batch member.
    class TrackTuple : public Tuple {
    public:
      using Member = std::vector<TrackRow> Batch::*;

      TrackTuple(const char* name, const char* what, Member member, TDirectory& dir, const JuiceWriter::Options& o)
          : m_member(member) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("idx", what);
        model->MakeField<std::int32_t>("label");
        model->MakeField<mkfit::TrackState>("state");
        model->MakeField<float>("chi2");
        model->MakeField<float>("score");
        model->MakeField<std::uint32_t>("status", "mkfit::Track::Status as its 32 bits");
        model->MakeField<std::int32_t>("n_found", "found hits, as Track::nFoundHits()");
        model->MakeField<std::vector<std::int32_t>>("hit_lyr", "HitOnTrack::layer of the hits on the track, in order");
        model->MakeField<std::vector<std::int32_t>>("hit_idx", "HitOnTrack::index of the hits on the track, in order");
        open(std::move(model), name, dir, o);
        for (int i = 0; i < 9; ++i)
          m_tok[i] = m_entry->GetToken(kNames[i]);
      }

    private:
      static constexpr const char* kNames[9] = {
          "idx", "label", "state", "chi2", "score", "status", "n_found", "hit_lyr", "hit_idx"};

      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const TrackRow& r : b.*m_member) {
          m_entry->BindRawPtr(m_tok[0], &r.idx);
          m_entry->BindRawPtr(m_tok[1], &r.label);
          m_entry->BindRawPtr(m_tok[2], &r.state);
          m_entry->BindRawPtr(m_tok[3], &r.chi2);
          m_entry->BindRawPtr(m_tok[4], &r.score);
          m_entry->BindRawPtr(m_tok[5], &r.status);
          m_entry->BindRawPtr(m_tok[6], &r.nFound);
          m_entry->BindRawPtr(m_tok[7], &r.hitLyr);
          m_entry->BindRawPtr(m_tok[8], &r.hitIdx);
          fillOne(fileMutex);
        }
      }

      Member m_member;
      ROOT::RFieldToken m_tok[9];
    };

    // TruthHits (TruthHits_<source>): one entry per layer of the batch's truth.
    class TruthHitsTuple : public Tuple {
    public:
      TruthHitsTuple(TDirectory& dir, const JuiceWriter::Options& o, const std::string& name = "TruthHits") {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("layer");
        model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
        model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits that have a sim track");
        model->MakeField<std::vector<std::int32_t>>("sim", "their sim track, an index into SimTracks");
        open(std::move(model), name.c_str(), dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const auto& l : b.truth->layers) {
          m_entry->BindRawPtr("layer", &l.layer);
          m_entry->BindRawPtr("n_hits", &l.n_hits);
          m_entry->BindRawPtr("hit", &l.hit);
          m_entry->BindRawPtr("sim", &l.sim);
          fillOne(fileMutex);
        }
      }
    };

    // TruthSeeds: one entry per input seed of the batch's truth. TruthSeeds_<source> (withHits): also the seed's hits.
    class TruthSeedsTuple : public Tuple {
    public:
      TruthSeedsTuple(TDirectory& dir,
                      const JuiceWriter::Options& o,
                      const std::string& name = "TruthSeeds",
                      bool withHits = false)
          : m_withHits(withHits) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("seed", "index in the input seed collection, the mkFit seed's label");
        if (withHits) {
          model->MakeField<std::int32_t>("sim", "the seed's sim track as the truth source labels it, -1 none");
          model->MakeField<float>("sim_frac", "its quality, when the source has one");
        } else {
          model->MakeField<std::int32_t>("sim", "best sim track of the seed-to-TrackingParticle association, -1 none");
          model->MakeField<float>("sim_frac", "its quality, the shared fraction");
        }
        model->MakeField<std::int32_t>("best_sim", "sim track with most of the seed's clusters, at least 3; -1 none");
        model->MakeField<float>("best_frac", "the fraction of the seed's clusters it has");
        if (withHits) {
          model->MakeField<std::vector<std::int32_t>>("hit_lyr", "mkFit's layer of the input seed's hits, in order");
          model->MakeField<std::vector<std::int32_t>>("hit_idx", "the hits' cluster indices, as the records use them");
        }
        open(std::move(model), name.c_str(), dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const auto& t : b.truth->seeds) {
          m_entry->BindRawPtr("seed", &t.seed);
          m_entry->BindRawPtr("sim", &t.sim);
          m_entry->BindRawPtr("sim_frac", &t.sim_frac);
          m_entry->BindRawPtr("best_sim", &t.best_sim);
          m_entry->BindRawPtr("best_frac", &t.best_frac);
          if (m_withHits) {
            m_entry->BindRawPtr("hit_lyr", &t.hit_lyr);
            m_entry->BindRawPtr("hit_idx", &t.hit_idx);
          }
          fillOne(fileMutex);
        }
      }

      const bool m_withHits;
    };

    // SimHitStates_<source>: one entry per layer of the batch's truth.simHitStates.
    class SimHitStatesTuple : public Tuple {
    public:
      SimHitStatesTuple(TDirectory& dir, const JuiceWriter::Options& o, const std::string& name) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("layer");
        model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
        model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits with a sim hit chosen by the source");
        model->MakeField<std::vector<std::int32_t>>("sh_idx", "the source's index of that sim hit");
        for (const char* n : {"x", "y", "z"})
          model->MakeField<std::vector<float>>(n, "the sim hit's global position (Event::simHitStates_)");
        for (const char* n : {"px", "py", "pz"})
          model->MakeField<std::vector<float>>(n, "the sim hit's global momentum at entry (Event::simHitStates_)");
        model->MakeField<std::vector<std::int8_t>>("ts_q",
                                                   "charge of the state at the sim hit (Event::simTrackStates_)");
        model->MakeField<std::vector<std::array<float, 6>>>(
            "ts_par", "its CCS parameters x, y, z, 1/pT, phi, theta; no covariance (Event::simTrackStates_)");
        model->MakeField<std::vector<std::int8_t>>(
            "linked", "1: a digi-sim link of the cluster names the sim hit; 0: none does; -1: not checked");
        open(std::move(model), name.c_str(), dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const auto& l : b.truth->simHitStates) {
          m_entry->BindRawPtr("layer", &l.layer);
          m_entry->BindRawPtr("n_hits", &l.n_hits);
          m_entry->BindRawPtr("hit", &l.hit);
          m_entry->BindRawPtr("sh_idx", &l.sh_idx);
          m_entry->BindRawPtr("x", &l.x);
          m_entry->BindRawPtr("y", &l.y);
          m_entry->BindRawPtr("z", &l.z);
          m_entry->BindRawPtr("px", &l.px);
          m_entry->BindRawPtr("py", &l.py);
          m_entry->BindRawPtr("pz", &l.pz);
          m_entry->BindRawPtr("ts_q", &l.ts_q);
          m_entry->BindRawPtr("ts_par", &l.ts_par);
          m_entry->BindRawPtr("linked", &l.linked);
          fillOne(fileMutex);
        }
      }
    };

    // SimTrackMap_<source>: one entry per event of the batch's truth.simTrackMap.
    class SimTrackMapTuple : public Tuple {
    public:
      SimTrackMapTuple(TDirectory& dir,
                       const JuiceWriter::Options& o,
                       const std::string& name,
                       const std::vector<std::string>& tpNames)
          : m_tpNames(tpNames) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::vector<std::uint32_t>>("g4_id", "per sim track, in order: SimTrack::trackId()");
        model->MakeField<std::vector<std::int32_t>>("bx", "its EncodedEventId's bunch crossing");
        model->MakeField<std::vector<std::int32_t>>("ev", "its EncodedEventId's event, 0 for the signal");
        model->MakeField<std::vector<std::int32_t>>("pdg", "SimTrack::type()");
        model->MakeField<std::vector<std::int32_t>>("proc", "its SimVertex's processType(), -1 when not found");
        model->MakeField<std::vector<std::int32_t>>("parent_g4", "its SimVertex's parentIndex(), -1 none");
        model->MakeField<std::vector<std::int32_t>>("gen", "SimTrack::genpartIndex()");
        model->MakeField<std::vector<std::int32_t>>("n_own_simhits", "its own sim hits in the tracker");
        for (const std::string& n : m_tpNames)
          model->MakeField<std::vector<std::int32_t>>(
              "tp_" + n, "the TrackingParticle listing the SimTrack among its g4Tracks, as a sim track of that source");
        open(std::move(model), name.c_str(), dir, o);
      }

      const std::vector<std::string>& tpNames() const { return m_tpNames; }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        const auto& m = b.truth->simTrackMap;
        if (!m.present || m.tp_names != m_tpNames || m.tp_index.size() != m_tpNames.size())
          throw std::runtime_error(
              "JuiceWriter::writeTruth: the source '" + b.truth->source +
              "' has a SimTrackMap, but this event's tables do not carry it with the same tp_names");
        bindKey(*m_entry, b);
        m_entry->BindRawPtr("g4_id", &m.g4_id);
        m_entry->BindRawPtr("bx", &m.bx);
        m_entry->BindRawPtr("ev", &m.ev);
        m_entry->BindRawPtr("pdg", &m.pdg);
        m_entry->BindRawPtr("proc", &m.proc);
        m_entry->BindRawPtr("parent_g4", &m.parent_g4);
        m_entry->BindRawPtr("gen", &m.gen);
        m_entry->BindRawPtr("n_own_simhits", &m.n_own_simhits);
        for (std::size_t i = 0; i < m_tpNames.size(); ++i)
          m_entry->BindRawPtr("tp_" + m_tpNames[i], &m.tp_index[i]);
        fillOne(fileMutex);
      }

      const std::vector<std::string> m_tpNames;
    };

    // Hits: one entry per layer of the batch's inputs.
    class HitsTuple : public Tuple {
    public:
      HitsTuple(TDirectory& dir, const JuiceWriter::Options& o) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("layer");
        model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
        model->MakeField<std::vector<std::int32_t>>(
            "idx", "the hit's index as the records use it, the cluster's index in its cluster collection");
        model->MakeField<std::vector<float>>("x", "Hit::x()");
        model->MakeField<std::vector<float>>("y", "Hit::y()");
        model->MakeField<std::vector<float>>("z", "Hit::z()");
        model->MakeField<std::vector<std::array<float, 6>>>(
            "err", "Hit::errArray(), the symmetric 3x3 covariance: xx, xy, yy, xz, yz, zz");
        model->MakeField<std::vector<std::uint32_t>>("detid", "the CMSSW DetId of the hit's module");
        model->MakeField<std::vector<std::uint16_t>>("det_in_layer", "Hit::detIDinLayer()");
        model->MakeField<std::vector<std::uint16_t>>("charge_pcm", "Hit::stripChargePerCM()");
        model->MakeField<std::vector<std::uint8_t>>("span_rows", "Hit::spanRows()");
        model->MakeField<std::vector<std::uint8_t>>("span_cols", "Hit::spanCols()");
        model->MakeField<std::vector<std::uint8_t>>(
            "charge_raw",
            "the packed charge slot charge_pcm decodes; pixels: charge per cm in units of Hit::kPixelChargeUnit, 254 "
            "that or more, 255 unknown");
        open(std::move(model), "Hits", dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const auto& l : b.inputs->layers) {
          m_entry->BindRawPtr("layer", &l.layer);
          m_entry->BindRawPtr("n_hits", &l.n_hits);
          m_entry->BindRawPtr("idx", &l.idx);
          m_entry->BindRawPtr("x", &l.x);
          m_entry->BindRawPtr("y", &l.y);
          m_entry->BindRawPtr("z", &l.z);
          m_entry->BindRawPtr("err", &l.err);
          m_entry->BindRawPtr("detid", &l.detid);
          m_entry->BindRawPtr("det_in_layer", &l.det_in_layer);
          m_entry->BindRawPtr("charge_pcm", &l.charge_pcm);
          m_entry->BindRawPtr("span_rows", &l.span_rows);
          m_entry->BindRawPtr("span_cols", &l.span_cols);
          m_entry->BindRawPtr("charge_raw", &l.charge_raw);
          fillOne(fileMutex);
        }
      }
    };

    // Inputs: one entry per batch with inputs.
    class InputsTuple : public Tuple {
    public:
      static constexpr const char* kBsNames[8] = {
          "bs_x", "bs_y", "bs_z", "bs_sigma_z", "bs_width_x", "bs_width_y", "bs_dxdz", "bs_dydz"};

      InputsTuple(TDirectory& dir, const JuiceWriter::Options& o) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        for (const char* n : kBsNames)
          model->MakeField<float>(n, "the beam spot of mkFit's EventOfHits (mkfit::BeamSpot)");
        model->MakeField<std::int32_t>("n_hits_pixel", "size of the pixel hit vector, the pixel layers' index space");
        model->MakeField<std::int32_t>("n_hits_outer",
                                       "size of the outer-tracker hit vector, the outer layers' index space");
        model->MakeField<std::int32_t>("n_phi_bins", "phi bins of a LayerOfHits");
        model->MakeField<std::vector<std::int32_t>>("dead_layer", "the layer of each dead bin of the EventOfHits");
        model->MakeField<std::vector<std::int32_t>>("dead_q_bin", "its q bin");
        model->MakeField<std::vector<std::int32_t>>("dead_phi_bin", "its phi bin");
        model->MakeField<std::string>("geom_md5", "md5 of TrackerInfo::write_bin_file() of the job's TrackerInfo");
        model->MakeField<std::string>("geom_version", "the stamp written into that file");
        model->MakeField<std::string>("eoh_label", "the EventOfHits product read, module:instance:process");
        model->MakeField<std::string>(
            "bs_label", "beamSpot parameter of the EventOfHits' producer, from its parameter set (provenance)");
        model->MakeField<std::string>("bsp_label",
                                      "the reco::BeamSpot product of the bsp_ fields, module:instance:process");
        for (const char* n : kBspNames)
          model->MakeField<double>(n, "that reco::BeamSpot's value; NaN when none was read");
        model->MakeField<std::int32_t>("bsp_type", "that reco::BeamSpot's type(); -100 when none was read");
        open(std::move(model), "Inputs", dir, o);
      }

      static constexpr const char* kBspNames[8] = {
          "bsp_x0", "bsp_y0", "bsp_z0", "bsp_sigma_z", "bsp_width_x", "bsp_width_y", "bsp_dxdz", "bsp_dydz"};

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        const JuiceInputTables& t = *b.inputs;
        bindKey(*m_entry, b);
        const float* bs[8] = {
            &t.bs_x, &t.bs_y, &t.bs_z, &t.bs_sigma_z, &t.bs_width_x, &t.bs_width_y, &t.bs_dxdz, &t.bs_dydz};
        for (int i = 0; i < 8; ++i)
          m_entry->BindRawPtr(kBsNames[i], bs[i]);
        m_entry->BindRawPtr("n_hits_pixel", &t.n_hits_pixel);
        m_entry->BindRawPtr("n_hits_outer", &t.n_hits_outer);
        m_entry->BindRawPtr("n_phi_bins", &t.n_phi_bins);
        m_entry->BindRawPtr("dead_layer", &t.dead_layer);
        m_entry->BindRawPtr("dead_q_bin", &t.dead_q_bin);
        m_entry->BindRawPtr("dead_phi_bin", &t.dead_phi_bin);
        m_entry->BindRawPtr("geom_md5", &t.geom_md5);
        m_entry->BindRawPtr("geom_version", &t.geom_version);
        m_entry->BindRawPtr("eoh_label", &t.eoh_label);
        m_entry->BindRawPtr("bs_label", &t.bs_label);
        m_entry->BindRawPtr("bsp_label", &t.bsp_label);
        const double* bsp[8] = {
            &t.bsp_x0, &t.bsp_y0, &t.bsp_z0, &t.bsp_sigma_z, &t.bsp_width_x, &t.bsp_width_y, &t.bsp_dxdz, &t.bsp_dydz};
        for (int i = 0; i < 8; ++i)
          m_entry->BindRawPtr(kBspNames[i], bsp[i]);
        m_entry->BindRawPtr("bsp_type", &t.bsp_type);
        fillOne(fileMutex);
      }
    };

    // Geometry: one entry per batch whose geometry is new to the file.
    class GeometryTuple : public Tuple {
    public:
      GeometryTuple(TDirectory& dir, const JuiceWriter::Options& o) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::string>("md5", "md5 of bin");
        model->MakeField<std::string>("version", "the stamp in the file's header");
        model->MakeField<std::vector<std::uint8_t>>(
            "bin", "the file TrackerInfo::write_bin_file() writes, which TrackerInfo::read_bin_file() reads");
        open(std::move(model), "Geometry", dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        if (!b.writeGeom)
          return;
        bindKey(*m_entry, b);
        m_entry->BindRawPtr("md5", &b.inputs->geom_md5);
        m_entry->BindRawPtr("version", &b.inputs->geom_version);
        m_entry->BindRawPtr("bin", b.inputs->geom_bin);
        fillOne(fileMutex);
      }
    };

    // ModuleConfig: one entry per MkFitProducer label, with its first inputs.
    class ModuleConfigTuple : public Tuple {
    public:
      ModuleConfigTuple(TDirectory& dir, const JuiceWriter::Options& o) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::string>("json_path", "the iteration JSON as configured (an edm::FileInPath)");
        model->MakeField<std::string>("json_md5", "md5 of the JSON's bytes at the module's first inputs");
        model->MakeField<std::string>("building_routine", "the producer's buildingRoutine; ? when not set");
        model->MakeField<std::int32_t>("seed_cleaning", "the producer's seedCleaning: 1, 0, -1 not set");
        model->MakeField<std::int32_t>("remove_duplicates", "the producer's removeDuplicates: 1, 0, -1 not set");
        model->MakeField<std::int32_t>("backward_fit_in_cmssw", "the producer's backwardFitInCMSSW: 1, 0, -1 not set");
        open(std::move(model), "ModuleConfig", dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        if (!b.writeConfig)
          return;
        bindKey(*m_entry, b);
        m_entry->BindRawPtr("json_path", &b.inputs->json_path);
        m_entry->BindRawPtr("json_md5", &b.inputs->json_md5);
        m_entry->BindRawPtr("building_routine", &b.inputs->building_routine);
        m_entry->BindRawPtr("seed_cleaning", &b.inputs->seed_cleaning);
        m_entry->BindRawPtr("remove_duplicates", &b.inputs->remove_duplicates);
        m_entry->BindRawPtr("backward_fit_in_cmssw", &b.inputs->backward_fit_in_cmssw);
        fillOne(fileMutex);
      }
    };

    // TruthHitOrigin: one entry per layer of the batch's hit-origin table.
    class HitOriginTuple : public Tuple {
    public:
      HitOriginTuple(TDirectory& dir, const JuiceWriter::Options& o) {
        auto model = ROOT::RNTupleModel::Create();
        makeKeyFields(*model);
        model->MakeField<std::int32_t>("layer");
        model->MakeField<std::int32_t>("n_hits", "1 + the largest index of a hit in the layer");
        model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits with simulated charge");
        model->MakeField<std::vector<std::int32_t>>(
            "sim", "the sim track (index into SimTracks) of the signal SimTrack with most of the charge, -1 none");
        model->MakeField<std::vector<float>>("f_own", "charge fraction from a SimTrack's own particle");
        model->MakeField<std::vector<float>>("f_sec", "charge fraction from a secondary that is no SimTrack");
        model->MakeField<std::vector<float>>("f_pu", "charge fraction from pileup (no sim hits in the job)");
        model->MakeField<std::vector<float>>("f_unm", "signal charge fraction whose sim hit was not found");
        model->MakeField<std::vector<std::uint8_t>>("cls", "the largest of 1 own, 2 secondary, 3 unknown; 0 none");
        model->MakeField<std::vector<std::int32_t>>("sec_pdg", "particle type of the largest secondary, 0 none");
        model->MakeField<std::vector<std::int32_t>>("sec_proc", "its creating process (G4 subtype), 0 none");
        // The pileup's part, appended after the signal's fields so that they keep their place.
        model->MakeField<std::vector<float>>("f_pu_own", "charge fraction from a pileup SimTrack's own particle");
        model->MakeField<std::vector<float>>("f_pu_sec", "charge fraction from a pileup secondary that is no SimTrack");
        model->MakeField<std::vector<float>>("f_pu_unm",
                                             "pileup charge fraction whose sim hit was not found or not given");
        model->MakeField<std::vector<std::uint8_t>>(
            "cls_all", "the largest of 1 own, 2 secondary, 3 unknown over signal and pileup charge; 0 none");
        model->MakeField<std::vector<std::int32_t>>(
            "sim_all", "as sim, over the signal and the pileup SimTracks with classified charge");
        model->MakeField<std::vector<std::int32_t>>("sec_pdg_all",
                                                    "particle type of the largest signal or pileup secondary, 0 none");
        model->MakeField<std::vector<std::int32_t>>("sec_proc_all", "its creating process (G4 subtype), 0 none");
        open(std::move(model), "TruthHitOrigin", dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        for (const auto& l : b.origin->layers) {
          m_entry->BindRawPtr("layer", &l.layer);
          m_entry->BindRawPtr("n_hits", &l.n_hits);
          m_entry->BindRawPtr("hit", &l.hit);
          m_entry->BindRawPtr("sim", &l.sim);
          m_entry->BindRawPtr("f_own", &l.f_own);
          m_entry->BindRawPtr("f_sec", &l.f_sec);
          m_entry->BindRawPtr("f_pu", &l.f_pu);
          m_entry->BindRawPtr("f_unm", &l.f_unm);
          m_entry->BindRawPtr("cls", &l.cls);
          m_entry->BindRawPtr("sec_pdg", &l.sec_pdg);
          m_entry->BindRawPtr("sec_proc", &l.sec_proc);
          m_entry->BindRawPtr("f_pu_own", &l.f_pu_own);
          m_entry->BindRawPtr("f_pu_sec", &l.f_pu_sec);
          m_entry->BindRawPtr("f_pu_unm", &l.f_pu_unm);
          m_entry->BindRawPtr("cls_all", &l.cls_all);
          m_entry->BindRawPtr("sim_all", &l.sim_all);
          m_entry->BindRawPtr("sec_pdg_all", &l.sec_pdg_all);
          m_entry->BindRawPtr("sec_proc_all", &l.sec_proc_all);
          fillOne(fileMutex);
        }
      }
    };

  }  // namespace

  struct JuiceWriter::Impl {
    Options opt;
    EventDoneFn onDone;
    std::unique_ptr<TFile> file;

    // The RNTuples in the order of their size per event, which the writer threads take them in, round robin.
    std::vector<std::unique_ptr<Tuple>> tuples;
    // The same in the file's order: created and committed in it.
    std::vector<Tuple*> fileOrder;
    // The truth RNTuples, filled by writeTruth() in its caller, one call at a time (truthMutex).
    std::vector<std::unique_ptr<Tuple>> truthTuples;
    std::mutex truthMutex;
    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>, int> truthPasses;
    // The RNTuples of the named truth sources (not "tp"), created with a source's first event; also guarded by
    // truthMutex.
    struct SourceTuples {
      std::vector<std::unique_ptr<Tuple>> tuples;
      std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>, int> passes;
      bool hasMap = false;  // SimTrackMap_<source> is among the tuples
    };
    std::map<std::string, SourceTuples> sources;
    // The input RNTuples, filled by writeInputs() in its caller, one call at a time (inputMutex).
    std::vector<std::unique_ptr<Tuple>> inputTuples;
    std::mutex inputMutex;
    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>, int> inputPasses;
    std::set<std::string> geomMd5s;       // the geometries in Geometry
    std::set<std::string> configModules;  // the module labels in ModuleConfig
    // The hit-origin RNTuple, filled by writeHitOrigin() in its caller, one call at a time (originMutex).
    std::unique_ptr<Tuple> originTuple;
    std::mutex originMutex;
    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>, int> originPasses;

    // mutex guards everything below; fileMutex the writing into the file.
    std::mutex mutex;
    std::mutex fileMutex;
    std::condition_variable cvWork;  // a batch queued, or stopping
    std::condition_variable cvFree;  // a batch released, or an error
    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>, int> passes;
    long long nEvents = 0;
    bool closed = false;
    bool stopping = false;
    std::exception_ptr error;

    // Writer threads (threads > 0).
    std::vector<std::thread> workers;
    std::vector<std::vector<Tuple*>> workerTuples;
    std::vector<std::deque<std::shared_ptr<Batch>>> queues;
    std::vector<std::shared_ptr<Batch>> freeBatches;
    int nBatches = 0;

    void setError(std::exception_ptr e) {
      std::lock_guard<std::mutex> lock(mutex);
      if (!error)
        error = e;
      cvFree.notify_all();
    }

    void eventDone(Batch& b) {
      if (!onDone)
        return;
      EventDone d;
      d.run = b.run;
      d.lumi = b.lumi;
      d.event = b.event;
      d.module = b.module;
      d.pass = b.pass;
      for (int i = 0; i < 7; ++i)
        d.n_records += b.nRec[i];
      d.take_ms = b.takeMs;
      d.write_ms = b.writeNs * 1e-6;
      d.done_ms = msSince(b.tCall);
      onDone(*b.src, d);
    }

    void workerLoop(int w) {
      for (;;) {
        std::shared_ptr<Batch> b;
        bool failed;
        {
          std::unique_lock<std::mutex> lock(mutex);
          cvWork.wait(lock, [&] { return !queues[w].empty() || stopping; });
          if (queues[w].empty())
            break;
          b = std::move(queues[w].front());
          queues[w].pop_front();
          failed = bool(error);
        }
        // After an error the batches are still taken and released, so that write() does not wait for ever.
        if (!failed) {
          try {
            for (Tuple* t : workerTuples[w])
              t->fill(*b, fileMutex);
          } catch (...) {
            setError(std::current_exception());
          }
        }
        // The last thread to finish a batch reports it. That thread fills the next batch only after the report, so
        // the reports come one at a time and in the order of the write() calls.
        if (--b->pending == 0) {
          try {
            eventDone(*b);
          } catch (...) {
            setError(std::current_exception());
          }
          b->release();
          std::lock_guard<std::mutex> lock(mutex);
          freeBatches.push_back(std::move(b));
          cvFree.notify_all();
        }
      }
      // The queue is empty and no more batches come: compress the last pages in parallel with the other threads.
      try {
        for (Tuple* t : workerTuples[w])
          t->flushColumns();
      } catch (...) {
        setError(std::current_exception());
      }
    }
  };

  JuiceWriter::JuiceWriter(const std::string& fileName, const Options& options, EventDoneFn onDone)
      : m_impl(std::make_unique<Impl>()) {
    Impl& I = *m_impl;
    I.opt = options;
    I.onDone = std::move(onDone);
    if (I.opt.threads > 0)
      ROOT::EnableThreadSafety();

    TDirectory::TContext context;  // TFile::Open makes the new file gDirectory; restore it on return
    I.file.reset(TFile::Open(fileName.c_str(), "RECREATE"));
    if (!I.file || I.file->IsZombie())
      throw std::runtime_error("JuiceWriter: cannot create " + fileName);
    TDirectory& dir = *I.file;

    // The RNTuples are created, and committed at close, in the order the file has always had them; InputSeeds came
    // last. Without the trace, the record RNTuples, Events, Seeds and Tracks are not created. The list for the
    // threads orders them by size.
    if (I.opt.trace) {
      using TS = mkfit::TraceStore;
      auto metas = std::make_unique<RecordTuple<TrCandMeta>>("TrCandMeta", &TS::trCandMetas_, dir, I.opt);
      auto stages = std::make_unique<RecordTuple<TrCandStage>>("TrCandStage", &TS::trCandStages_, dir, I.opt);
      auto states = std::make_unique<RecordTuple<TrCandState>>("TrCandState", &TS::trCandStates_, dir, I.opt);
      auto searches = std::make_unique<RecordTuple<TrLayerSearch>>("TrLayerSearch", &TS::trLayerSearches_, dir, I.opt);
      auto hits = std::make_unique<RecordTuple<TrHitMatch>>("TrHitMatch", &TS::trHitMatches_, dir, I.opt);
      auto kalman = std::make_unique<RecordTuple<TrKalmanUpdate>>("TrKalmanUpdate", &TS::trKalmanUpdates_, dir, I.opt);
      auto bkfit = std::make_unique<RecordTuple<TrBkFitUpdate>>("TrBkFitUpdate", &TS::trBkFitUpdates_, dir, I.opt);
      auto events = std::make_unique<EventsTuple>(dir, I.opt);
      auto seeds = std::make_unique<TrackTuple>(
          "Seeds", "the seed's index after mkFit's seed cleaning, TrCandMeta::seed", &Batch::seeds, dir, I.opt);
      auto tracks =
          std::make_unique<TrackTuple>("Tracks", "the track's index in mkFit's output", &Batch::tracks, dir, I.opt);
      I.fileOrder = {metas.get(),
                     stages.get(),
                     states.get(),
                     searches.get(),
                     hits.get(),
                     kalman.get(),
                     bkfit.get(),
                     events.get(),
                     seeds.get(),
                     tracks.get()};
      I.tuples.push_back(std::move(searches));
      I.tuples.push_back(std::move(states));
      I.tuples.push_back(std::move(hits));
      I.tuples.push_back(std::move(kalman));
      I.tuples.push_back(std::move(bkfit));
      I.tuples.push_back(std::move(stages));
      I.tuples.push_back(std::move(metas));
      I.tuples.push_back(std::move(events));
      I.tuples.push_back(std::move(seeds));
      I.tuples.push_back(std::move(tracks));
    }
    auto truthHits = std::make_unique<TruthHitsTuple>(dir, I.opt);
    auto simTracks = std::make_unique<TrackTuple>(
        "SimTracks", "the sim track's index, also its label", &Batch::simTracks, dir, I.opt);
    auto truthSeeds = std::make_unique<TruthSeedsTuple>(dir, I.opt);
    auto inHits = std::make_unique<HitsTuple>(dir, I.opt);
    auto inputs = std::make_unique<InputsTuple>(dir, I.opt);
    auto geometry = std::make_unique<GeometryTuple>(dir, I.opt);
    auto origin = std::make_unique<HitOriginTuple>(dir, I.opt);
    auto inputSeeds = std::make_unique<TrackTuple>(
        "InputSeeds", "the seed's index in the input seed collection", &Batch::inputSeeds, dir, I.opt);
    // Added after the older ones, so that those keep their place in the file.
    auto outputTracks = std::make_unique<TrackTuple>(
        "OutputTracks", "the track's index in the MkFitProducer's output", &Batch::outputTracks, dir, I.opt);
    auto moduleConfig = std::make_unique<ModuleConfigTuple>(dir, I.opt);
    for (Tuple* t : {static_cast<Tuple*>(truthHits.get()),
                     static_cast<Tuple*>(simTracks.get()),
                     static_cast<Tuple*>(truthSeeds.get()),
                     static_cast<Tuple*>(inHits.get()),
                     static_cast<Tuple*>(inputs.get()),
                     static_cast<Tuple*>(geometry.get()),
                     static_cast<Tuple*>(origin.get()),
                     static_cast<Tuple*>(inputSeeds.get()),
                     static_cast<Tuple*>(outputTracks.get()),
                     static_cast<Tuple*>(moduleConfig.get())})
      I.fileOrder.push_back(t);
    I.truthTuples.push_back(std::move(truthHits));
    I.truthTuples.push_back(std::move(simTracks));
    I.truthTuples.push_back(std::move(truthSeeds));
    I.inputTuples.push_back(std::move(inHits));
    I.inputTuples.push_back(std::move(inputs));
    I.inputTuples.push_back(std::move(geometry));
    I.inputTuples.push_back(std::move(inputSeeds));
    I.inputTuples.push_back(std::move(outputTracks));
    I.inputTuples.push_back(std::move(moduleConfig));
    I.originTuple = std::move(origin);

    if (I.opt.threads > 0 && !I.tuples.empty()) {
      const int n = std::min<int>(I.opt.threads, I.tuples.size());
      I.workerTuples.resize(n);
      I.queues.resize(n);
      for (std::size_t i = 0; i < I.tuples.size(); ++i)
        I.workerTuples[i % n].push_back(I.tuples[i].get());
      for (int w = 0; w < n; ++w)
        I.workers.emplace_back([this, w] { m_impl->workerLoop(w); });
    }
  }

  JuiceWriter::~JuiceWriter() {
    try {
      close();
    } catch (...) {
    }
  }

  long long JuiceWriter::nEventsWritten() const {
    std::lock_guard<std::mutex> lock(m_impl->mutex);
    return m_impl->nEvents;
  }

  int JuiceWriter::write(const mkfit::TraceStore& s, const mkfit::TraceEventInfo& info) {
    Impl& I = *m_impl;
    const auto t0 = Clock::now();
    std::unique_lock<std::mutex> lock(I.mutex);
    if (!I.opt.trace)
      throw std::runtime_error("JuiceWriter::write: the file was opened without the trace");
    if (I.closed)
      throw std::runtime_error("JuiceWriter::write after close");
    if (I.error)
      std::rethrow_exception(I.error);

    std::shared_ptr<Batch> sb;
    Batch* b;
    Batch local;  // when writing here
    const bool async = !I.workers.empty();
    if (async) {
      I.cvFree.wait(
          lock, [&] { return !I.freeBatches.empty() || I.nBatches < I.opt.maxEventsInFlight || I.error || I.closed; });
      if (I.closed)
        throw std::runtime_error("JuiceWriter::write after close");
      if (I.error)
        std::rethrow_exception(I.error);
      if (!I.freeBatches.empty()) {
        sb = std::move(I.freeBatches.back());
        I.freeBatches.pop_back();
      } else {
        sb = std::make_shared<Batch>();
        ++I.nBatches;
      }
      b = sb.get();
    } else {
      b = &local;
    }

    b->tCall = t0;
    b->run = info.run;
    b->lumi = info.lumi;
    b->event = info.event;
    b->module.assign(info.module);
    b->pass = I.passes[{info.run, info.lumi, info.event, b->module}]++;
    b->nSeedsIn = info.n_seeds_in;
    b->nSeeds = info.seeds ? info.seeds->size() : 0;
    b->nTracks = info.out_tracks ? info.out_tracks->size() : 0;
    const std::size_t sizes[7] = {s.trCandMetas_.size(),
                                  s.trCandStages_.size(),
                                  s.trCandStates_.size(),
                                  s.trLayerSearches_.size(),
                                  s.trHitMatches_.size(),
                                  s.trKalmanUpdates_.size(),
                                  s.trBkFitUpdates_.size()};
    for (int i = 0; i < 7; ++i)
      b->nRec[i] = sizes[i];
    b->outLabels.clear();
    if (info.out_tracks) {
      for (const auto& t : *info.out_tracks)
        b->outLabels.push_back(t.label());
    }
    setRows(b->seeds, info.seeds);
    setRows(b->tracks, info.out_tracks);
    ++I.nEvents;
    const int pass = b->pass;

    if (async) {
      // Take the records; the store gets the batch's empty vectors, with their capacity.
      b->recs.trCandMetas_.swap(s.trCandMetas_);
      b->recs.trCandStages_.swap(s.trCandStages_);
      b->recs.trCandStates_.swap(s.trCandStates_);
      b->recs.trLayerSearches_.swap(s.trLayerSearches_);
      b->recs.trHitMatches_.swap(s.trHitMatches_);
      b->recs.trKalmanUpdates_.swap(s.trKalmanUpdates_);
      b->recs.trBkFitUpdates_.swap(s.trBkFitUpdates_);
      b->src = &b->recs;
      b->pending = I.queues.size();
      b->takeMs = msSince(t0);
      for (auto& q : I.queues)
        q.push_back(sb);
      lock.unlock();
      I.cvWork.notify_all();
      return pass;
    }

    // No writer threads: fill every RNTuple here, under the lock (write() is thread safe).
    b->src = &s;
    for (auto& t : I.tuples)
      t->fill(*b, I.fileMutex);
    b->takeMs = msSince(t0);
    I.eventDone(*b);
    return pass;
  }

  int JuiceWriter::writeTruth(const JuiceTruthTables& truth) {
    Impl& I = *m_impl;
    const bool named = !truth.source.empty() && truth.source != "tp";
    if (named && !std::all_of(truth.source.begin(), truth.source.end(), [](char c) {
          return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9');
        }))
      throw std::runtime_error("JuiceWriter::writeTruth: the truth source '" + truth.source +
                               "' is not letters and digits");
    std::lock_guard<std::mutex> truthLock(I.truthMutex);
    Batch b;
    {
      std::lock_guard<std::mutex> lock(I.mutex);
      if (I.closed)
        throw std::runtime_error("JuiceWriter::writeTruth after close");
      if (I.error)
        std::rethrow_exception(I.error);
    }
    b.module = truth.module;
    std::vector<std::unique_ptr<Tuple>>* tuples = &I.truthTuples;
    if (named) {
      auto it = I.sources.find(truth.source);
      if (it == I.sources.end()) {
        // A new source: its RNTuples, appended to the file's order. Creating an RNTuple writes into the file.
        std::lock_guard<std::mutex> fileLock(I.fileMutex);
        TDirectory::TContext context;
        TDirectory& dir = *I.file;
        Impl::SourceTuples st;
        const std::string& n = truth.source;
        st.tuples.push_back(std::make_unique<TruthHitsTuple>(dir, I.opt, "TruthHits_" + n));
        st.tuples.push_back(std::make_unique<TrackTuple>(
            ("SimTracks_" + n).c_str(), "the sim track's index, also its label", &Batch::simTracks, dir, I.opt));
        st.tuples.push_back(std::make_unique<TruthSeedsTuple>(dir, I.opt, "TruthSeeds_" + n, true));
        st.tuples.push_back(std::make_unique<SimHitStatesTuple>(dir, I.opt, "SimHitStates_" + n));
        if (truth.simTrackMap.present) {
          for (const std::string& tn : truth.simTrackMap.tp_names)
            if (tn.empty() || !std::all_of(tn.begin(), tn.end(), [](char c) {
                  return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9');
                }))
              throw std::runtime_error("JuiceWriter::writeTruth: a tp_names entry of the source '" + n +
                                       "' is not letters and digits");
          st.tuples.push_back(
              std::make_unique<SimTrackMapTuple>(dir, I.opt, "SimTrackMap_" + n, truth.simTrackMap.tp_names));
          st.hasMap = true;
        }
        for (auto& t : st.tuples)
          I.fileOrder.push_back(t.get());
        it = I.sources.emplace(n, std::move(st)).first;
      }
      if (truth.simTrackMap.present && !it->second.hasMap)
        throw std::runtime_error("JuiceWriter::writeTruth: the source '" + truth.source +
                                 "' was created without a SimTrackMap; its first event must carry it");
      b.pass = it->second.passes[{truth.run, truth.lumi, truth.event, b.module}]++;
      tuples = &it->second.tuples;
    } else {
      b.pass = I.truthPasses[{truth.run, truth.lumi, truth.event, b.module}]++;
    }
    b.run = truth.run;
    b.lumi = truth.lumi;
    b.event = truth.event;
    b.truth = &truth;
    setRows(b.simTracks, &truth.simTracks);
    for (auto& t : *tuples)
      t->fill(b, I.fileMutex);
    return b.pass;
  }

  int JuiceWriter::writeInputs(const JuiceInputTables& inputs, bool* geomWritten) {
    Impl& I = *m_impl;
    std::lock_guard<std::mutex> inputLock(I.inputMutex);
    Batch b;
    {
      std::lock_guard<std::mutex> lock(I.mutex);
      if (I.closed)
        throw std::runtime_error("JuiceWriter::writeInputs after close");
      if (I.error)
        std::rethrow_exception(I.error);
      b.module = inputs.module;
      b.pass = I.inputPasses[{inputs.run, inputs.lumi, inputs.event, b.module}]++;
    }
    b.run = inputs.run;
    b.lumi = inputs.lumi;
    b.event = inputs.event;
    b.inputs = &inputs;
    setRows(b.inputSeeds, inputs.input_seeds);
    setRows(b.outputTracks, inputs.output_tracks);
    b.writeGeom = inputs.geom_bin != nullptr && !inputs.geom_md5.empty() && !I.geomMd5s.count(inputs.geom_md5);
    b.writeConfig = inputs.write_config && !I.configModules.count(inputs.module);
    for (auto& t : I.inputTuples)
      t->fill(b, I.fileMutex);
    if (b.writeGeom)
      I.geomMd5s.insert(inputs.geom_md5);
    if (b.writeConfig)
      I.configModules.insert(inputs.module);
    if (geomWritten)
      *geomWritten = b.writeGeom;
    return b.pass;
  }

  int JuiceWriter::writeHitOrigin(const JuiceHitOriginTables& origin) {
    Impl& I = *m_impl;
    std::lock_guard<std::mutex> originLock(I.originMutex);
    Batch b;
    {
      std::lock_guard<std::mutex> lock(I.mutex);
      if (I.closed)
        throw std::runtime_error("JuiceWriter::writeHitOrigin after close");
      if (I.error)
        std::rethrow_exception(I.error);
      b.module = origin.module;
      b.pass = I.originPasses[{origin.run, origin.lumi, origin.event, b.module}]++;
    }
    b.run = origin.run;
    b.lumi = origin.lumi;
    b.event = origin.event;
    b.origin = &origin;
    I.originTuple->fill(b, I.fileMutex);
    return b.pass;
  }

  void JuiceWriter::close() {
    if (!m_impl)
      return;
    Impl& I = *m_impl;
    {
      std::lock_guard<std::mutex> lock(I.mutex);
      if (I.closed)
        return;
      I.closed = true;
      I.stopping = true;
    }
    I.cvWork.notify_all();
    I.cvFree.notify_all();
    for (auto& w : I.workers)
      w.join();
    I.workers.clear();

    {
      // No writeTruth(), writeInputs() or writeHitOrigin() is filling their RNTuples any more: they check closed under
      // the same locks.
      std::lock_guard<std::mutex> truthLock(I.truthMutex);
      std::lock_guard<std::mutex> inputLock(I.inputMutex);
      std::lock_guard<std::mutex> originLock(I.originMutex);
      std::lock_guard<std::mutex> lock(I.fileMutex);
      TDirectory::TContext context;
      // Destroying a writer commits its RNTuple into the file.
      for (Tuple* t : I.fileOrder)
        t->commit();
      I.fileOrder.clear();
      I.tuples.clear();
      I.truthTuples.clear();
      I.sources.clear();
      I.inputTuples.clear();
      I.originTuple.reset();
      I.file->Close();
      I.file.reset();
    }
    if (I.error)
      std::rethrow_exception(I.error);
  }

}  // namespace juice
