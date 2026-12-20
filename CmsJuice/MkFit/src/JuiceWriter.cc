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

    // (run, lumi, event, module): the key of an event's tables, without the pass.
    using EventKey = std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string>;

    std::string keyString(const EventKey& k) {
      return std::to_string(std::get<0>(k)) + ":" + std::to_string(std::get<1>(k)) + ":" +
             std::to_string(std::get<2>(k)) + " " + std::get<3>(k);
    }

    // The map of one event's hit indices: per layer, CMSSW's indices of the layer's hits in increasing order (the idx
    // of its Hits row). A hit's index in the file is its position there.
    class HitIndexMap {
    public:
      HitIndexMap(const JuiceInputTables& in, std::string key) : m_key(std::move(key)) {
        for (const auto& l : in.layers) {
          if (l.layer < 0)
            throw std::runtime_error("JuiceWriter::writeInputs: " + m_key + " has a Hits row with layer " +
                                     std::to_string(l.layer));
          if (l.layer >= (int)m_idx.size()) {
            m_idx.resize(l.layer + 1);
            m_have.resize(l.layer + 1, false);
          }
          if (m_have[l.layer])
            throw std::runtime_error("JuiceWriter::writeInputs: " + m_key + " has two Hits rows for layer " +
                                     std::to_string(l.layer));
          m_have[l.layer] = true;
          for (std::size_t k = 1; k < l.idx.size(); ++k)
            if (l.idx[k] <= l.idx[k - 1])
              throw std::runtime_error("JuiceWriter::writeInputs: the hits of layer " + std::to_string(l.layer) +
                                       " of " + m_key + " are not in increasing order of idx");
          m_idx[l.layer] = l.idx;
        }
      }

      // The number of the layer's hits.
      std::int32_t nHits(int layer) const {
        return layer >= 0 && layer < (int)m_idx.size() ? (std::int32_t)m_idx[layer].size() : 0;
      }

      // The position of the hit with CMSSW's index idx in the layer; throws when the layer has no such hit.
      std::int32_t hit(int layer, std::int32_t idx, const char* what) const {
        if (layer >= 0 && layer < (int)m_idx.size()) {
          const auto& v = m_idx[layer];
          auto it = std::lower_bound(v.begin(), v.end(), idx);
          if (it != v.end() && *it == idx)
            return (std::int32_t)(it - v.begin());
        }
        throw std::runtime_error(std::string("JuiceWriter: ") + what + " of " + m_key + " has the hit " +
                                 std::to_string(idx) + " on layer " + std::to_string(layer) +
                                 ", which is not in the event's Hits");
      }

      // A track's hit index: a hit's index is mapped, a fit outlier's through its hit's index, another negative index
      // is kept.
      std::int32_t trackHit(int layer, std::int32_t idx, const char* what) const {
        if (idx >= 0)
          return hit(layer, idx, what);
        if (mkfit::Hit::isFitOutlierIdx(idx))
          return mkfit::Hit::fitOutlierIdx(hit(layer, mkfit::Hit::hitIdxOfFitOutlier(idx), what));
        return idx;
      }

      void apply(std::vector<std::int32_t>& hits, int layer, const char* what) const {
        for (auto& h : hits)
          h = hit(layer, h, what);
      }

      void apply(TrackRow& r, const char* what) const {
        for (std::size_t h = 0; h < r.hitIdx.size(); ++h)
          r.hitIdx[h] = trackHit(r.hitLyr[h], r.hitIdx[h], what);
      }

    private:
      std::string m_key;
      std::vector<std::vector<std::int32_t>> m_idx;
      std::vector<bool> m_have;
    };

    // Maps the hit indices of the truth tables, but not those of the sim tracks, which are mapped as rows.
    void mapTruth(JuiceTruthTables& t, const HitIndexMap& m) {
      for (auto& l : t.layers)
        m.apply(l.hit, l.layer, "TruthHits");
      for (auto& sd : t.seeds)
        for (std::size_t h = 0; h < sd.hit_idx.size(); ++h)
          sd.hit_idx[h] = m.trackHit(sd.hit_lyr.at(h), sd.hit_idx[h], "TruthSeeds");
      for (auto& l : t.simHitStates)
        m.apply(l.hit, l.layer, "SimHitStates");
    }

    // The CMSSW hit vector of each layer (JuiceInputTables::LayerHits::source_hits), for JuiceWriter::HitPositions;
    // ok when every Hits row has one.
    struct HitSource {
      std::vector<const std::vector<mkfit::Hit>*> byLayer;
      bool ok = true;

      explicit HitSource(const JuiceInputTables& in) {
        for (const auto& l : in.layers) {
          if (l.layer < 0)
            continue;
          if (l.layer >= (int)byLayer.size())
            byLayer.resize(l.layer + 1, nullptr);
          byLayer[l.layer] = l.source_hits;
          ok = ok && l.source_hits != nullptr;
        }
      }
    };

    // JuiceWriter::HitPositions of rows that hold CMSSW's indices, through the CMSSW hit vectors.
    JuiceWriter::HitPositions hitPositions(
        const char* table, int pass, const std::vector<TrackRow>& rows, const HitSource& src, const std::string& key) {
      JuiceWriter::HitPositions p;
      p.table = table;
      p.pass = pass;
      p.n_tracks = rows.size();
      std::uint64_t h = 14695981039346656037ull;
      auto add = [&h](const void* v, std::size_t n) {
        const unsigned char* c = static_cast<const unsigned char*>(v);
        for (std::size_t i = 0; i < n; ++i)
          h = (h ^ c[i]) * 1099511628211ull;
      };
      for (const TrackRow& r : rows) {
        for (std::size_t k = 0; k < r.hitIdx.size(); ++k) {
          const std::int32_t layer = r.hitLyr[k];
          std::int32_t idx = r.hitIdx[k];
          std::uint8_t outlier = 0;
          if (mkfit::Hit::isFitOutlierIdx(idx)) {
            idx = mkfit::Hit::hitIdxOfFitOutlier(idx);
            outlier = 1;
          } else if (idx < 0)
            continue;
          const std::vector<mkfit::Hit>* v =
              layer >= 0 && layer < (int)src.byLayer.size() ? src.byLayer[layer] : nullptr;
          if (v == nullptr || idx >= (int)v->size())
            throw std::runtime_error(std::string("JuiceWriter: ") + table + " of " + key + " has the hit " +
                                     std::to_string(idx) + " on layer " + std::to_string(layer) +
                                     ", which its CMSSW hit vector does not have");
          const mkfit::Hit& hit = (*v)[idx];
          const float xyz[3] = {hit.x(), hit.y(), hit.z()};
          add(&layer, sizeof(layer));
          add(&outlier, sizeof(outlier));
          add(xyz, sizeof(xyz));
          ++p.n_hits;
        }
      }
      p.hash = h;
      return p;
    }

    // One event as the RNTuples see it: the key, the Events fields, and where its records are.
    struct Batch {
      // The records, swapped out of the caller's store by write().
      mkfit::TraceStore recs;
      // The records to write: &recs.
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
      // The event's map of hit indices: the n_hits of the truth and hit-origin RNTuples.
      const HitIndexMap* hitMap = nullptr;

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
      // A hang was seen in cmsRun with implicit MT in ROOT I/O called from a framework thread. The writer threads
      // give the parallelism instead.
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
        model->MakeField<std::int32_t>("n_hits", "the number of the layer's hits in Hits");
        model->MakeField<std::vector<std::int32_t>>("hit", "indices of the hits that have a sim track");
        model->MakeField<std::vector<std::int32_t>>("sim", "their sim track, an index into SimTracks");
        open(std::move(model), name.c_str(), dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        m_entry->BindRawPtr("n_hits", &m_nHits);
        for (const auto& l : b.truth->layers) {
          m_nHits = b.hitMap->nHits(l.layer);
          m_entry->BindRawPtr("layer", &l.layer);
          m_entry->BindRawPtr("hit", &l.hit);
          m_entry->BindRawPtr("sim", &l.sim);
          fillOne(fileMutex);
        }
      }

      std::int32_t m_nHits = 0;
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
          model->MakeField<std::vector<std::int32_t>>("hit_idx", "the hits' indices, as the records use them");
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
        model->MakeField<std::int32_t>("n_hits", "the number of the layer's hits in Hits");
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
        m_entry->BindRawPtr("n_hits", &m_nHits);
        for (const auto& l : b.truth->simHitStates) {
          m_nHits = b.hitMap->nHits(l.layer);
          m_entry->BindRawPtr("layer", &l.layer);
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

      std::int32_t m_nHits = 0;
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
        model->MakeField<std::int32_t>("n_hits", "the number of hits in the row");
        model->MakeField<std::vector<std::int32_t>>("idx",
                                                    "CMSSW's index of the hit, its cluster's index in its cluster "
                                                    "collection, increasing; the hit's position in "
                                                    "the row is its index in the file");
        model->MakeField<std::vector<float>>("x", "Hit::x()");
        model->MakeField<std::vector<float>>("y", "Hit::y()");
        model->MakeField<std::vector<float>>("z", "Hit::z()");
        model->MakeField<std::vector<std::array<float, 6>>>(
            "err", "Hit::errArray(), the symmetric 3x3 covariance: xx, xy, yy, xz, yz, zz");
        model->MakeField<std::vector<std::uint32_t>>("detid", "the CMSSW DetId of the hit's module");
        model->MakeField<std::vector<std::uint16_t>>("det_in_layer", "Hit::detIDinLayer()");
        model->MakeField<std::vector<std::uint8_t>>(
            "charge_slot",
            "Hit::chargeSlot(), the packed charge; pixels: charge per cm in units of Hit::kPixelChargeUnit, 254 that "
            "or more, 255 unknown; outer tracker: what Hit::stripChargePerCM() decodes");
        model->MakeField<std::vector<std::uint8_t>>("span_rows", "Hit::spanRows()");
        model->MakeField<std::vector<std::uint8_t>>("span_cols", "Hit::spanCols()");
        open(std::move(model), "Hits", dir, o);
      }

    private:
      void fillRows(const Batch& b, std::mutex& fileMutex) override {
        bindKey(*m_entry, b);
        m_entry->BindRawPtr("n_hits", &m_nHits);
        for (const auto& l : b.inputs->layers) {
          m_nHits = l.idx.size();
          m_entry->BindRawPtr("layer", &l.layer);
          m_entry->BindRawPtr("idx", &l.idx);
          m_entry->BindRawPtr("x", &l.x);
          m_entry->BindRawPtr("y", &l.y);
          m_entry->BindRawPtr("z", &l.z);
          m_entry->BindRawPtr("err", &l.err);
          m_entry->BindRawPtr("detid", &l.detid);
          m_entry->BindRawPtr("det_in_layer", &l.det_in_layer);
          m_entry->BindRawPtr("charge_slot", &l.charge_slot);
          m_entry->BindRawPtr("span_rows", &l.span_rows);
          m_entry->BindRawPtr("span_cols", &l.span_cols);
          fillOne(fileMutex);
        }
      }

      std::int32_t m_nHits = 0;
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
        model->MakeField<std::int32_t>("n_hits_pixel",
                                       "size of the CMSSW pixel hit vector, the range of CMSSW's pixel hit indices");
        model->MakeField<std::int32_t>(
            "n_hits_outer",
            "size of the CMSSW outer-tracker hit vector, the range of CMSSW's outer-tracker hit indices");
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
        model->MakeField<std::int32_t>("n_hits", "the number of the layer's hits in Hits");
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
        m_entry->BindRawPtr("n_hits", &m_nHits);
        for (const auto& l : b.origin->layers) {
          m_nHits = b.hitMap->nHits(l.layer);
          m_entry->BindRawPtr("layer", &l.layer);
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

      std::int32_t m_nHits = 0;
    };

    // Format: one entry, written when the file is created, without the key fields.
    class FormatTuple : public Tuple {
    public:
      FormatTuple(TDirectory& dir, const JuiceWriter::Options& o, std::mutex& fileMutex) {
        auto model = ROOT::RNTupleModel::Create();
        model->MakeField<std::int32_t>("version", "the version of the file's layout, JuiceWriter::kFormatVersion");
        model->MakeField<std::string>(
            "hit_index",
            "what a hit index in the file is, JuiceWriter::kHitIndex: the hit's position in the Hits row of its layer, "
            "event and module");
        open(std::move(model), JuiceWriter::kFormatName, dir, o);
        m_entry->BindRawPtr("version", &m_version);
        m_entry->BindRawPtr("hit_index", &m_hitIndex);
        fillOne(fileMutex);
      }

    private:
      void fillRows(const Batch&, std::mutex&) override {}

      std::int32_t m_version = JuiceWriter::kFormatVersion;
      std::string m_hitIndex = JuiceWriter::kHitIndex;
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
    std::unique_ptr<Tuple> formatTuple;
    // The truth RNTuples, filled under truthMutex, one event at a time.
    std::vector<std::unique_ptr<Tuple>> truthTuples;
    std::mutex truthMutex;
    // The truth's passes, per source ("" for "tp") and event; also guarded by truthMutex.
    std::map<std::pair<std::string, EventKey>, int> truthPasses;
    // The RNTuples of the named truth sources (not "tp"), created with a source's first event; also guarded by
    // truthMutex.
    struct SourceTuples {
      std::vector<std::unique_ptr<Tuple>> tuples;
      bool hasMap = false;  // SimTrackMap_<source> is among the tuples
    };
    std::map<std::string, SourceTuples> sources;
    // The input RNTuples, filled by writeInputs() in its caller, one call at a time (inputMutex).
    std::vector<std::unique_ptr<Tuple>> inputTuples;
    std::mutex inputMutex;
    std::map<EventKey, int> inputPasses;
    std::set<std::string> geomMd5s;       // the geometries in Geometry
    std::set<std::string> configModules;  // the module labels in ModuleConfig
    // The hit-origin RNTuple, filled under originMutex, one event at a time.
    std::unique_ptr<Tuple> originTuple;
    std::mutex originMutex;
    std::map<EventKey, int> originPasses;

    // A table that came before its event's map: the trace's batch, or a copy of the truth or hit-origin tables.
    struct Waiting {
      std::shared_ptr<Batch> trace;
      std::shared_ptr<JuiceTruthTables> truth;
      std::shared_ptr<JuiceHitOriginTables> origin;
      int pass = 0;

      std::string what() const {
        if (trace)
          return "the trace";
        if (truth)
          return "the truth '" + (truth->source.empty() ? std::string("tp") : truth->source) + "'";
        return "the hit origin";
      }
    };
    // Per event: its map of hit indices, once writeInputs() made it, and the tables that wait for it. Guarded by
    // eventMutex, which is held only to look up, insert and take out.
    struct EventHits {
      std::shared_ptr<const HitIndexMap> map;
      std::vector<Waiting> waiting;
    };
    std::map<EventKey, EventHits> events;
    std::mutex eventMutex;

    // mutex guards everything below; fileMutex the writing into the file.
    std::mutex mutex;
    std::mutex fileMutex;
    std::condition_variable cvWork;  // a batch queued, or stopping
    std::condition_variable cvFree;  // a batch written, or an error
    std::map<EventKey, int> passes;
    long long nEvents = 0;
    bool closed = false;
    bool stopping = false;
    std::exception_ptr error;

    // Writer threads (threads > 0).
    std::vector<std::thread> workers;
    std::vector<std::vector<Tuple*>> workerTuples;
    std::vector<std::deque<std::shared_ptr<Batch>>> queues;
    std::vector<std::shared_ptr<Batch>> freeBatches;  // written batches, kept for their vectors' capacity
    int inFlight = 0;                                 // batches queued and not yet written

    void setError(std::exception_ptr e) {
      std::lock_guard<std::mutex> lock(mutex);
      if (!error)
        error = e;
      cvFree.notify_all();
    }

    // Throws when the writer is closed or a writer thread failed. Call under mutex.
    void checkOpen(const char* call) const {
      if (closed)
        throw std::runtime_error(std::string("JuiceWriter::") + call + " after close");
      if (error)
        std::rethrow_exception(error);
    }

    // The event's map, or nullptr after adding w to the tables that wait for it.
    std::shared_ptr<const HitIndexMap> mapOrWait(const EventKey& k, Waiting&& w) {
      std::lock_guard<std::mutex> lock(eventMutex);
      EventHits& e = events[k];
      if (!e.map)
        e.waiting.push_back(std::move(w));
      return e.map;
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

    // Maps the hit indices of a trace's batch, then writes it: queues it for the writer threads, or fills every
    // RNTuple here.
    void writeTrace(const std::shared_ptr<Batch>& b, const HitIndexMap& m) {
      for (TrHitMatch& r : b->recs.trHitMatches_)
        r.hit = m.hit(r.layer, r.hit, "TrHitMatch");
      for (TrBkFitUpdate& r : b->recs.trBkFitUpdates_)
        r.hit = m.hit(r.layer, r.hit, "TrBkFitUpdate");
      for (TrackRow& r : b->seeds)
        m.apply(r, "Seeds");
      for (TrackRow& r : b->tracks)
        m.apply(r, "Tracks");

      if (workers.empty()) {
        // No writer threads: fills every RNTuple here, under the lock (write() is thread safe).
        std::lock_guard<std::mutex> lock(mutex);
        checkOpen("write");
        for (auto& t : tuples)
          t->fill(*b, fileMutex);
        eventDone(*b);
        return;
      }
      std::unique_lock<std::mutex> lock(mutex);
      cvFree.wait(lock, [&] { return inFlight < opt.maxEventsInFlight || error || closed; });
      checkOpen("write");
      ++inFlight;
      b->pending = queues.size();
      for (auto& q : queues)
        q.push_back(b);
      lock.unlock();
      cvWork.notify_all();
    }

    // Writes the truth tables t, a copy owned by the writer, with their hit indices mapped.
    void writeTruth(JuiceTruthTables& t, int pass, const HitIndexMap& m) {
      mapTruth(t, m);
      const bool named = !t.source.empty() && t.source != "tp";
      std::lock_guard<std::mutex> truthLock(truthMutex);
      {
        std::lock_guard<std::mutex> lock(mutex);
        checkOpen("writeTruth");
      }
      std::vector<std::unique_ptr<Tuple>>* tt = &truthTuples;
      if (named) {
        auto it = sources.find(t.source);
        if (it == sources.end()) {
          // A new source: its RNTuples, appended to the file's order. Creating an RNTuple writes into the file.
          std::lock_guard<std::mutex> fileLock(fileMutex);
          TDirectory::TContext context;
          TDirectory& dir = *file;
          SourceTuples st;
          const std::string& n = t.source;
          st.tuples.push_back(std::make_unique<TruthHitsTuple>(dir, opt, "TruthHits_" + n));
          st.tuples.push_back(std::make_unique<TrackTuple>(
              ("SimTracks_" + n).c_str(), "the sim track's index, also its label", &Batch::simTracks, dir, opt));
          st.tuples.push_back(std::make_unique<TruthSeedsTuple>(dir, opt, "TruthSeeds_" + n, true));
          st.tuples.push_back(std::make_unique<SimHitStatesTuple>(dir, opt, "SimHitStates_" + n));
          if (t.simTrackMap.present) {
            for (const std::string& tn : t.simTrackMap.tp_names)
              if (tn.empty() || !std::all_of(tn.begin(), tn.end(), [](char c) {
                    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9');
                  }))
                throw std::runtime_error("JuiceWriter::writeTruth: a tp_names entry of the source '" + n +
                                         "' is not letters and digits");
            st.tuples.push_back(
                std::make_unique<SimTrackMapTuple>(dir, opt, "SimTrackMap_" + n, t.simTrackMap.tp_names));
            st.hasMap = true;
          }
          for (auto& x : st.tuples)
            fileOrder.push_back(x.get());
          it = sources.emplace(n, std::move(st)).first;
        }
        if (t.simTrackMap.present && !it->second.hasMap)
          throw std::runtime_error("JuiceWriter::writeTruth: the source '" + t.source +
                                   "' was created without a SimTrackMap; its first event must carry it");
        tt = &it->second.tuples;
      }
      Batch b;
      b.run = t.run;
      b.lumi = t.lumi;
      b.event = t.event;
      b.module = t.module;
      b.pass = pass;
      b.truth = &t;
      b.hitMap = &m;
      setRows(b.simTracks, &t.simTracks);
      for (TrackRow& r : b.simTracks)
        m.apply(r, "SimTracks");
      for (auto& x : *tt)
        x->fill(b, fileMutex);
    }

    // Writes the hit-origin tables o, a copy owned by the writer, with their hit indices mapped.
    void writeHitOrigin(JuiceHitOriginTables& o, int pass, const HitIndexMap& m) {
      for (auto& l : o.layers)
        m.apply(l.hit, l.layer, "TruthHitOrigin");
      std::lock_guard<std::mutex> originLock(originMutex);
      {
        std::lock_guard<std::mutex> lock(mutex);
        checkOpen("writeHitOrigin");
      }
      Batch b;
      b.run = o.run;
      b.lumi = o.lumi;
      b.event = o.event;
      b.module = o.module;
      b.pass = pass;
      b.origin = &o;
      b.hitMap = &m;
      originTuple->fill(b, fileMutex);
    }

    // "<key>: the trace, the truth 'tp', ..." for the tables that wait in e.
    static std::string waitingString(const EventKey& k, const EventHits& e) {
      std::string s = keyString(k) + ":";
      for (std::size_t i = 0; i < e.waiting.size(); ++i)
        s += (i ? ", " : " ") + e.waiting[i].what();
      return s;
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
        // After an error the batches are still taken and released, so that a queueing call does not wait for ever.
        if (!failed) {
          try {
            for (Tuple* t : workerTuples[w])
              t->fill(*b, fileMutex);
          } catch (...) {
            setError(std::current_exception());
          }
        }
        // The last thread to finish a batch reports it. That thread fills the next batch only after the report, so
        // the reports come one at a time and in the order the batches were queued.
        if (--b->pending == 0) {
          try {
            eventDone(*b);
          } catch (...) {
            setError(std::current_exception());
          }
          b->release();
          std::lock_guard<std::mutex> lock(mutex);
          --inFlight;
          if ((int)freeBatches.size() < opt.maxEventsInFlight)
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

    // Format first. The RNTuples are created, and committed at close, in the file's order. Without the trace, the
    // record RNTuples, Events, Seeds and Tracks are not created. The list for the threads orders them by size.
    I.formatTuple = std::make_unique<FormatTuple>(dir, I.opt, I.fileMutex);
    I.fileOrder.push_back(I.formatTuple.get());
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
      for (Tuple* t : {static_cast<Tuple*>(metas.get()),
                       static_cast<Tuple*>(stages.get()),
                       static_cast<Tuple*>(states.get()),
                       static_cast<Tuple*>(searches.get()),
                       static_cast<Tuple*>(hits.get()),
                       static_cast<Tuple*>(kalman.get()),
                       static_cast<Tuple*>(bkfit.get()),
                       static_cast<Tuple*>(events.get()),
                       static_cast<Tuple*>(seeds.get()),
                       static_cast<Tuple*>(tracks.get())})
        I.fileOrder.push_back(t);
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
    if (!I.opt.trace)
      throw std::runtime_error("JuiceWriter::write: the file was opened without the trace");
    const EventKey k{info.run, info.lumi, info.event, std::string(info.module)};
    std::shared_ptr<Batch> b;
    {
      std::lock_guard<std::mutex> lock(I.mutex);
      I.checkOpen("write");
      if (!I.freeBatches.empty()) {
        b = std::move(I.freeBatches.back());
        I.freeBatches.pop_back();
      } else {
        b = std::make_shared<Batch>();
      }
      b->pass = I.passes[k]++;
      ++I.nEvents;
    }

    b->tCall = t0;
    b->run = info.run;
    b->lumi = info.lumi;
    b->event = info.event;
    b->module.assign(info.module);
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
    // Take the records; the store gets the batch's empty vectors, with their capacity.
    b->recs.trCandMetas_.swap(s.trCandMetas_);
    b->recs.trCandStages_.swap(s.trCandStages_);
    b->recs.trCandStates_.swap(s.trCandStates_);
    b->recs.trLayerSearches_.swap(s.trLayerSearches_);
    b->recs.trHitMatches_.swap(s.trHitMatches_);
    b->recs.trKalmanUpdates_.swap(s.trKalmanUpdates_);
    b->recs.trBkFitUpdates_.swap(s.trBkFitUpdates_);
    b->src = &b->recs;
    b->takeMs = msSince(t0);
    const int pass = b->pass;

    Impl::Waiting w;
    w.trace = b;
    w.pass = pass;
    if (auto m = I.mapOrWait(k, std::move(w)))
      I.writeTrace(b, *m);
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
    const EventKey k{truth.run, truth.lumi, truth.event, truth.module};
    int pass;
    {
      std::lock_guard<std::mutex> truthLock(I.truthMutex);
      {
        std::lock_guard<std::mutex> lock(I.mutex);
        I.checkOpen("writeTruth");
      }
      pass = I.truthPasses[{named ? truth.source : std::string(), k}]++;
    }
    auto t = std::make_shared<JuiceTruthTables>(truth);
    Impl::Waiting w;
    w.truth = t;
    w.pass = pass;
    if (auto m = I.mapOrWait(k, std::move(w)))
      I.writeTruth(*t, pass, *m);
    return pass;
  }

  int JuiceWriter::writeInputs(const JuiceInputTables& inputs,
                               bool* geomWritten,
                               std::vector<HitPositions>* hitPositionsOut) {
    Impl& I = *m_impl;
    const EventKey k{inputs.run, inputs.lumi, inputs.event, inputs.module};
    const std::string key = keyString(k);
    auto map = std::make_shared<const HitIndexMap>(inputs, key);
    const HitSource src(inputs);
    const bool positions = hitPositionsOut != nullptr && src.ok;

    // The event's map from here; the tables that waited for it are written below.
    std::vector<Impl::Waiting> waiting;
    {
      std::lock_guard<std::mutex> lock(I.eventMutex);
      Impl::EventHits& e = I.events[k];
      if (e.map)
        throw std::runtime_error("JuiceWriter::writeInputs: " + key + " has inputs already in this event");
      e.map = map;
      waiting.swap(e.waiting);
    }

    int pass;
    {
      std::lock_guard<std::mutex> inputLock(I.inputMutex);
      Batch b;
      {
        std::lock_guard<std::mutex> lock(I.mutex);
        I.checkOpen("writeInputs");
        pass = I.inputPasses[k]++;
      }
      b.module = inputs.module;
      b.pass = pass;
      b.run = inputs.run;
      b.lumi = inputs.lumi;
      b.event = inputs.event;
      b.inputs = &inputs;
      b.hitMap = map.get();
      setRows(b.inputSeeds, inputs.input_seeds);
      setRows(b.outputTracks, inputs.output_tracks);
      if (positions) {
        hitPositionsOut->push_back(hitPositions("InputSeeds", pass, b.inputSeeds, src, key));
        hitPositionsOut->push_back(hitPositions("OutputTracks", pass, b.outputTracks, src, key));
      }
      for (TrackRow& r : b.inputSeeds)
        map->apply(r, "InputSeeds");
      for (TrackRow& r : b.outputTracks)
        map->apply(r, "OutputTracks");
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
    }

    for (Impl::Waiting& w : waiting) {
      if (w.trace) {
        if (positions) {
          hitPositionsOut->push_back(hitPositions("Seeds", w.pass, w.trace->seeds, src, key));
          hitPositionsOut->push_back(hitPositions("Tracks", w.pass, w.trace->tracks, src, key));
        }
        I.writeTrace(w.trace, *map);
      } else if (w.truth) {
        I.writeTruth(*w.truth, w.pass, *map);
      } else {
        I.writeHitOrigin(*w.origin, w.pass, *map);
      }
    }
    return pass;
  }

  int JuiceWriter::writeHitOrigin(const JuiceHitOriginTables& origin) {
    Impl& I = *m_impl;
    const EventKey k{origin.run, origin.lumi, origin.event, origin.module};
    int pass;
    {
      std::lock_guard<std::mutex> originLock(I.originMutex);
      {
        std::lock_guard<std::mutex> lock(I.mutex);
        I.checkOpen("writeHitOrigin");
      }
      pass = I.originPasses[k]++;
    }
    auto o = std::make_shared<JuiceHitOriginTables>(origin);
    Impl::Waiting w;
    w.origin = o;
    w.pass = pass;
    if (auto m = I.mapOrWait(k, std::move(w)))
      I.writeHitOrigin(*o, pass, *m);
    return pass;
  }

  void JuiceWriter::endEvent(unsigned int run, unsigned int lumi, unsigned long long event) {
    Impl& I = *m_impl;
    std::string waiting;
    {
      std::lock_guard<std::mutex> lock(I.eventMutex);
      auto it = I.events.lower_bound(EventKey{run, lumi, event, std::string()});
      while (it != I.events.end() && std::get<0>(it->first) == run && std::get<1>(it->first) == lumi &&
             std::get<2>(it->first) == event) {
        if (!it->second.waiting.empty())
          waiting += (waiting.empty() ? "" : "; ") + Impl::waitingString(it->first, it->second);
        it = I.events.erase(it);
      }
    }
    if (!waiting.empty())
      throw std::runtime_error(
          "JuiceWriter: tables came without their event's inputs (writeInputs()), which number "
          "the hits, and are not written: " +
          waiting);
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

    std::string waiting;
    {
      std::lock_guard<std::mutex> lock(I.eventMutex);
      for (const auto& [k, e] : I.events)
        if (!e.waiting.empty())
          waiting += (waiting.empty() ? "" : "; ") + Impl::waitingString(k, e);
      I.events.clear();
    }

    {
      // No writeTruth(), writeInputs() or writeHitOrigin() is filling their RNTuples any more: they check closed under
      // these locks.
      std::lock_guard<std::mutex> truthLock(I.truthMutex);
      std::lock_guard<std::mutex> inputLock(I.inputMutex);
      std::lock_guard<std::mutex> originLock(I.originMutex);
      std::lock_guard<std::mutex> lock(I.fileMutex);
      TDirectory::TContext context;
      // Destroying a writer commits its RNTuple into the file.
      for (Tuple* t : I.fileOrder)
        t->commit();
      I.fileOrder.clear();
      I.formatTuple.reset();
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
    if (!waiting.empty())
      throw std::runtime_error(
          "JuiceWriter::close: tables came without their event's inputs (writeInputs()), which "
          "number the hits, and are not written: " +
          waiting);
  }

}  // namespace juice
