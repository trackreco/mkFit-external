#include "RecoTracker/MkFitCore/standalone/EventFile/EventFile.h"

#include "RecoTracker/MkFitCore/standalone/Event.h"

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"

#include "ROOT/RNTupleReader.hxx"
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
#include <memory>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unistd.h>

namespace mkfit {

  const char *const kEventFileFormatName = "Format";
  const int kEventFileFormatVersion = 1;
  const char *const kEventFileHitIndex = "position_in_hits_row";
  const char *const kEventFileEventsName = "Events";

  const std::array<const char *, 7> kEventFileRecordCountNames{{"n_TrCandMeta",
                                                                "n_TrCandStage",
                                                                "n_TrCandState",
                                                                "n_TrLayerSearch",
                                                                "n_TrHitMatch",
                                                                "n_TrKalmanUpdate",
                                                                "n_TrBkFitUpdate"}};

  const std::array<const char *, 8> kEventFileBeamSpotNames{
      {"bs_x", "bs_y", "bs_z", "bs_sigma_z", "bs_width_x", "bs_width_y", "bs_dxdz", "bs_dydz"}};

  namespace {

    using Key = std::tuple<std::uint32_t, std::uint32_t, std::uint64_t, std::string, int>;

    bool file_has_rntuple(TFile &f, const char *name) {
      const TKey *k = f.GetKey(name);
      return k && std::strcmp(k->GetClassName(), "ROOT::RNTuple") == 0;
    }

    // A track from its row of Seeds, Tracks, SimTracks, InputSeeds or OutputTracks.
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
    // whose key has no event are counted in n_orphans, or throw when orphans_throw. With a module label, the entries
    // of other modules are skipped.
    template <class F>
    void for_each_row(ROOT::RNTupleReader &reader,
                      const char *name,
                      const std::map<Key, int> &index,
                      bool orphans_throw,
                      long long &n_orphans,
                      const std::string &module,
                      F &&row) {
      auto vRun = reader.GetView<std::uint32_t>("run");
      auto vLumi = reader.GetView<std::uint32_t>("lumi");
      auto vEvent = reader.GetView<std::uint64_t>("event");
      auto vModule = reader.GetView<std::string>("module");
      auto vPass = reader.GetView<std::int32_t>("pass");
      Key last;
      int idx = -2;
      for (auto i : reader.GetEntryRange()) {
        if (!module.empty() && vModule(i) != module)
          continue;
        Key k{vRun(i), vLumi(i), vEvent(i), vModule(i), vPass(i)};
        if (idx == -2 || k != last) {
          auto it = index.find(k);
          idx = it == index.end() ? -1 : it->second;
          last = k;
        }
        if (idx < 0) {
          if (orphans_throw)
            throw std::runtime_error(std::string("event_file_load: an entry of ") + name + " has no entry in Events");
          ++n_orphans;
          continue;
        }
        row(idx, i);
      }
    }

    // Reads Seeds, Tracks, SimTracks, InputSeeds or OutputTracks into the vector get(e) returns for the entry's
    // event e; with a module label, that module's entries only.
    template <class G>
    void load_tracks(const std::string &fname,
                     const char *name,
                     const std::map<Key, int> &index,
                     bool orphans_throw,
                     long long &n_orphans,
                     const std::string &module,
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
      for_each_row(*reader, name, index, orphans_throw, n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
        TrackVec &v = get(e);
        if (vIdx(i) != (int)v.size())
          throw std::runtime_error(std::string("event_file_load: ") + name + " entry " + std::to_string(i) +
                                   " has idx " + std::to_string(vIdx(i)) + ", expected " + std::to_string(v.size()));
        v.push_back(make_track(vLabel(i), vState(i), vChi2(i), vScore(i), vStatus(i), vNFound(i), vLyr(i), vHit(i)));
      });
    }

  }  // namespace

  std::string EventFileEvent::key_string() const {
    char buf[512];
    std::snprintf(buf, sizeof(buf), "%u:%u:%llu %s pass=%d", run, lumi, (unsigned long long)event, module.c_str(), pass);
    return buf;
  }

  //==============================================================================
  // The events
  //==============================================================================

  std::vector<EventFileEvent> event_file_events(const std::string &fname, const std::string &module) {
    event_file_check_format(fname);
    bool has_events, has_input_seeds;
    {
      std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
      if (!f || f->IsZombie())
        throw std::runtime_error("event_file_events: cannot open " + fname);
      has_events = file_has_rntuple(*f, kEventFileEventsName);
      has_input_seeds = file_has_rntuple(*f, "InputSeeds");
      if (!has_events && !file_has_rntuple(*f, "Inputs"))
        throw std::runtime_error("event_file_events: " + fname + " has neither Events nor Inputs");
    }

    std::vector<EventFileEvent> evs;
    if (has_events) {
      auto reader = ROOT::RNTupleReader::Open(kEventFileEventsName, fname);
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
        vCount.push_back(reader->GetView<std::int32_t>(kEventFileRecordCountNames[k]));
      auto vOut = reader->GetView<std::vector<std::int32_t>>("out_labels");
      for (auto i : reader->GetEntryRange()) {
        if (!module.empty() && vModule(i) != module)
          continue;
        EventFileEvent ev;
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
        ev.has_trace = true;
        evs.push_back(std::move(ev));
      }
      return evs;
    }

    // Without a trace: one event per entry of Inputs, n_seeds_in from InputSeeds.
    std::map<Key, int> index;
    {
      auto reader = ROOT::RNTupleReader::Open("Inputs", fname);
      auto vRun = reader->GetView<std::uint32_t>("run");
      auto vLumi = reader->GetView<std::uint32_t>("lumi");
      auto vEvent = reader->GetView<std::uint64_t>("event");
      auto vModule = reader->GetView<std::string>("module");
      auto vPass = reader->GetView<std::int32_t>("pass");
      for (auto i : reader->GetEntryRange()) {
        if (!module.empty() && vModule(i) != module)
          continue;
        EventFileEvent ev;
        ev.run = vRun(i);
        ev.lumi = vLumi(i);
        ev.event = vEvent(i);
        ev.module = vModule(i);
        ev.pass = vPass(i);
        if (!index.emplace(Key{ev.run, ev.lumi, ev.event, ev.module, ev.pass}, evs.size()).second)
          throw std::runtime_error("event_file_events: " + ev.key_string() + " appears twice in Inputs");
        evs.push_back(std::move(ev));
      }
    }
    if (has_input_seeds) {
      auto reader = ROOT::RNTupleReader::Open("InputSeeds", fname);
      long long n_orphans = 0;
      for_each_row(*reader, "InputSeeds", index, false, n_orphans, module, [&](int e, ROOT::NTupleSize_t) {
        ++evs[e].n_seeds_in;
      });
    }
    return evs;
  }

  //==============================================================================
  // Seeds, Tracks, the truth, the inputs and the hit origin
  //==============================================================================

  std::vector<std::string> event_file_truth_sources(const std::string &fname) {
    event_file_check_format(fname);
    std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
    if (!f || f->IsZombie())
      throw std::runtime_error("event_file_truth_sources: cannot open " + fname);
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

  EventFileLoadInfo event_file_load(const std::string &fname,
                                    const std::vector<EventFileEvent> &events,
                                    std::vector<EventFileExtras> &extras,
                                    const std::string &truth_source,
                                    const std::string &module,
                                    bool allow_other_geometry) {
    const auto t0 = std::chrono::steady_clock::now();
    event_file_check_format(fname);
    EventFileLoadInfo info;
    extras.clear();
    extras.resize(events.size());

    std::map<Key, int> index;
    for (int e = 0; e < (int)events.size(); ++e) {
      index.emplace(Key{events[e].run, events[e].lumi, events[e].event, events[e].module, events[e].pass}, e);
      extras[e].has_trace = events[e].has_trace;
    }

    std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
    if (!f || f->IsZombie())
      throw std::runtime_error("event_file_load: cannot open " + fname);

    info.file_has_tracks = file_has_rntuple(*f, "Seeds") && file_has_rntuple(*f, "Tracks");
    // The truth source: "tp" is TruthHits, SimTracks, TruthSeeds; another is TruthHits_<source> ... .
    const bool named = !truth_source.empty() && truth_source != "tp";
    const std::string sfx = named ? "_" + truth_source : "";
    const std::string nTruthHits = "TruthHits" + sfx, nSimTracks = "SimTracks" + sfx, nTruthSeeds = "TruthSeeds" + sfx,
                      nSimHitStates = "SimHitStates" + sfx;
    info.file_has_truth = file_has_rntuple(*f, nTruthHits.c_str()) && file_has_rntuple(*f, nSimTracks.c_str()) &&
                          file_has_rntuple(*f, nTruthSeeds.c_str());
    if (!info.file_has_truth) {
      const std::vector<std::string> srcs = event_file_truth_sources(fname);
      if (named || !srcs.empty()) {
        std::string have;
        for (const auto &x : srcs)
          have += (have.empty() ? "" : ", ") + x;
        throw std::runtime_error("event_file_load: " + fname + " has no truth source '" +
                                 (truth_source.empty() ? std::string("tp") : truth_source) + "'; it has: " +
                                 (have.empty() ? std::string("none") : have));
      }
    } else {
      info.truth_source = named ? truth_source : "tp";
    }

    if (info.file_has_tracks) {
      long long none = 0;
      load_tracks(fname, "Seeds", index, true, none, module, [&](int e) -> TrackVec & { return extras[e].seeds; });
      load_tracks(fname, "Tracks", index, true, none, module, [&](int e) -> TrackVec & { return extras[e].tracks; });
      {
        auto reader = ROOT::RNTupleReader::Open("Tracks", fname);
        if (reader->GetDescriptor().FindFieldId("seed_idx") != ROOT::kInvalidDescriptorId) {
          auto vSeedIdx = reader->GetView<std::int32_t>("seed_idx");
          for_each_row(*reader, "Tracks", index, true, none, module, [&](int e, ROOT::NTupleSize_t i) {
            extras[e].track_seed_idx.push_back(vSeedIdx(i));
          });
        }
      }
      for (int e = 0; e < (int)events.size(); ++e) {
        EventFileExtras &x = extras[e];
        if ((int)x.seeds.size() != events[e].n_seeds || (int)x.tracks.size() != events[e].n_tracks)
          throw std::runtime_error("event_file_load: " + events[e].key_string() + ": " +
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
      load_tracks(fname, nSimTracks.c_str(), index, false, info.n_orphans, module, [&](int e) -> TrackVec & {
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
        for_each_row(*reader, nTruthHits.c_str(), index, false, info.n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
          extras[e].has_truth = true;
          EventFileTruth::LayerHits &l = extras[e].truth.layers.emplace_back();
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
        for_each_row(*reader, nTruthSeeds.c_str(), index, false, info.n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
          EventFileTruth::SeedSim &t = extras[e].truth.seeds.emplace_back();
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
        for_each_row(*reader, nSimHitStates.c_str(), index, false, info.n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
          extras[e].truth.has_sim_hit_states = true;
          EventFileTruth::LayerSimHitStates &l = extras[e].truth.sim_hit_states.emplace_back();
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
              throw std::runtime_error("event_file_load: a " + nSimHitStates +
                                       " entry with fields of different lengths");
        });
      }
      for (const EventFileExtras &x : extras)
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
        auto vSlot = reader->GetView<std::vector<std::uint8_t>>("charge_slot");
        auto vRows = reader->GetView<std::vector<std::uint8_t>>("span_rows");
        auto vCols = reader->GetView<std::vector<std::uint8_t>>("span_cols");
        for_each_row(*reader, "Hits", index, false, info.n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
          extras[e].has_hits = true;
          EventFileInputs::LayerHits &l = extras[e].inputs.layers.emplace_back();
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
          l.charge_slot = vSlot(i);
          l.span_rows = vRows(i);
          l.span_cols = vCols(i);
          const std::size_t n = l.idx.size();
          for (std::size_t s : {l.x.size(), l.y.size(), l.z.size(), l.err.size(), l.detid.size(), l.det_in_layer.size(),
                                l.charge_slot.size(), l.span_rows.size(), l.span_cols.size()})
            if (s != n)
              throw std::runtime_error("event_file_load: a Hits entry with fields of different lengths");
          if (l.n_hits != (int)n)
            throw std::runtime_error("event_file_load: a Hits entry with n_hits " + std::to_string(l.n_hits) +
                                     " and " + std::to_string(n) + " hits");
        });
      }
      {
        auto reader = ROOT::RNTupleReader::Open("Inputs", fname);
        std::vector<ROOT::RNTupleView<float>> vBs;
        for (const char *n : kEventFileBeamSpotNames)
          vBs.push_back(reader->GetView<float>(n));
        auto vPix = reader->GetView<std::int32_t>("n_hits_pixel");
        auto vOut = reader->GetView<std::int32_t>("n_hits_outer");
        auto vNPhi = reader->GetView<std::int32_t>("n_phi_bins");
        auto vDL = reader->GetView<std::vector<std::int32_t>>("dead_layer");
        auto vDQ = reader->GetView<std::vector<std::int32_t>>("dead_q_bin");
        auto vDP = reader->GetView<std::vector<std::int32_t>>("dead_phi_bin");
        auto vMd5 = reader->GetView<std::string>("geom_md5");
        auto vVer = reader->GetView<std::string>("geom_version");
        for_each_row(*reader, "Inputs", index, false, info.n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
          EventFileExtras &x = extras[e];
          x.has_inputs = true;
          EventFileInputs &in = x.inputs;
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
      for (const EventFileExtras &x : extras) {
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
      // The pileup's fields, when the file has them.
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
      for_each_row(*reader, "TruthHitOrigin", index, false, info.n_orphans, module, [&](int e, ROOT::NTupleSize_t i) {
        extras[e].has_hit_origin = true;
        extras[e].hit_origin.has_pileup_fields = puf;
        EventFileHitOrigin::LayerHits &l = extras[e].hit_origin.layers.emplace_back();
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
            throw std::runtime_error("event_file_load: a TruthHitOrigin entry with fields of different lengths");
      });
      for (const EventFileExtras &x : extras)
        info.n_with_hit_origin += x.has_hit_origin;
    }

    // The seeds given to mkFit, written with the inputs (their passes).
    info.file_has_input_seeds = file_has_rntuple(*f, "InputSeeds");
    if (info.file_has_input_seeds) {
      load_tracks(fname, "InputSeeds", index, false, info.n_orphans, module, [&](int e) -> TrackVec & {
        extras[e].has_input_seeds = true;
        return extras[e].input_seeds;
      });
      for (const EventFileExtras &x : extras)
        info.n_with_input_seeds += x.has_input_seeds;
    }

    // The MkFitProducer's output tracks, written with the inputs (their passes).
    info.file_has_output_tracks = file_has_rntuple(*f, "OutputTracks");
    if (info.file_has_output_tracks) {
      load_tracks(fname, "OutputTracks", index, false, info.n_orphans, module, [&](int e) -> TrackVec & {
        extras[e].has_output_tracks = true;
        return extras[e].output_tracks;
      });
      for (const EventFileExtras &x : extras)
        info.n_with_output_tracks += x.has_output_tracks;
    }

    // The producers' settings: one entry per module label, given to every event of the module; the first entry of
    // a label holds.
    info.file_has_module_config = file_has_rntuple(*f, "ModuleConfig");
    if (info.file_has_module_config) {
      std::map<std::string, EventFileModuleConfig> configs;
      auto reader = ROOT::RNTupleReader::Open("ModuleConfig", fname);
      auto vModule = reader->GetView<std::string>("module");
      auto vPath = reader->GetView<std::string>("json_path");
      auto vMd5 = reader->GetView<std::string>("json_md5");
      auto vRoutine = reader->GetView<std::string>("building_routine");
      auto vSeedCleaning = reader->GetView<std::int32_t>("seed_cleaning");
      auto vRemoveDup = reader->GetView<std::int32_t>("remove_duplicates");
      auto vBkFit = reader->GetView<std::int32_t>("backward_fit_in_cmssw");
      for (auto i : reader->GetEntryRange()) {
        const std::string &m = vModule(i);
        if ((!module.empty() && m != module) || configs.count(m))
          continue;
        EventFileModuleConfig &c = configs[m];
        c.module = m;
        c.json_path = vPath(i);
        c.json_md5 = vMd5(i);
        c.building_routine = vRoutine(i);
        c.seed_cleaning = vSeedCleaning(i);
        c.remove_duplicates = vRemoveDup(i);
        c.backward_fit_in_cmssw = vBkFit(i);
      }
      for (int e = 0; e < (int)events.size(); ++e) {
        auto it = configs.find(events[e].module);
        if (it == configs.end())
          continue;
        extras[e].has_module_config = true;
        extras[e].module_config = it->second;
        ++info.n_with_module_config;
      }
    }

    // The geometry the writing job had, against the job's.
    if (!allow_other_geometry) {
      const EventFileGeometry here = event_file_geometry_of_config();
      for (int e = 0; e < (int)events.size(); ++e) {
        const EventFileInputs &in = extras[e].inputs;
        if (extras[e].has_inputs && in.geom_md5 != here.md5)
          throw std::runtime_error("event_file_load: " + events[e].key_string() + " of " + fname +
                                   " was made with the geometry of md5 " + in.geom_md5 + " (stamp '" +
                                   in.geom_version + "'), this job has md5 " + here.md5 + " (stamp '" + here.version +
                                   "'); allow_other_geometry loads it anyway");
      }
    }

    info.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return info;
  }

  //==============================================================================
  // The geometry
  //==============================================================================

  std::vector<EventFileGeometry> event_file_geometries(const std::string &fname) {
    event_file_check_format(fname);
    std::vector<EventFileGeometry> geoms;
    {
      std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
      if (!f || f->IsZombie())
        throw std::runtime_error("event_file_geometries: cannot open " + fname);
      if (!file_has_rntuple(*f, "Geometry"))
        return geoms;
    }
    auto reader = ROOT::RNTupleReader::Open("Geometry", fname);
    auto vMd5 = reader->GetView<std::string>("md5");
    auto vVer = reader->GetView<std::string>("version");
    auto vBin = reader->GetView<std::vector<std::uint8_t>>("bin");
    for (auto i : reader->GetEntryRange()) {
      EventFileGeometry &g = geoms.emplace_back();
      g.md5 = vMd5(i);
      g.version = vVer(i);
      g.bin = vBin(i);
    }
    return geoms;
  }

  std::string event_file_md5(const std::vector<std::uint8_t> &bytes) {
    TMD5 m;
    m.Update(bytes.data(), bytes.size());
    m.Final();
    return m.AsString();
  }

  EventFileGeometry event_file_geometry_of_config() {
    EventFileGeometry g;
    g.version = Config::TrkInfo.geom_version();
    // TrackerInfo writes only into a file: a temporary one, read back and removed.
    char tmpl[] = "/tmp/mkfit-event-file-geom-XXXXXX";
    const int fd = mkstemp(tmpl);
    if (fd < 0)
      throw std::runtime_error("event_file_geometry_of_config: cannot create a temporary file");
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
    g.md5 = event_file_md5(g.bin);
    return g;
  }

  //==============================================================================
  // The Event
  //==============================================================================

  Hit EventFileInputs::make_hit(const LayerHits &lr, int k, bool is_pixel, int mc_hit_id) const {
    SMatrixSym33 err;
    float *a = err.Array();
    for (int i = 0; i < 6; ++i)
      a[i] = lr.err[k][i];
    Hit h(SVector3(lr.x[k], lr.y[k], lr.z[k]), err, mc_hit_id);
    if (is_pixel)
      h.setupAsPixel(lr.det_in_layer[k], lr.span_rows[k], lr.span_cols[k]);
    else
      h.setupAsStrip(lr.det_in_layer[k], 0, lr.span_rows[k]);
    h.setChargeSlot(lr.charge_slot[k]);
    return h;
  }

  std::string event_file_hits_digest(const Event &ev) {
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
        const unsigned int packed[4] = {hit.detIDinLayer(), hit.chargeSlot(), hit.spanRows(), hit.spanCols()};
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

  void event_file_check_format(const std::string &fname) {
    std::unique_ptr<TFile> f(TFile::Open(fname.c_str(), "READ"));
    if (!f || f->IsZombie())
      throw std::runtime_error("event_file_check_format: cannot open " + fname);
    if (!file_has_rntuple(*f, kEventFileFormatName))
      throw std::runtime_error("event_file_check_format: " + fname + " has no RNTuple " + kEventFileFormatName +
                               ", which names an event file's version and what its hit indices are. It is not an "
                               "event file, or one with CMSSW's cluster indices as hit indices, which this reader "
                               "does not read; write it again with the current CmsJuice.");
    auto reader = ROOT::RNTupleReader::Open(kEventFileFormatName, fname);
    if (reader->GetNEntries() != 1)
      throw std::runtime_error("event_file_check_format: " + fname + " has " +
                               std::to_string(reader->GetNEntries()) + " entries in " + kEventFileFormatName +
                               ", not 1");
    const int version = reader->GetView<std::int32_t>("version")(0);
    const std::string hit_index = reader->GetView<std::string>("hit_index")(0);
    if (version != kEventFileFormatVersion || hit_index != kEventFileHitIndex)
      throw std::runtime_error("event_file_check_format: " + fname + " has format version " + std::to_string(version) +
                               " with hit_index '" + hit_index + "'; this reader reads version " +
                               std::to_string(kEventFileFormatVersion) + " with hit_index '" + kEventFileHitIndex +
                               "'");
  }

  EventFileHitPositions event_file_hit_positions(const TrackVec &tracks, const Event &ev) {
    EventFileHitPositions p;
    p.n_tracks = tracks.size();
    std::uint64_t h = 14695981039346656037ull;
    auto add = [&h](const void *v, std::size_t n) {
      const unsigned char *c = static_cast<const unsigned char *>(v);
      for (std::size_t i = 0; i < n; ++i)
        h = (h ^ c[i]) * 1099511628211ull;
    };
    for (const Track &t : tracks) {
      for (int k = 0; k < t.nTotalHits(); ++k) {
        const std::int32_t layer = t.getHitLyr(k);
        int idx = t.getHitIdx(k);
        std::uint8_t outlier = 0;
        if (Hit::isFitOutlierIdx(idx)) {
          idx = Hit::hitIdxOfFitOutlier(idx);
          outlier = 1;
        } else if (idx < 0)
          continue;
        if (layer < 0 || layer >= (int)ev.layerHits_.size() || idx >= (int)ev.layerHits_[layer].size())
          throw std::runtime_error("event_file_hit_positions: the hit " + std::to_string(idx) + " on layer " +
                                   std::to_string(layer) + " is not in the Event's hits");
        const Hit &hit = ev.layerHits_[layer][idx];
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

  namespace {
    // The file's event as one iteration record (index 0): the cleaned seeds, the output tracks as the final tracks,
    // each with its seed. Made by hand, not by Event::begin_iteration(), which makes the seeds the current ones and so
    // computes their sim information from hits the Event does not have yet. In a trace build, metas loaded with
    // iteration -1 get 0, and so do stages with iteration_idx -1.
    void set_iteration_record(Event &ev, const EventFileExtras &x) {
      std::vector<int> seed_of(x.tracks.size(), -1);
      if (!x.track_seed_idx.empty()) {
        if (x.track_seed_idx.size() != x.tracks.size())
          throw std::runtime_error("event_file_set_event: " + std::to_string(x.track_seed_idx.size()) +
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
          throw std::runtime_error("event_file_set_event: track " + std::to_string(i) + " with label " +
                                   std::to_string(x.tracks[i].label()) + " has no single seed");

      ev.iterations_.clear();
      IterationRecord &rec = ev.iterations_.emplace_back();
      rec.seeds = x.seeds;
      rec.finalTracks = x.tracks;
      rec.finalSeedIdx = std::move(seed_of);
      ev.currentIteration_ = 0;
#ifdef MKFIT_TRACE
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
        printf("event_file_set_event: event %d: %d metas without an iteration set to 0\n", ev.evtID(), n_stamped);
#endif
    }

#ifdef MKFIT_TRACE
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

    // The trace maps of an event without truth: the index maps, and the seed maps from the record.
    void build_maps_without_truth(Event &ev) {
      ev.build_trace_maps();
      set_seed_maps(ev);
    }
#endif
  }  // namespace

  void event_file_set_event(Event &ev, EventFileExtras &x, int n_layers) {
    // The cleaned seeds of a file with a trace; else the input seeds, as a standalone sample has them.
    if (x.has_seeds || !x.has_input_seeds)
      ev.seedTracks_ = x.seeds;
    else
      ev.seedTracks_ = x.input_seeds;
    if (x.has_seeds)
      set_iteration_record(ev, x);
    if (x.has_inputs)
      ev.beamSpot_ = x.inputs.beam_spot;
    if (!x.has_truth && !x.has_hits) {
#ifdef MKFIT_TRACE
      if (x.has_trace)
        build_maps_without_truth(ev);
#endif
      return;
    }

    if (!x.has_hits)
      throw std::runtime_error("event_file_set_event: an event with truth but without Hits, which number its hits");

    // The hits: each layer's Hits row in order; a hit's index is its position there.
    std::vector<int> size(n_layers, 0);
    std::vector<const EventFileInputs::LayerHits *> row(n_layers, nullptr);
    for (const auto &l : x.inputs.layers) {
      if (l.layer < 0 || l.layer >= n_layers || row[l.layer])
        throw std::runtime_error("event_file_set_event: a Hits row of layer " + std::to_string(l.layer) +
                                 " outside the tracker, or a second one");
      row[l.layer] = &l;
      size[l.layer] = l.idx.size();
    }
    // Every hit index of the event must be one of its layer's hits, and n_hits the layer's number of hits.
    auto check_hit = [&](const char *what, int lyr, int idx) {
      if (lyr < 0 || lyr >= n_layers || idx < 0 || idx >= size[lyr])
        throw std::runtime_error(std::string("event_file_set_event: ") + what + " has the hit " + std::to_string(idx) +
                                 " on layer " + std::to_string(lyr) + ", which the event's Hits do not have");
    };
    auto check_track_hit = [&](const char *what, int lyr, int idx) {
      if (idx >= 0)
        check_hit(what, lyr, idx);
      else if (Hit::isFitOutlierIdx(idx))
        check_hit(what, lyr, Hit::hitIdxOfFitOutlier(idx));
    };
    auto check_row = [&](const char *what, int lyr, int n_hits, const std::vector<int> &hits) {
      if (lyr < 0 || lyr >= n_layers || n_hits != size[lyr])
        throw std::runtime_error(std::string("event_file_set_event: a ") + what + " row of layer " +
                                 std::to_string(lyr) + " with n_hits " + std::to_string(n_hits) +
                                 ", not the layer's number of hits");
      for (int h : hits)
        check_hit(what, lyr, h);
    };
    for (const TrackVec *tv : {&x.seeds, &x.tracks, &x.input_seeds, &x.output_tracks, &x.truth.simTracks})
      for (const Track &t : *tv)
        for (int h = 0; h < t.nTotalHits(); ++h)
          check_track_hit("a track", t.getHitLyr(h), t.getHitIdx(h));
    for (const auto &sd : x.truth.seeds)
      for (std::size_t h = 0; h < sd.hit_idx.size(); ++h)
        check_track_hit("a truth seed", sd.hit_lyr[h], sd.hit_idx[h]);
    for (const auto &l : x.truth.layers)
      check_row("TruthHits", l.layer, l.n_hits, l.hit);
    for (const auto &l : x.truth.sim_hit_states)
      check_row("SimHitStates", l.layer, l.n_hits, l.hit);
    for (const auto &l : x.hit_origin.layers)
      check_row("TruthHitOrigin", l.layer, l.n_hits, l.hit);
#ifdef MKFIT_TRACE
    for (const TrHitMatch &m : ev.trHitMatches_)
      check_hit("TrHitMatch", m.layer, m.hit);
    for (const TrBkFitUpdate &u : ev.trBkFitUpdates_)
      check_hit("TrBkFitUpdate", u.layer, u.hit);
#endif

    // A hit without a sim track points at one shared entry with mcTrackID -1; a hit with one at its own entry.
    ev.simHitsInfo_.clear();
    ev.simHitsInfo_.emplace_back(-1, -1, -1, 0);
    std::vector<std::vector<int>> mc(n_layers);
    for (int l = 0; l < n_layers; ++l)
      mc[l].assign(size[l], 0);
    for (const auto &l : x.truth.layers) {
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
    ev.layerHits_.assign(n_layers, HitVec());
    for (int l = 0; l < n_layers; ++l) {
      if (!row[l])
        continue;
      const bool pix = l < Config::TrkInfo.n_layers() && Config::TrkInfo[l].is_pixel();
      ev.layerHits_[l].reserve(size[l]);
      for (int k = 0; k < size[l]; ++k)
        ev.layerHits_[l].push_back(x.inputs.make_hit(*row[l], k, pix, mc[l][k]));
    }

    if (!x.has_truth) {
#ifdef MKFIT_TRACE
      if (x.has_trace)
        build_maps_without_truth(ev);
#endif
      return;
    }
    ev.simTracks_ = x.truth.simTracks;

    // As Shell::ProcessEventStd() leaves the Event: the record's seeds are the current ones.
    ev.filterOutMislabeledHitsInSimTracks();
    if (!ev.iterations_.empty())
      ev.setCurrentSeedTracks(ev.iterations_.front().seeds);
#ifdef MKFIT_TRACE
    if (x.has_trace) {
      apply_trace_truth(ev, ev);
      ev.build_trace_maps_etc();
    }
#endif
  }

  long long event_file_apply_hit_origin_rule(EventFileExtras &x, int rule) {
    if (rule == 0)
      return 0;
    if (rule != 1 && rule != 2)
      throw std::runtime_error("event_file_apply_hit_origin_rule: unknown rule " + std::to_string(rule));
    if (!x.has_hit_origin)
      throw std::runtime_error("event_file_apply_hit_origin_rule: rules 1 and 2 need the hit origin (TruthHitOrigin)");
    std::set<std::pair<int, int>> secondary;  // (layer, hit)
    for (const auto &l : x.hit_origin.layers)
      for (std::size_t k = 0; k < l.hit.size(); ++k)
        if (l.cls_all[k] == EventFileHitOrigin::kSecondary && (rule == 1 || l.f_own[k] + l.f_pu_own[k] <= 0.f))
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

}  // namespace mkfit
