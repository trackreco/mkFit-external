// testJuiceMkFitRoundTrip [file]
//
// Writes synthetic trace stores with JuiceWriter (three events, one of them twice, one empty), with each event's
// inputs, in the caller (into <file stem>-sync.root) and with writer threads (into file), reads each file back with
// readTraceFile() and compares each event's digest from the file and from the writer's report with the digest of the
// store in memory with its hit indices mapped as the inputs' Hits rows give them. Every field of every record type
// gets a value that differs between records, so a field the I/O dropped or mangled changes a hash. Also checks the
// hit indices of Tracks, the Format entry, and that a trace without its event's inputs and inputs without a hit of
// the trace are refused. Exit 0 when all of it holds.

#include "CmsJuice/Trace/interface/TraceDigest.h"
#include "CmsJuice/MkFit/interface/TraceFileDigest.h"
#include "CmsJuice/MkFit/interface/JuiceWriter.h"
#include "RecoTracker/MkFitCore/interface/Track.h"
#include "RecoTracker/MkFitCore/interface/Trace.h"

#include "ROOT/RNTupleReader.hxx"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
  float f(int i, int k) { return 0.001f * i + 0.37f * k - 1.5f; }

  EVec3 v3(int i, int k) { return EVec3(f(i, k), f(i, k + 1), f(i, k + 2)); }

  mkfit::TrackState ts(int i) {
    mkfit::TrackState s;
    for (int p = 0; p < 6; ++p)
      s.parameters[p] = f(i, p);
    float* e = s.errArray_nc();
    for (unsigned int p = 0; p < decltype(mkfit::TrackState::errors)::rep_type::kSize; ++p)
      e[p] = f(i, 10 + p);
    s.charge = (i % 2) ? 1 : -1;
    s.valid = (i % 3) != 0;
    return s;
  }

  void fill(mkfit::TraceStore& s, int n, int seed) {
    for (int i = 0; i < n; ++i) {
      const int j = i + 100 * seed;
      TrCandMeta& m = s.trace_candmeta({-1, seed, i});
      m.iteration = j % 5;
      m.global_seed = 2 * j;
      m.sim = j - 1;
      m.cand = (i % 2) ? i / 2 : -1;
      m.stage_ids[0] = j;
      m.stage_ids[1] = j + 1;
      m.stage_ids[2] = -j;
      m.fwd_rank_max = j % 7;
      m.fwd_rank_max_layer = j % 11;
      m.fwd_rank_over_layer = -(j % 5);
      m.fwd_stop_reason = j % 3;
      m.fwd_hits_hash = 0x9e3779b97f4a7c15ull * (j + 1);

      auto [stage_id, state_id] =
          s.trace_new_cand_stage_and_state(m.id, -1, i % 3, j % 30, EBiVec3{v3(j, 0), v3(j, 3)}, ts(j));
      s.tr_candstage(stage_id).iteration_idx = j % 4;
      s.tr_candstage(stage_id).final_state_id = state_id;
      const int child = s.trace_new_cand_state(state_id, j % 29, EBiVec3{v3(j, 6), v3(j, 9)}, ts(j + 1));
      s.tr_candstate(child).search_id = j;
      s.tr_candstate(child).on_final_path = (i % 2) == 0;

      TrLayerSearch ls;
      ls.state_id = state_id;
      ls.layer = j % 50;
      ls.layer_sec = j % 3 - 1;
      ls.is_barrel = i % 2;
      ls.is_outward = i % 3;
      ls.wsr = (signed char)(j % 4 - 1);
      ls.wsr_in_gap = i % 5 == 0;
      static_cast<EBiVec3&>(ls.prop_entry) = EBiVec3{v3(j, 12), v3(j, 15)};
      ls.prop_entry.dalpha = f(j, 18);
      ls.prop_entry.fail_flag = j % 2;
      static_cast<EBiVec3&>(ls.prop_exit) = EBiVec3{v3(j, 19), v3(j, 22)};
      ls.prop_exit.dalpha = f(j, 25);
      ls.prop_exit.fail_flag = j % 3;
      ls.phi_center = f(j, 26);
      ls.phi_delta = f(j, 27);
      ls.q_min = f(j, 28);
      ls.q_max = f(j, 29);
      ls.dphi_track = f(j, 30);
      ls.dq_track = f(j, 31);
      ls.cov_xx = f(j, 32);
      ls.cov_xy = f(j, 33);
      ls.cov_yy = f(j, 34);
      ls.cov_zz = f(j, 35);
      ls.p1 = j % 100;
      ls.p2 = j % 100 + 1;
      ls.q1 = j % 13;
      ls.q2 = j % 13 + 2;
      ls.p1_sec = j % 17;
      ls.p2_sec = j % 17 + 3;
      ls.q1_sec = j % 19;
      ls.q2_sec = j % 19 + 4;
      ls.n_hits_scanned = j;
      ls.n_hits_masked = j / 2;
      ls.n_hits_precut = j / 3;
      ls.n_hits_presel = j / 4;
      ls.n_hits_pqueue = j / 5;
      ls.hermite_mid_dev = v3(j, 36);
      const int ls_id = s.trace_layersearch(std::move(ls)).id;

      TrHitMatch hm{-1, child, ls_id, j % 40, j * 3, (i % 2) == 1};
      hm.kine_on_plane = EBiVec3{v3(j, 40), v3(j, 43)};
      hm.t_hermite = f(j, 46);
      hm.d_plane_h3 = f(j, 47);
      hm.dphi = f(j, 48);
      hm.dq = f(j, 49);
      hm.hit_q_half_len = f(j, 50);
      hm.score = f(j, 51);
      hm.passed_preselect = i % 2;
      hm.residual_x = f(j, 52);
      hm.residual_y = f(j, 53);
      hm.residual_z = f(j, 54);
      hm.is_sec_layer = i % 3 == 1;
      hm.sub_rank = j % 6;
      hm.full_rank = j % 7;
      hm.passed_pqueue = i % 4 == 0;
      TrHitMatch& hmr = s.trace_hitmatch(std::move(hm));
      const int ku_id = s.trace_new_kalman_update(hmr.id, state_id, f(j, 55), f(j, 56));
      hmr.kalman_id = ku_id;
      s.tr_kalmanupdate(ku_id).chi2_acc = f(j, 57);
      s.tr_kalmanupdate(ku_id).accepted = i % 2;
      s.tr_kalmanupdate(ku_id).state_id_out = child;

      TrBkFitUpdate bu{-1, state_id, child, j % 30, j * 5, j - 7, i, j % 2};
      bu.chi2 = f(j, 58);
      bu.chi2_cum = f(j, 59);
      bu.kine_on_plane = EBiVec3{v3(j, 60), v3(j, 63)};
      bu.residual_x = f(j, 66);
      bu.residual_y = f(j, 67);
      bu.residual_z = f(j, 68);
      s.trace_bkfitupdate(std::move(bu));
    }
  }

  struct Ev {
    unsigned run, lumi;
    unsigned long long event;
    std::string module;
    int n;
  };

  // The tracks of an event: three, each with a hit, a hole and a fit outlier.
  std::vector<mkfit::Track> makeTracks(int n) {
    std::vector<mkfit::Track> tracks(3);
    for (int t = 0; t < 3; ++t) {
      tracks[t].setLabel(2 * (100 * n + 2 * t + 1));
      tracks[t].addHitIdx(7 + 3 * t + n, 1, 0.f);
      tracks[t].addHitIdx(mkfit::Hit::kHitMissIdx, 2, 0.f);
      tracks[t].addHitIdx(mkfit::Hit::fitOutlierIdx(11 + 5 * t + n), 3, 0.f);
    }
    return tracks;
  }

  // The inputs of an event, with a Hits row for each of 50 layers: the indices the records and the tracks name, and
  // each one plus one, so that a hit's position in its row differs from its index.
  juice::JuiceInputTables makeInputs(const Ev& e, const mkfit::TraceStore& s, const std::vector<mkfit::Track>& tracks) {
    std::vector<std::set<int>> idx(50);
    auto add = [&](int layer, int i) {
      idx.at(layer).insert(i);
      idx.at(layer).insert(i + 1);
    };
    for (const TrHitMatch& r : s.trHitMatches_)
      add(r.layer, r.hit);
    for (const TrBkFitUpdate& r : s.trBkFitUpdates_)
      add(r.layer, r.hit);
    for (const mkfit::Track& t : tracks)
      for (int h = 0; h < t.nTotalHits(); ++h) {
        const mkfit::HitOnTrack hot = t.getHitOnTrack(h);
        if (hot.index >= 0)
          add(hot.layer, hot.index);
        else if (mkfit::Hit::isFitOutlierIdx(hot.index))
          add(hot.layer, mkfit::Hit::hitIdxOfFitOutlier(hot.index));
      }
    juice::JuiceInputTables T;
    T.run = e.run;
    T.lumi = e.lumi;
    T.event = e.event;
    T.module = e.module;
    for (int l = 0; l < 50; ++l) {
      auto& L = T.layers.emplace_back();
      L.layer = l;
      for (int i : idx[l]) {
        L.idx.push_back(i);
        L.x.push_back(f(i, l));
        L.y.push_back(f(i, l + 1));
        L.z.push_back(f(i, l + 2));
        L.err.push_back({{f(i, 3), 0.f, f(i, 4), 0.f, 0.f, f(i, 5)}});
        L.detid.push_back(1000 * l + i);
        L.det_in_layer.push_back(i % 100);
        L.charge_slot.push_back(i % 256);
        L.span_rows.push_back(1 + i % 3);
        L.span_cols.push_back(1 + i % 2);
      }
    }
    return T;
  }

  // A hit's index in the file: its position among the row's indices.
  int position(const juice::JuiceInputTables& T, int layer, int i) {
    const auto& v = T.layers.at(layer).idx;
    return std::lower_bound(v.begin(), v.end(), i) - v.begin();
  }

  // The store and the tracks as the file must have them: every hit index mapped.
  void mapExpected(const juice::JuiceInputTables& T, mkfit::TraceStore& s, std::vector<mkfit::Track>& tracks) {
    for (TrHitMatch& r : s.trHitMatches_)
      r.hit = position(T, r.layer, r.hit);
    for (TrBkFitUpdate& r : s.trBkFitUpdates_)
      r.hit = position(T, r.layer, r.hit);
    for (mkfit::Track& t : tracks)
      for (int h = 0; h < t.nTotalHits(); ++h) {
        const mkfit::HitOnTrack hot = t.getHitOnTrack(h);
        int i = hot.index;
        if (i >= 0)
          i = position(T, hot.layer, i);
        else if (mkfit::Hit::isFitOutlierIdx(i))
          i = mkfit::Hit::fitOutlierIdx(position(T, hot.layer, mkfit::Hit::hitIdxOfFitOutlier(i)));
        t.setHitIdxAtPos(h, mkfit::HitOnTrack(i, hot.layer));
      }
  }
}  // namespace

int main(int argc, char* argv[]) {
  const std::string file = argc > 1 ? argv[1] : "testJuiceMkFitRoundTrip.root";
  using namespace juice;

  const std::vector<Ev> evs = {{1, 3, 201, "initialStepTrackCandidatesMkFit", 50},
                               {1, 3, 202, "initialStepTrackCandidatesMkFit", 0},
                               {1, 3, 201, "initialStepTrackCandidatesMkFit", 50},
                               {1, 3, 201, "hltInitialStepTrackCandidatesMkFit", 7}};

  // The same events written in the caller (threads 0) and by writer threads; both take the store's records. In the
  // caller the inputs come first, so the trace is mapped and written in write(). With threads the trace comes first,
  // as in cmsRun, and waits for the inputs. One store is reused for every event, as MkFitProducer reuses its stream's
  // store.
  int bad = 0;
  for (int threads : {0, 4}) {
    const std::string fname = threads ? file : file.substr(0, file.rfind(".root")) + "-sync.root";
    std::printf("== %s, %d writer threads\n", fname.c_str(), threads);
    std::vector<std::string> memLines, doneLines;
    std::vector<std::vector<int>> expectedTrackHits;  // per row of Tracks, its hit_idx
    {
      JuiceWriter::Options opt;
      opt.threads = threads;
      JuiceWriter w(fname, opt, [&](const mkfit::TraceStore& r, const JuiceWriter::EventDone& d) {
        for (auto const& dg : mkfit::trace_digest::digest_store(r))
          doneLines.push_back(digestLine(d.run, d.lumi, d.event, d.module, d.pass, dg));
      });
      mkfit::TraceStore s;
      for (const auto& e : evs) {
        s.clear_trace();
        fill(s, e.n, e.n);
        std::vector<mkfit::Track> tracks = makeTracks(e.n);
        const JuiceInputTables T = makeInputs(e, s, tracks);
        mkfit::TraceStore expected = s;
        std::vector<mkfit::Track> expectedTracks = tracks;
        mapExpected(T, expected, expectedTracks);
        for (const mkfit::Track& t : expectedTracks) {
          auto& v = expectedTrackHits.emplace_back();
          for (int h = 0; h < t.nTotalHits(); ++h)
            v.push_back(t.getHitIdx(h));
        }
        mkfit::TraceEventInfo info;
        info.run = e.run;
        info.lumi = e.lumi;
        info.event = e.event;
        info.module = e.module;
        info.n_seeds_in = e.n + 1;
        info.out_tracks = &tracks;
        if (!threads)
          w.writeInputs(T);
        const int pass = w.write(s, info);
        if (threads)
          w.writeInputs(T);
        w.endEvent(e.run, e.lumi, e.event);
        for (auto const& d : mkfit::trace_digest::digest_store(expected))
          memLines.push_back(digestLine(e.run, e.lumi, e.event, e.module, pass, d));
        const std::size_t left = s.trCandMetas_.size() + s.trCandStates_.size() + s.trBkFitUpdates_.size();
        if (left) {
          std::printf("DIFF write() left %zu records in the store\n", left);
          ++bad;
        }
      }

      // Refused: a trace whose event gets no inputs, and inputs without a hit the waiting trace names.
      const Ev e{1, 3, 299, "initialStepTrackCandidatesMkFit", 5};
      mkfit::TraceEventInfo info;
      info.run = e.run;
      info.lumi = e.lumi;
      info.event = e.event;
      info.module = e.module;
      s.clear_trace();
      fill(s, e.n, e.n);
      w.write(s, info);
      try {
        w.endEvent(e.run, e.lumi, e.event);
        std::printf("DIFF endEvent() did not throw for a trace without inputs\n");
        ++bad;
      } catch (const std::runtime_error& x) {
        std::printf("refused, as expected: %s\n", x.what());
      }
      s.clear_trace();
      fill(s, e.n, e.n);
      JuiceInputTables T = makeInputs(e, s, {});
      const int emptied = s.trHitMatches_.front().layer;
      T.layers.at(emptied) = JuiceInputTables::LayerHits();
      T.layers.at(emptied).layer = emptied;
      w.write(s, info);
      try {
        w.writeInputs(T);
        std::printf("DIFF writeInputs() did not throw for a hit missing from Hits\n");
        ++bad;
      } catch (const std::runtime_error& x) {
        std::printf("refused, as expected: %s\n", x.what());
      }
      w.endEvent(e.run, e.lumi, e.event);
      w.close();
    }

    const auto fevs = readTraceFile(fname);
    std::vector<std::string> fileLines;
    for (const auto& fe : fevs) {
      for (int r = 0; r < 7; ++r) {
        fileLines.push_back(digestLine(fe.run, fe.lumi, fe.event, fe.module, fe.pass, fe.digest[r]));
        if ((std::size_t)fe.n_rec[r] != fe.digest[r].size)
          ++bad;
      }
      std::printf("event %u:%u:%llu %s pass=%d metas=%zu exported=%d out_matched=%d/%zu\n",
                  fe.run,
                  fe.lumi,
                  (unsigned long long)fe.event,
                  fe.module.c_str(),
                  fe.pass,
                  fe.digest[0].size,
                  fe.n_exported,
                  fe.n_out_matched,
                  fe.out_labels.size());
    }
    if (fileLines.size() != memLines.size() || doneLines.size() != memLines.size())
      ++bad;
    for (std::size_t i = 0; i < memLines.size() && i < fileLines.size() && i < doneLines.size(); ++i) {
      const bool eq = memLines[i] == fileLines[i] && memLines[i] == doneLines[i];
      bad += !eq;
      std::printf("%s %s\n", eq ? "same" : "DIFF", memLines[i].c_str());
      if (!eq)
        std::printf("     file: %s\n     done: %s\n", fileLines[i].c_str(), doneLines[i].c_str());
    }

    // The tracks' hit indices, and the Format entry.
    {
      auto reader = ROOT::RNTupleReader::Open("Tracks", fname);
      auto vHits = reader->GetView<std::vector<std::int32_t>>("hit_idx");
      std::size_t nEq = 0;
      for (auto i : reader->GetEntryRange())
        nEq +=
            i < expectedTrackHits.size() && std::vector<int>(vHits(i).begin(), vHits(i).end()) == expectedTrackHits[i];
      const bool eq = nEq == expectedTrackHits.size() && reader->GetNEntries() == expectedTrackHits.size();
      bad += !eq;
      std::printf(
          "%s Tracks hit_idx: %zu of %zu rows as mapped\n", eq ? "same" : "DIFF", nEq, expectedTrackHits.size());
    }
    {
      auto reader = ROOT::RNTupleReader::Open(JuiceWriter::kFormatName, fname);
      auto vVersion = reader->GetView<std::int32_t>("version");
      auto vHitIndex = reader->GetView<std::string>("hit_index");
      const bool eq = reader->GetNEntries() == 1 && vVersion(0) == JuiceWriter::kFormatVersion &&
                      vHitIndex(0) == JuiceWriter::kHitIndex;
      bad += !eq;
      std::printf("%s Format: %llu entries, version %d, hit_index %s\n",
                  eq ? "same" : "DIFF",
                  (unsigned long long)reader->GetNEntries(),
                  reader->GetNEntries() ? vVersion(0) : -1,
                  reader->GetNEntries() ? vHitIndex(0).c_str() : "-");
    }
  }
  std::printf("%s: %d mismatches\n", bad ? "FAILED" : "PASSED", bad);
  return bad ? 1 : 0;
}
