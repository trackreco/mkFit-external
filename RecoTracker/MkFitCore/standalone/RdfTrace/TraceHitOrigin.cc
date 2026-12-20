#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceHitOrigin.h"
#include "RecoTracker/MkFitCore/standalone/EventFile/EventFile.h"

#include "RecoTracker/MkFitCore/standalone/ConfigStandalone.h"
#include "RecoTracker/MkFitCore/standalone/Event.h"
#include "RecoTracker/MkFitCore/standalone/TrackExtra.h"

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace mkfit {

  namespace {

    std::int64_t hkey(int layer, int idx) { return (std::int64_t(layer) << 32) | std::uint32_t(idx); }

    // A hit's origin; its class is cls_all (signal and pileup), which for a file without the pileup's fields is cls.
    struct Origin {
      int cls = 0;
      bool sec_only = false;  // class secondary and no own charge (signal or pileup)
      int sim = -1;
      float f_own = 0, f_sec = 0, f_pu = 0, f_unm = 0;
      int pdg = 0, proc = 0;  // the largest secondary, signal or pileup
      float f_pu_own = 0, f_pu_sec = 0, f_pu_unm = 0;
      int sim_all = -1;
    };

    // Column of a hit's class: 0 unlisted (no digi-sim link), 1 + Origin::cls.
    constexpr int kNCol = 5;
    const char *const kColName[kNCol] = {"unlisted", "none", "own", "secondary", "unknown"};
    constexpr int kColSec = 1 + EventFileHitOrigin::kSecondary;

    // Detector part of a layer: 0 pixel barrel, 1 pixel endcap, 2 outer barrel, 3 outer endcap.
    constexpr int kNPart = 4;
    const char *const kPartName[kNPart] = {"PXB", "PXE", "OTB", "OTE"};
    int part_of(int layer) {
      const LayerInfo &li = Config::TrkInfo[layer];
      return (li.is_pixel() ? 0 : 2) + (li.is_barrel() ? 0 : 1);
    }

    struct Counts {
      long long n[kNCol] = {0, 0, 0, 0, 0};
      long long n_sec_only = 0;  // of n[kColSec]: without any own charge
      long long tot() const {
        long long t = 0;
        for (long long v : n)
          t += v;
        return t;
      }
    };

    void print_counts_header(FILE *f, const char *what) {
      fprintf(f, "  %-34s %9s", what, "total");
      for (const char *c : kColName)
        fprintf(f, " %10s", c);
      fprintf(f, " %10s   secondary share\n", "sec_no_own");
    }
    void print_counts(FILE *f, const char *what, const Counts &c) {
      fprintf(f, "  %-34s %9lld", what, c.tot());
      for (long long v : c.n)
        fprintf(f, " %10lld", v);
      fprintf(f, " %10lld   %.4f\n", c.n_sec_only, c.tot() ? double(c.n[kColSec]) / c.tot() : 0.);
    }

    const char *prod_name(int p) {
      switch (p) {
        case 1:
          return "signal";
        case 2:
          return "in-time pileup";
        case 3:
          return "out-of-time pileup";
        default:
          return "not set";
      }
    }

    // The reco-to-sim association of each output track (the iteration records' final tracks, in record order) under
    // the Event's truth, as AnRun does it (an_sim_assoc_counts(): the track's own seed, its hits left out unless
    // MTV-like).
    std::vector<int> track_sims(const Event &ev) {
      std::vector<int> out;
      for (const IterationRecord &r : ev.iterations_)
        for (int i = 0; i < (int)r.finalTracks.size(); ++i) {
          const Track &c = r.finalTracks[i];
          TrackExtra extra(c.label());
          extra.findMatchingSeedHits(c, r.seeds[r.finalSeedIdx[i]], ev.layerHits_);
          extra.setMCTrackIDInfo(c, ev.layerHits_, ev.simHitsInfo_, ev.simTracks_, false, false);
          out.push_back(extra.mcTrackID());
        }
      return out;
    }

  }  // namespace

  bool trace_sim_track_selected(const Event &ev, int sim) {
    const Track &t = ev.simTracks_[sim];
    const float aeta = std::abs(t.momEta());
    const bool central = std::sqrt(t.x() * t.x() + t.y() * t.y()) < 3.5f && std::abs(t.z()) < 30.0f;
    return t.isFindable() && central && t.nUniqueLayers() >= 4 && aeta < 3.0f && t.pT() > 0.2f && t.pT() > 0.9f &&
           aeta < 2.5f;
  }

  TraceTrackSimSummary trace_track_sim_summary(const Event &ev, bool mtv) {
    // The MTV-like rule as --mtv-like-val sets it (mkFit.cc): 75 % of all hits, no minimum track length.
    const bool save_mtv = Config::mtvLikeValidation;
    const int save_min_hits = Config::nMinFoundHits, save_min_lay = Config::cmsSelMinLayers;
    Config::mtvLikeValidation = mtv;
    Config::nMinFoundHits = mtv ? 0 : save_min_hits;
    Config::cmsSelMinLayers = mtv ? 0 : save_min_lay;
    TraceTrackSimSummary u;
    u.track_sim = track_sims(ev);
    const TrackVec tracks = ev.allFinalTracks();
    Config::mtvLikeValidation = save_mtv;
    Config::nMinFoundHits = save_min_hits;
    Config::cmsSelMinLayers = save_min_lay;

    // A fake: the default rule, any track without a sim track (TrackExtra's codes < 0: also too short, not
    // findable, duplicate); the MTV-like rule, the probes' fake (code -1 or -5 to -9: no sim track by the hits).
    const std::vector<int> &ts = u.track_sim;
    u.n_trk = ts.size();
    u.n_assoc.assign(ev.simTracks_.size(), 0);
    for (std::size_t i = 0; i < ts.size(); ++i) {
      const Track &t = tracks[i];
      const bool sel = t.pT() > 0.9f && std::abs(t.momEta()) < 2.5f;
      const bool fake = mtv ? (ts[i] == -1 || (ts[i] <= -5 && ts[i] >= -9)) : ts[i] < 0;
      u.n_fake += fake;
      u.n_sel += sel;
      u.n_sel_fake += sel && fake;
      if (ts[i] >= 0 && ts[i] < (int)u.n_assoc.size())
        ++u.n_assoc[ts[i]];
    }
    // AnRun::RunSimTrackEfficiency()'s selection, without its charge cut.
    for (std::size_t s = 0; s < ev.simTracks_.size(); ++s) {
      if (!trace_sim_track_selected(ev, s))
        continue;
      ++u.s_sel;
      u.s_found += u.n_assoc[s] > 0;
      u.s_dup += u.n_assoc[s] > 1;
    }
    return u;
  }

  void trace_hit_origin_report(
      FILE *f, Event &ev, const EventFileExtras &x, const EventFileTruth &truth_w1, int rule, const Event *sample) {
    const int n_layers = Config::TrkInfo.n_layers();

    // The hit origin by (layer, index).
    std::unordered_map<std::int64_t, Origin> origin;
    long long n_rows = 0;
    for (const auto &l : x.hit_origin.layers) {
      ++n_rows;
      for (std::size_t k = 0; k < l.hit.size(); ++k) {
        Origin &o = origin[hkey(l.layer, l.hit[k])];
        o.cls = l.cls_all[k];
        o.sec_only = l.cls_all[k] == EventFileHitOrigin::kSecondary && l.f_own[k] + l.f_pu_own[k] <= 0.f;
        o.sim = l.sim[k];
        o.f_own = l.f_own[k];
        o.f_sec = l.f_sec[k];
        o.f_pu = l.f_pu[k];
        o.f_unm = l.f_unm[k];
        o.pdg = l.sec_pdg_all[k];
        o.proc = l.sec_proc_all[k];
        o.f_pu_own = l.f_pu_own[k];
        o.f_pu_sec = l.f_pu_sec[k];
        o.f_pu_unm = l.f_pu_unm[k];
        o.sim_all = l.sim_all[k];
      }
    }
    auto col_of = [&](int layer, int idx) -> int {
      auto it = origin.find(hkey(layer, idx));
      return it == origin.end() ? 0 : 1 + it->second.cls;
    };
    // Counts a hit into c.
    auto add = [&](Counts &c, int layer, int idx) {
      auto it = origin.find(hkey(layer, idx));
      if (it == origin.end()) {
        ++c.n[0];
        return;
      }
      ++c.n[1 + it->second.cls];
      c.n_sec_only += it->second.sec_only;
    };

    fprintf(f, "### hit origin report; rule %d (%s)\n", rule,
            rule == 0   ? "the truth as in the file"
            : rule == 1 ? "hits of class secondary have no sim track"
                        : "hits of class secondary without own charge have no sim track");
    fprintf(f, "### classes: %s\n",
            x.hit_origin.has_pileup_fields
                ? "cls_all, over the signal's and the pileup's charge (the file has the pileup's fields)"
                : "cls, the signal's charge only (the file has no pileup fields; pileup charge is unknown)");

    // ---- 1. The table.
    {
      long long n_hits_file = 0;
      for (const auto &l : x.inputs.layers)
        n_hits_file += l.idx.size();
      fprintf(f, "\n=== 1. TruthHitOrigin: %lld rows, %zu hits with simulated charge (a digi-sim link), of %lld hits "
              "in Hits\n", n_rows, origin.size(), n_hits_file);
      Counts all, by_part[kNPart];
      for (const auto &l : x.inputs.layers)
        for (int idx = 0; idx < (int)l.idx.size(); ++idx) {
          add(all, l.layer, idx);
          add(by_part[part_of(l.layer)], l.layer, idx);
        }
      print_counts_header(f, "hits of Hits");
      print_counts(f, "all", all);
      for (int p = 0; p < kNPart; ++p)
        print_counts(f, kPartName[p], by_part[p]);
      double s_own = 0, s_sec = 0, s_pu = 0, s_unm = 0;
      long long n_sec0 = 0, n_sec01 = 0, n_sec05 = 0;
      std::map<std::pair<int, int>, long long> types;
      for (const auto &[k, o] : origin) {
        s_own += o.f_own;
        s_sec += o.f_sec;
        s_pu += o.f_pu;
        s_unm += o.f_unm;
        n_sec0 += o.f_sec > 0;
        n_sec01 += o.f_sec > 0.1f;
        n_sec05 += o.f_sec > 0.5f;
        if (o.cls == EventFileHitOrigin::kSecondary)
          ++types[{o.pdg, o.proc}];
      }
      const double n = origin.size();
      fprintf(f, "  listed hits, mean fractions: own %.4f secondary %.4f pileup %.4f unmatched %.4f noise %.4f\n",
              s_own / n, s_sec / n, s_pu / n, s_unm / n, 1. - (s_own + s_sec + s_pu + s_unm) / n);
      fprintf(f, "  listed hits with f_sec > 0: %lld, > 0.1: %lld, > 0.5: %lld\n", n_sec0, n_sec01, n_sec05);
      {
        double p_own = 0, p_sec = 0, p_unm = 0;
        long long n_psec0 = 0, n_psec05 = 0, n_sec_pu = 0, n_own_pu = 0, n_sec_cls = 0, n_own_cls = 0;
        for (const auto &[k, o] : origin) {
          p_own += o.f_pu_own;
          p_sec += o.f_pu_sec;
          p_unm += o.f_pu_unm;
          n_psec0 += o.f_pu_sec > 0;
          n_psec05 += o.f_pu_sec > 0.5f;
          if (o.cls == EventFileHitOrigin::kSecondary) {
            ++n_sec_cls;
            n_sec_pu += o.f_pu_sec > o.f_sec;
          }
          if (o.cls == EventFileHitOrigin::kOwn) {
            ++n_own_cls;
            n_own_pu += o.f_pu_own > o.f_own;
          }
        }
        fprintf(f, "  listed hits, the pileup's mean fractions: own %.4f secondary %.4f unmatched %.4f\n", p_own / n,
                p_sec / n, p_unm / n);
        fprintf(f, "  listed hits with f_pu_sec > 0: %lld, > 0.5: %lld\n", n_psec0, n_psec05);
        fprintf(f, "  hits of class secondary %lld, the pileup's secondary charge the larger part %lld; of class own %lld, "
                "the pileup's own charge the larger part %lld\n", n_sec_cls, n_sec_pu, n_own_cls, n_own_pu);
      }
      std::vector<std::pair<long long, std::pair<int, int>>> tv;
      for (const auto &[k, v] : types)
        tv.push_back({v, k});
      std::sort(tv.rbegin(), tv.rend());
      fprintf(f, "  secondary-dominated hits by the largest secondary's (pdg, process):");
      for (std::size_t i = 0; i < std::min<std::size_t>(tv.size(), 12); ++i)
        fprintf(f, " (%d,%d) %lld;", tv[i].second.first, tv[i].second.second, tv[i].first);
      fprintf(f, "\n");
    }

    // ---- 2. Way 1's labels.
    std::unordered_map<std::int64_t, int> w1;  // (layer, index) -> way 1's sim track
    for (const auto &l : truth_w1.layers)
      for (std::size_t k = 0; k < l.hit.size(); ++k)
        w1[hkey(l.layer, l.hit[k])] = l.sim[k];
    auto prod_of = [&](int sim) -> int {
      return sim >= 0 && sim < (int)truth_w1.simTracks.size() ? (int)truth_w1.simTracks[sim].prodType() : 0;
    };
    {
      fprintf(f,
              "\n=== 2. way 1 (the loaded source's hit labels): %zu hits with a sim track, by the class of their "
              "charge\n",
              w1.size());
      Counts all, by_prod[4], by_part[kNPart];
      long long eq = 0, ne = 0, none = 0;
      // sim_all against way 1's label, for the hits of class own or secondary, by the label's production type.
      long long eq_all[4] = {0, 0, 0, 0}, ne_all[4] = {0, 0, 0, 0}, none_all[4] = {0, 0, 0, 0};
      for (const auto &[k, sim] : w1) {
        const int layer = k >> 32, idx = int(std::uint32_t(k));
        const int c = col_of(layer, idx);
        add(all, layer, idx);
        add(by_prod[prod_of(sim)], layer, idx);
        add(by_part[part_of(layer)], layer, idx);
        if (prod_of(sim) == 1 && (c == 2 || c == 3)) {
          const int os = origin.at(k).sim;
          (os < 0 ? none : os == sim ? eq : ne) += 1;
        }
        if (c == 2 || c == 3) {
          const int p = prod_of(sim), os = origin.at(k).sim_all;
          (os < 0 ? none_all[p] : os == sim ? eq_all[p] : ne_all[p]) += 1;
        }
      }
      print_counts_header(f, "way 1's labelled hits");
      print_counts(f, "all", all);
      for (int p = 0; p < 4; ++p)
        if (by_prod[p].tot())
          print_counts(f, (std::string("label: ") + prod_name(p)).c_str(), by_prod[p]);
      for (int p = 0; p < kNPart; ++p)
        print_counts(f, kPartName[p], by_part[p]);
      fprintf(f, "  signal-labelled hits of class own or secondary: the origin's sim track equals way 1's %lld, "
              "differs %lld, none %lld\n", eq, ne, none);
      for (int p = 0; p < 4; ++p)
        if (eq_all[p] + ne_all[p] + none_all[p] > 0)
          fprintf(f, "  hits of class own or secondary, label: %s: sim_all equals way 1's %lld, differs %lld, none %lld\n",
                  prod_name(p), eq_all[p], ne_all[p], none_all[p]);
    }

    // ---- 3. Way 1 against the sample.
    if (sample && x.has_inputs) {
      const int npix = x.inputs.n_hits_pixel;
      // The file's hits by their index in CMSSW (Hits' idx), the key of the sample's hits.
      std::unordered_map<std::int64_t, int> pos_of_key;  // (layer, CMSSW index) -> the file's index
      for (const auto &l : x.inputs.layers)
        for (std::size_t k = 0; k < l.idx.size(); ++k)
          pos_of_key[hkey(l.layer, l.idx[k])] = k;
      // (layer, the file's index) -> the sample's label, -1 none; a sample hit that is not in the file's Hits under
      // (layer, -1 - its CMSSW index), which no hit of the file has.
      std::unordered_map<std::int64_t, int> smp;
      std::unordered_map<std::int64_t, const Hit *> smp_hit;
      long long n_smp = 0, n_out = 0;
      for (int l = 0; l < (int)sample->layerHits_.size() && l < n_layers; ++l) {
        const bool pix = Config::TrkInfo[l].is_pixel();
        for (const Hit &h : sample->layerHits_[l]) {
          ++n_smp;
          const int id = h.mcHitID();
          const int idx = pix ? id : id - npix;
          if (id < 0 || idx < 0) {
            ++n_out;
            continue;
          }
          const int lab = id < (int)sample->simHitsInfo_.size() ? sample->simHitsInfo_[id].mcTrackID() : -1;
          auto p = pos_of_key.find(hkey(l, idx));
          const std::int64_t k = hkey(l, p == pos_of_key.end() ? -1 - idx : p->second);
          smp[k] = lab;
          smp_hit[k] = &h;
        }
      }
      long long n_map = 0, n_pos_eq = 0, n_no_smp = 0;
      for (const auto &l : x.inputs.layers)
        for (std::size_t k = 0; k < l.idx.size(); ++k) {
          auto it = smp_hit.find(hkey(l.layer, (int)k));
          if (it == smp_hit.end()) {
            ++n_no_smp;
            continue;
          }
          ++n_map;
          n_pos_eq += it->second->x() == l.x[k] && it->second->y() == l.y[k] && it->second->z() == l.z[k];
        }
      fprintf(f, "\n=== 3. way 1 against the sample's labels (the same physics event)\n");
      fprintf(f, "  map (mcHitID = index in pixel layers, %d + index in outer layers): sample hits %lld, %lld outside; "
              "hits of Hits with a sample hit %lld (positions bitwise equal %lld), without %lld\n",
              npix, n_smp, n_out, n_map, n_pos_eq, n_no_smp);
      long long n_s = 0;
      for (const auto &[k, lab] : smp)
        n_s += lab >= 0;
      Counts w1_only, w1_only_prod[4], s_only, both, w1_only_part[kNPart];
      long long w1_no_smp = 0;
      for (const auto &[k, sim] : w1) {
        auto it = smp.find(k);
        if (it == smp.end()) {
          ++w1_no_smp;
          continue;
        }
        const int layer = k >> 32, idx = int(std::uint32_t(k));
        if (it->second >= 0) {
          add(both, layer, idx);
        } else {
          add(w1_only, layer, idx);
          add(w1_only_prod[prod_of(sim)], layer, idx);
          add(w1_only_part[part_of(layer)], layer, idx);
        }
      }
      for (const auto &[k, lab] : smp)
        if (lab >= 0 && !w1.count(k))
          add(s_only, int(k >> 32), int(std::uint32_t(k)));
      fprintf(f, "  way 1 labels %zu hits, the sample %lld: %lld more by way 1; way 1 hits without a sample hit %lld\n",
              w1.size(), n_s, (long long)w1.size() - n_s, w1_no_smp);
      print_counts_header(f, "hits labelled by");
      print_counts(f, "way 1 only", w1_only);
      for (int p = 0; p < 4; ++p)
        if (w1_only_prod[p].tot())
          print_counts(f, (std::string("  way 1 only, label: ") + prod_name(p)).c_str(), w1_only_prod[p]);
      for (int p = 0; p < kNPart; ++p)
        print_counts(f, (std::string("  way 1 only, ") + kPartName[p]).c_str(), w1_only_part[p]);
      print_counts(f, "the sample only", s_only);
      print_counts(f, "both", both);
    } else {
      fprintf(f, "\n=== 3. way 1 against the sample: %s\n", sample ? "no inputs (Hits) in the file" : "no sample given");
    }

    // ---- 4. mkFit's picks.
    {
      fprintf(f, "\n=== 4. mkFit's picks on the classes (the trace's mc_match is way 1's, after the rule)\n");
      Counts acc[3], acc_mc[3];
      long long n_hm = 0;
      for (const TrHitMatch &m : ev.trHitMatches_) {
        if (m.kalman_id < 0 || m.kalman_id >= (int)ev.trKalmanUpdates_.size() || !ev.trKalmanUpdates_[m.kalman_id].accepted)
          continue;
        ++n_hm;
        int stage = -1;
        if (m.state_id >= 0 && m.state_id < (int)ev.trCandStates_.size()) {
          const int sid = ev.trCandStates_[m.state_id].stage_id;
          if (sid >= 0 && sid < (int)ev.trCandStages_.size())
            stage = ev.trCandStages_[sid].stage;
        }
        const int si = stage == 0 ? 0 : stage == 2 ? 1 : 2;
        add(acc[si], m.layer, m.hit);
        if (m.mc_match)
          add(acc_mc[si], m.layer, m.hit);
      }
      fprintf(f, "  accepted hit matches (TrKalmanUpdate::accepted through kalman_id): %lld\n", n_hm);
      print_counts_header(f, "accepted hit matches");
      const char *sn[3] = {"forward search", "backward search", "other stage"};
      for (int s = 0; s < 3; ++s)
        if (acc[s].tot()) {
          print_counts(f, sn[s], acc[s]);
          print_counts(f, (std::string(sn[s]) + ", mc_match").c_str(), acc_mc[s]);
        }
      Counts bk, bk_sim;
      for (const TrBkFitUpdate &u : ev.trBkFitUpdates_) {
        add(bk, u.layer, u.hit);
        if (u.mc_track_id >= 0)
          add(bk_sim, u.layer, u.hit);
      }
      print_counts(f, "backward fit updates", bk);
      print_counts(f, "backward fit updates, with a sim", bk_sim);
    }

    // ---- 5. The reco-to-sim association under the loaded truth.
    {
      fprintf(f, "\n=== 5. output tracks and sim tracks under the loaded truth (rule %d)\n", rule);
      TraceTrackSimSummary sum[2] = {trace_track_sim_summary(ev, false), trace_track_sim_summary(ev, true)};
      const std::vector<int> sims[2] = {sum[0].track_sim, sum[1].track_sim};
      for (int mtv = 0; mtv < 2; ++mtv) {
        const TraceTrackSimSummary &u = sum[mtv];
        fprintf(f, "  %s: output tracks %lld, without a sim track (fake) %lld (%.2f%%); with pT > 0.9, |eta| < 2.5: "
                "%lld, fake %lld (%.2f%%); sim tracks selected %lld, found %lld (%.2f%%), with more than one track "
                "%lld\n",
                mtv ? "MTV-like rule (75 % of all hits, no minimum length; fake: no sim track by the hits)"
                    : "default rule (50 % of the hits beyond the seed, at least Config::nMinFoundHits; fake: any "
                      "track without a sim track)",
                u.n_trk,
                u.n_fake, u.n_trk ? 100. * u.n_fake / u.n_trk : 0., u.n_sel, u.n_sel_fake,
                u.n_sel ? 100. * u.n_sel_fake / u.n_sel : 0., u.s_sel, u.s_found,
                u.s_sel ? 100. * u.s_found / u.s_sel : 0., u.s_dup);
      }

      // The output tracks' hits on the classes; a hit "of the track's sim" when its label (loaded truth) is the
      // track's sim track by the default rule.
      const TrackVec tracks = ev.allFinalTracks();
      Counts hits_all, hits_own_sim;
      for (std::size_t i = 0; i < tracks.size(); ++i) {
        const Track &t = tracks[i];
        for (int h = 0; h < t.nTotalHits(); ++h) {
          const int lyr = t.getHitLyr(h), idx = t.getHitIdx(h);
          if (lyr < 0 || idx < 0)
            continue;
          add(hits_all, lyr, idx);
          const int lab = ev.simHitsInfo_[ev.layerHits_[lyr][idx].mcHitID()].mcTrackID();
          if (sims[0][i] >= 0 && lab == sims[0][i])
            add(hits_own_sim, lyr, idx);
        }
      }
      print_counts_header(f, "output tracks' hits");
      print_counts(f, "all", hits_all);
      print_counts(f, "with the label of the track's sim", hits_own_sim);

      // One line per output track, for comparing two rules.
      fprintf(f, "\n=== 5b. per output track: idx label n_found code(default) code(MTV-like) hits_secondary "
              "(TrackExtra::mcTrackID(): the sim track, or a negative code)\n");
      for (std::size_t i = 0; i < tracks.size(); ++i) {
        const Track &t = tracks[i];
        int n_sec = 0;
        for (int h = 0; h < t.nTotalHits(); ++h) {
          const int lyr = t.getHitLyr(h), idx = t.getHitIdx(h);
          if (lyr >= 0 && idx >= 0)
            n_sec += col_of(lyr, idx) == kColSec;
        }
        fprintf(f, "TRK %zu %d %d %d %d %d\n", i, t.label(), t.nFoundHits(), sims[0][i], sims[1][i], n_sec);
      }

      // One line per sim track of AnRun's selection, for comparing the selections of two rules.
      fprintf(f, "\n=== 5c. sim tracks of AnRun's MTV selection: idx charge pT eta n_unique_layers prod_type "
              "n_tracks(default) n_tracks(MTV-like)\n");
      for (std::size_t s = 0; s < ev.simTracks_.size(); ++s) {
        const Track &t = ev.simTracks_[s];
        if (!trace_sim_track_selected(ev, s))
          continue;
        int n_trk[2] = {0, 0};
        for (int mtv = 0; mtv < 2; ++mtv)
          for (int ts : sims[mtv])
            n_trk[mtv] += ts == (int)s;
        fprintf(f, "SIM %zu %d %.4f %.4f %d %d %d %d\n", s, t.charge(), t.pT(), t.momEta(), t.nUniqueLayers(),
                (int)t.prodType(), n_trk[0], n_trk[1]);
      }
    }
  }

}  // namespace mkfit
