#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceTruthCompare.h"

#include "RecoTracker/MkFitCore/standalone/Event.h"
#include "RecoTracker/MkFitCore/standalone/EventFile/EventFile.h"

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mkfit {

  namespace {

    const char *const kPartName[4] = {"pixel barrel", "pixel endcap", "outer barrel", "outer endcap"};

    struct Out {
      FILE *f;
      void operator()(const char *fmt, ...) const __attribute__((format(printf, 2, 3))) {
        va_list ap;
        va_start(ap, fmt);
        std::vfprintf(f, fmt, ap);
        va_end(ap);
      }
    };

    double pct(long long a, long long b) { return b > 0 ? 100.0 * a / b : 0.0; }

    // The relative difference of two floats, 0 when equal.
    double rdiff(float a, float b) {
      if (a == b)
        return 0;
      const double d = std::abs((double)a - (double)b), s = std::max(std::abs((double)a), std::abs((double)b));
      return s > 0 ? d / s : d;
    }

  }  // namespace

  void trace_truth_compare_sample(const EventFileExtras &xa, const Event &B, const TraceTruthCompareOptions &opt) {
    const TrackerInfo &ti = Config::TrkInfo;
    const int nl = ti.n_layers();
    const std::string fname = opt.prefix + "-truth.txt";
    FILE *f = std::fopen(fname.c_str(), "w");
    if (!f)
      throw std::runtime_error("trace_truth_compare_sample: cannot open " + fname);
    const Out out{f};
    const EventFileTruth &T = xa.truth;
    out("# truth of %s (source '%s') against %s\n", opt.a_name.c_str(), T.source.c_str(), opt.b_name.c_str());
    auto part = [&](int l) { return (ti[l].is_pixel() ? 0 : 2) + (ti[l].is_barrel() ? 0 : 1); };

    // ---- 1. The hit map by B's mcHitID.
    int n_pix = 0, n_ot = 0;
    for (int l = 0; l < nl && l < (int)B.layerHits_.size(); ++l)
      (ti[l].is_pixel() ? n_pix : n_ot) += B.layerHits_[l].size();
    std::vector<std::vector<int>> key_b(nl);
    std::vector<std::pair<int, int>> to_b[2];
    to_b[0].assign(n_pix, {-1, -1});
    to_b[1].assign(n_ot, {-1, -1});
    long long n_bad_mc = 0;
    for (int l = 0; l < nl && l < (int)B.layerHits_.size(); ++l) {
      const int p = ti[l].is_pixel() ? 0 : 1;
      key_b[l].assign(B.layerHits_[l].size(), -1);
      for (int i = 0; i < (int)B.layerHits_[l].size(); ++i) {
        const int m = B.layerHits_[l][i].mcHitID();
        const int key = p == 0 ? m : m - n_pix;
        if (key < 0 || key >= (int)to_b[p].size() || to_b[p][key].first >= 0) {
          ++n_bad_mc;
          continue;
        }
        to_b[p][key] = {l, i};
        key_b[l][i] = key;
      }
    }
    auto b_of = [&](int l, int key) -> std::pair<int, int> {
      if (l < 0 || l >= nl)
        return {-1, -1};
      const auto &v = to_b[ti[l].is_pixel() ? 0 : 1];
      if (key < 0 || key >= (int)v.size())
        return {-1, -1};
      const auto r = v[key];
      return r.first == l ? r : std::pair<int, int>{-1, -1};
    };
    // A's hit (layer, index) -> its key, the hit's index in CMSSW, from A's Hits (idx); -1 when A has no such hit.
    std::vector<const std::vector<int> *> a_idx(nl, nullptr);
    for (const auto &r : xa.inputs.layers)
      if (r.layer >= 0 && r.layer < nl)
        a_idx[r.layer] = &r.idx;
    auto a_key = [&](int l, int i) -> int {
      if (l < 0 || l >= nl || !a_idx[l] || i < 0 || i >= (int)a_idx[l]->size())
        return -1;
      return (*a_idx[l])[i];
    };
    out("\n=== 1. hit map: B hits %d pixel, %d outer tracker; mcHitID outside the index space or twice: %lld\n",
        n_pix,
        n_ot,
        n_bad_mc);

    // ---- 2. Labels of every hit.
    auto b_label = [&](int l, int i) -> int {
      const int m = B.layerHits_[l][i].mcHitID();
      return m >= 0 && m < (int)B.simHitsInfo_.size() ? B.simHitsInfo_[m].mcTrackID() : -1;
    };
    const bool b_states = !B.simHitStates_.empty();
    auto b_state = [&](int l, int i) -> const SimHitState * {
      const int m = B.layerHits_[l][i].mcHitID();
      if (!b_states || m < 0 || m >= (int)B.simHitStates_.size() || !B.simHitStates_[m].is_valid())
        return nullptr;
      return &B.simHitStates_[m];
    };
    // A's labels and states in B's (layer, index).
    std::vector<std::vector<int>> a_lab(nl), a_st(nl);  // a_st: index into the layer's sim_hit_states row, -1 none
    std::vector<std::vector<const EventFileTruth::LayerSimHitStates *>> a_st_row(nl);
    for (int l = 0; l < nl && l < (int)B.layerHits_.size(); ++l) {
      a_lab[l].assign(B.layerHits_[l].size(), -1);
      a_st[l].assign(B.layerHits_[l].size(), -1);
      a_st_row[l].assign(B.layerHits_[l].size(), nullptr);
    }
    long long n_a_lab = 0, n_a_unmapped = 0, n_a_st = 0, n_a_st_unmapped = 0;
    for (const auto &row : T.layers)
      for (std::size_t k = 0; k < row.hit.size(); ++k) {
        ++n_a_lab;
        const auto [l, i] = b_of(row.layer, a_key(row.layer, row.hit[k]));
        if (l < 0) {
          ++n_a_unmapped;
          continue;
        }
        a_lab[l][i] = row.sim[k];
      }
    for (const auto &row : T.sim_hit_states)
      for (std::size_t k = 0; k < row.hit.size(); ++k) {
        ++n_a_st;
        const auto [l, i] = b_of(row.layer, a_key(row.layer, row.hit[k]));
        if (l < 0) {
          ++n_a_st_unmapped;
          continue;
        }
        a_st[l][i] = k;
        a_st_row[l][i] = &row;
      }

    enum { kNone = 0, kEqual, kAOnly, kBOnly, kDiffer, kNCls };
    const char *const cls_name[kNCls] = {"both without", "equal", "A only", "B only", "different"};
    long long n_cls[kNCls][5] = {};  // [class][part 0-3, all 4]
    // Within each class: does each side have a chosen sim hit (state), and are they the same one.
    long long n_sub[kNCls][4] = {};  // [class][0 A state, 1 B state, 2 both states equal position, 3 both, other]
    long long n_b_lab = 0;
    long long n_eq_prod[4] = {}, n_b_prod[4] = {};  // by the B label's Track::ProdType
    FILE *fl = std::fopen((opt.prefix + "-labels.txt").c_str(), "w");
    if (!fl)
      throw std::runtime_error("trace_truth_compare_sample: cannot open " + opt.prefix + "-labels.txt");
    std::fprintf(fl,
                 "# hits whose labels differ: class layer key pixel b_idx a_label b_label a_sh_idx a_linked "
                 "a_x a_y a_z a_px a_py a_pz b_x b_y b_z b_px b_py b_pz (states 0 when none)\n");
    std::vector<int> n_printed(kNCls, 0);
    std::string examples[kNCls];
    for (int l = 0; l < nl && l < (int)B.layerHits_.size(); ++l)
      for (int i = 0; i < (int)B.layerHits_[l].size(); ++i) {
        const int la = a_lab[l][i], lb = b_label(l, i);
        n_b_lab += lb >= 0;
        if (lb >= 0 && lb < (int)B.simTracks_.size()) {
          const int pt = std::clamp((int)B.simTracks_[lb].prodType(), 0, 3);
          ++n_b_prod[pt];
          n_eq_prod[pt] += la == lb;
        }
        const int c = la < 0 && lb < 0 ? kNone : la == lb ? kEqual : la >= 0 && lb < 0 ? kAOnly : la < 0 ? kBOnly : kDiffer;
        ++n_cls[c][part(l)];
        ++n_cls[c][4];
        const SimHitState *sb = b_state(l, i);
        const int ka = a_st[l][i];
        const auto *ra = a_st_row[l][i];
        n_sub[c][0] += ka >= 0;
        n_sub[c][1] += sb != nullptr;
        if (ka >= 0 && sb) {
          const bool same = ra->x[ka] == sb->x() && ra->y[ka] == sb->y() && ra->z[ka] == sb->z();
          ++n_sub[c][same ? 2 : 3];
        }
        if (c == kNone || c == kEqual)
          continue;
        float as[6] = {0, 0, 0, 0, 0, 0}, bs[6] = {0, 0, 0, 0, 0, 0};
        if (ka >= 0) {
          const float v[6] = {ra->x[ka], ra->y[ka], ra->z[ka], ra->px[ka], ra->py[ka], ra->pz[ka]};
          std::copy(v, v + 6, as);
        }
        if (sb) {
          const float v[6] = {sb->x(), sb->y(), sb->z(), sb->px(), sb->py(), sb->pz()};
          std::copy(v, v + 6, bs);
        }
        char buf[640];
        std::snprintf(buf,
                      sizeof(buf),
                      "%d %d %d %d %d %d %d %d %d %.7g %.7g %.7g %.7g %.7g %.7g %.7g %.7g %.7g %.7g %.7g %.7g\n",
                      c,
                      l,
                      key_b[l][i],
                      (int)ti[l].is_pixel(),
                      i,
                      la,
                      lb,
                      ka >= 0 ? ra->sh_idx[ka] : -1,
                      ka >= 0 ? (int)ra->linked[ka] : -2,
                      as[0], as[1], as[2], as[3], as[4], as[5], bs[0], bs[1], bs[2], bs[3], bs[4], bs[5]);
        std::fputs(buf, fl);
        if (n_printed[c]++ < opt.n_examples) {
          auto sim_desc = [](const TrackVec &v, int s) -> std::string {
            if (s < 0 || s >= (int)v.size())
              return "-";
            char b[160];
            std::snprintf(b,
                          sizeof(b),
                          "q %d pT %.3f eta %.3f prod %d",
                          v[s].charge(),
                          v[s].pT(),
                          v[s].momEta(),
                          (int)v[s].prodType());
            return b;
          };
          char e[1024];
          std::snprintf(e,
                        sizeof(e),
                        "    layer %d (%s) key %d: A %d (%s), sim hit %d %s; B %d (%s), %s\n",
                        l,
                        kPartName[part(l)],
                        key_b[l][i],
                        la,
                        sim_desc(T.simTracks, la).c_str(),
                        ka >= 0 ? ra->sh_idx[ka] : -1,
                        ka >= 0 ? (std::string("at (") + std::to_string(as[0]) + ", " + std::to_string(as[1]) + ", " +
                                   std::to_string(as[2]) + ") p " + std::to_string(std::hypot(as[3], as[4], as[5])))
                                      .c_str()
                                : "none",
                        lb,
                        sim_desc(B.simTracks_, lb).c_str(),
                        sb ? (std::string("sim hit at (") + std::to_string(bs[0]) + ", " + std::to_string(bs[1]) +
                              ", " + std::to_string(bs[2]) + ") p " + std::to_string(std::hypot(bs[3], bs[4], bs[5])))
                                 .c_str()
                           : "no sim hit state");
          examples[c] += e;
        }
      }
    std::fclose(fl);
    long long n_b = 0;
    for (int c = 0; c < kNCls; ++c)
      n_b += n_cls[c][4];
    out("\n=== 2. hit labels: B hits %lld; labelled by A %lld (%lld of them on no B hit), by B %lld; A's sim hit "
        "states %lld (%lld on no B hit)\n",
        n_b,
        n_a_lab,
        n_a_unmapped,
        n_b_lab,
        n_a_st,
        n_a_st_unmapped);
    out("  %-14s %10s %8s  %12s %12s %12s %12s   %s\n",
        "class",
        "hits",
        "%",
        kPartName[0],
        kPartName[1],
        kPartName[2],
        kPartName[3],
        "A state, B state, both states at one point, both at two points");
    for (int c = 0; c < kNCls; ++c)
      out("  %-14s %10lld %8.4f  %12lld %12lld %12lld %12lld   %lld %lld %lld %lld\n",
          cls_name[c],
          n_cls[c][4],
          pct(n_cls[c][4], n_b),
          n_cls[c][0],
          n_cls[c][1],
          n_cls[c][2],
          n_cls[c][3],
          n_sub[c][0],
          n_sub[c][1],
          n_sub[c][2],
          n_sub[c][3]);
    out("  agreement (equal or both without): %lld of %lld (%.4f %%); of the hits either labels: %lld of %lld (%.4f "
        "%%)\n",
        n_cls[kNone][4] + n_cls[kEqual][4],
        n_b,
        pct(n_cls[kNone][4] + n_cls[kEqual][4], n_b),
        n_cls[kEqual][4],
        n_b - n_cls[kNone][4],
        pct(n_cls[kEqual][4], n_b - n_cls[kNone][4]));
    out("  B's labels by the sim track's production type (not set, signal, in-time pileup, out-of-time pileup): %lld "
        "%lld %lld %lld; equal to A's: %lld %lld %lld %lld\n",
        n_b_prod[0],
        n_b_prod[1],
        n_b_prod[2],
        n_b_prod[3],
        n_eq_prod[0],
        n_eq_prod[1],
        n_eq_prod[2],
        n_eq_prod[3]);
    for (int c = kAOnly; c < kNCls; ++c)
      if (!examples[c].empty())
        out("  examples, %s:\n%s", cls_name[c], examples[c].c_str());

    // ---- 3. Sim tracks, by index.
    const TrackVec &SA = T.simTracks, &SB = B.simTracks_;
    const int ns = std::min(SA.size(), SB.size());
    long long n_q = 0, n_prod = 0, n_label = 0, n_state_bit = 0, n_chi2 = 0, n_hits_eq = 0, n_hits_none = 0;
    long long n_hits_unmapped = 0;
    double max_rd[6] = {0, 0, 0, 0, 0, 0};
    long long n_rd_big[6] = {0, 0, 0, 0, 0, 0};
    std::map<int, long long> chi2_diff;  // A - B layer count
    FILE *fs = std::fopen((opt.prefix + "-simtracks.txt").c_str(), "w");
    if (!fs)
      throw std::runtime_error("trace_truth_compare_sample: cannot open " + opt.prefix + "-simtracks.txt");
    std::fprintf(fs,
                 "# sim tracks whose hit lists differ: idx prod q pT eta nA nB | A hits as B (layer:idx) | B hits; "
                 "then whose chi2 (layers of the first track) differ: CHI2 idx chi2A chi2B\n");
    for (int s = 0; s < ns; ++s) {
      const Track &a = SA[s], &b = SB[s];
      n_q += a.charge() == b.charge();
      n_prod += a.prodType() == b.prodType();
      n_label += a.label() == s && b.label() == s;
      bool bit = true;
      for (int p = 0; p < 6; ++p) {
        const double r = rdiff(a.parameters()[p], b.parameters()[p]);
        bit = bit && a.parameters()[p] == b.parameters()[p];
        max_rd[p] = std::max(max_rd[p], r);
        n_rd_big[p] += r > 1e-5;
      }
      n_state_bit += bit;
      n_chi2 += a.chi2() == b.chi2();
      if (a.chi2() != b.chi2()) {
        ++chi2_diff[(int)a.chi2() - (int)b.chi2()];
        std::fprintf(fs, "CHI2 %d %g %g\n", s, a.chi2(), b.chi2());
      }
      std::vector<std::pair<int, int>> ha, hb;
      bool unm = false;
      for (int h = 0; h < a.nTotalHits(); ++h) {
        const auto m = b_of(a.getHitLyr(h), a_key(a.getHitLyr(h), a.getHitIdx(h)));
        unm = unm || m.first < 0;
        ha.push_back(m);
      }
      for (int h = 0; h < b.nTotalHits(); ++h)
        hb.emplace_back(b.getHitLyr(h), b.getHitIdx(h));
      n_hits_unmapped += unm;
      if (ha == hb) {
        ++n_hits_eq;
        n_hits_none += ha.empty();
        continue;
      }
      std::fprintf(fs,
                   "%d %d %d %.4f %.4f %zu %zu |",
                   s,
                   (int)b.prodType(),
                   b.charge(),
                   b.pT(),
                   b.momEta(),
                   ha.size(),
                   hb.size());
      for (const auto &h : ha)
        std::fprintf(fs, " %d:%d", h.first, h.second);
      std::fprintf(fs, " |");
      for (const auto &h : hb)
        std::fprintf(fs, " %d:%d", h.first, h.second);
      std::fprintf(fs, "\n");
    }
    std::fclose(fs);
    out("\n=== 3. sim tracks: A %zu, B %zu; compared by index: %d\n", SA.size(), SB.size(), ns);
    out("  equal charge %lld, production type %lld, label = index on both %lld, chi2 (layers of the first track) "
        "%lld\n",
        n_q,
        n_prod,
        n_label,
        n_chi2);
    out("  state (CCS: x y z 1/pT phi theta) bitwise equal %lld; per parameter the largest relative difference and the "
        "tracks above 1e-5:",
        n_state_bit);
    for (int p = 0; p < 6; ++p)
      out(" %.3g/%lld", max_rd[p], n_rd_big[p]);
    out("\n  hit lists equal (same hits, same order) %lld (%lld of them empty); different %lld; with a hit A has "
        "that B has not %lld\n",
        n_hits_eq,
        n_hits_none,
        ns - n_hits_eq,
        n_hits_unmapped);
    out("  chi2 differences (A - B: tracks):");
    for (const auto &[d, n] : chi2_diff)
      out(" %d:%lld", d, n);
    out("\n");

    // ---- 4. Seed labels, seeds matched by their hits.
    std::map<std::vector<std::pair<int, int>>, int> b_seed;
    long long n_b_seed_dup = 0;
    for (int k = 0; k < (int)B.seedTracks_.size(); ++k) {
      const Track &t = B.seedTracks_[k];
      std::vector<std::pair<int, int>> h;
      for (int j = 0; j < t.nTotalHits(); ++j)
        if (t.getHitIdx(j) >= 0)
          h.emplace_back(t.getHitLyr(j), t.getHitIdx(j));
      std::sort(h.begin(), h.end());
      n_b_seed_dup += !b_seed.emplace(h, k).second;
    }
    long long n_a_seed = 0, n_match = 0, n_lab_eq = 0, n_lab_both = 0, n_lab_a = 0, n_lab_b = 0, n_lab_diff = 0;
    long long n_a_seed_nohits = 0;
    FILE *fd = std::fopen((opt.prefix + "-seeds.txt").c_str(), "w");
    if (!fd)
      throw std::runtime_error("trace_truth_compare_sample: cannot open " + opt.prefix + "-seeds.txt");
    std::fprintf(fd, "# matched seeds whose labels differ: a_seed b_seed a_label b_label hits(B layer:idx)\n");
    for (const auto &s : T.seeds) {
      ++n_a_seed;
      if (s.hit_lyr.empty()) {
        ++n_a_seed_nohits;
        continue;
      }
      std::vector<std::pair<int, int>> h;
      bool ok = true;
      for (std::size_t j = 0; j < s.hit_lyr.size(); ++j) {
        const auto m = b_of(s.hit_lyr[j], a_key(s.hit_lyr[j], s.hit_idx[j]));
        ok = ok && m.first >= 0;
        h.push_back(m);
      }
      if (!ok)
        continue;
      std::sort(h.begin(), h.end());
      auto it = b_seed.find(h);
      if (it == b_seed.end())
        continue;
      ++n_match;
      const int la = s.sim, lb = B.seedTracks_[it->second].label();
      if (la == lb) {
        ++n_lab_eq;
        n_lab_both += la >= 0;
        continue;
      }
      if (la >= 0 && lb >= 0)
        ++n_lab_diff;
      else if (la >= 0)
        ++n_lab_a;
      else
        ++n_lab_b;
      std::fprintf(fd, "%d %d %d %d", s.seed, it->second, la, lb);
      for (const auto &x : h)
        std::fprintf(fd, " %d:%d", x.first, x.second);
      std::fprintf(fd, "\n");
    }
    std::fclose(fd);
    out("\n=== 4. seed labels: A input seeds %lld (%lld without hits in the table), B input seeds %zu (%lld with the "
        "hits of another)\n",
        n_a_seed,
        n_a_seed_nohits,
        B.seedTracks_.size(),
        n_b_seed_dup);
    out("  matched by their hits %lld; labels equal %lld (%lld of them a sim track, %lld both -1); A only %lld, B "
        "only %lld, different %lld\n",
        n_match,
        n_lab_eq,
        n_lab_both,
        n_lab_eq - n_lab_both,
        n_lab_a,
        n_lab_b,
        n_lab_diff);

    // ---- 5. Sim hit states at the hits.
    out("\n=== 5. sim hit states (Event::simHitStates_): B has %s; B's simTrackStates_ %zu entries\n",
        b_states ? "them" : "none (not in the sample or not read: --read-sim-hit-states)",
        B.simTrackStates_.size());
    if (b_states) {
      long long n_both = 0, n_a_only = 0, n_b_only = 0, n_pos_eq = 0, n_mom_eq = 0, n_all_eq = 0;
      double max_dpos = 0, max_rmom = 0;
      for (int l = 0; l < nl && l < (int)B.layerHits_.size(); ++l)
        for (int i = 0; i < (int)B.layerHits_[l].size(); ++i) {
          const SimHitState *sb = b_state(l, i);
          const int ka = a_st[l][i];
          if (ka < 0 && !sb)
            continue;
          if (ka < 0) {
            ++n_b_only;
            continue;
          }
          if (!sb) {
            ++n_a_only;
            continue;
          }
          ++n_both;
          const auto *ra = a_st_row[l][i];
          const bool pe = ra->x[ka] == sb->x() && ra->y[ka] == sb->y() && ra->z[ka] == sb->z();
          const bool me = ra->px[ka] == sb->px() && ra->py[ka] == sb->py() && ra->pz[ka] == sb->pz();
          n_pos_eq += pe;
          n_mom_eq += me;
          n_all_eq += pe && me;
          max_dpos = std::max(max_dpos,
                              (double)std::hypot(ra->x[ka] - sb->x(), ra->y[ka] - sb->y(), ra->z[ka] - sb->z()));
          max_rmom = std::max(
              {max_rmom, rdiff(ra->px[ka], sb->px()), rdiff(ra->py[ka], sb->py()), rdiff(ra->pz[ka], sb->pz())});
        }
      out("  hits with a state: both %lld, A only %lld, B only %lld; of both: position bitwise equal %lld, momentum "
          "%lld, all six %lld; largest distance %.3g cm, largest relative momentum difference %.3g\n",
          n_both,
          n_a_only,
          n_b_only,
          n_pos_eq,
          n_mom_eq,
          n_all_eq,
          max_dpos,
          max_rmom);
    }
    // ---- 6. A's link check: is the chosen sim hit named by a digi-sim link of the hit's cluster.
    {
      long long n[2][3] = {};    // [labelled by A][linked 1, 0, not checked]
      long long np[2][2] = {};   // labelled by A, [pixel, outer][linked 1, 0]
      std::vector<double> d[2];  // pixel hits: distance of the chosen sim hit to B's rec hit, [linked 1, 0]
      for (int l = 0; l < nl && l < (int)B.layerHits_.size(); ++l)
        for (int i = 0; i < (int)B.layerHits_[l].size(); ++i) {
          const int ka = a_st[l][i];
          if (ka < 0)
            continue;
          const auto *ra = a_st_row[l][i];
          const int lk = ra->linked[ka];
          const int col = lk == 1 ? 0 : lk == 0 ? 1 : 2;
          ++n[a_lab[l][i] >= 0 ? 1 : 0][col];
          if (col < 2 && a_lab[l][i] >= 0)
            ++np[ti[l].is_pixel() ? 0 : 1][col];
          if (col < 2 && ti[l].is_pixel()) {
            const Hit &h = B.layerHits_[l][i];
            d[col].push_back(std::hypot(ra->x[ka] - h.x(), ra->y[ka] - h.y(), ra->z[ka] - h.z()));
          }
        }
      auto q = [](std::vector<double> &v, double p) -> double {
        if (v.empty())
          return 0;
        std::sort(v.begin(), v.end());
        return v[std::min(v.size() - 1, (std::size_t)(p * v.size()))];
      };
      out("\n=== 6. %s's chosen sim hits named by a digi-sim link of the cluster (linked 1 / 0 / not checked): "
          "labelled hits %lld / %lld / %lld; hits whose label the arbitration cleared %lld / %lld / %lld\n",
          opt.a_name.c_str(),
          n[1][0],
          n[1][1],
          n[1][2],
          n[0][0],
          n[0][1],
          n[0][2]);
      out("  labelled hits, pixel: linked %lld, not %lld; outer tracker: linked %lld, not %lld\n",
          np[0][0],
          np[0][1],
          np[1][0],
          np[1][1]);
      out("  pixel hits, distance from the sim hit to B's rec hit, cm (median, 90 %%, 99 %%): linked %.4g %.4g %.4g; not "
          "linked %.4g %.4g %.4g\n",
          q(d[0], 0.5),
          q(d[0], 0.9),
          q(d[0], 0.99),
          q(d[1], 0.5),
          q(d[1], 0.9),
          q(d[1], 0.99));
    }
    std::fclose(f);
  }

}  // namespace mkfit
