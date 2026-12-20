#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceCompare.h"

#include "RecoTracker/MkFitCore/standalone/EventFile/EventFile.h"
#include "RecoTracker/MkFitCore/standalone/Event.h"
#include "RecoTracker/MkFitCore/standalone/TrackExtra.h"
#include "RecoTracker/MkFitCore/standalone/ConfigStandalone.h"

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"

#include <algorithm>
#include <array>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace mkfit {

  namespace {

    FILE *open_out(const std::string &prefix, const char *what) {
      const std::string fn = prefix + "-" + what + ".txt";
      FILE *f = fopen(fn.c_str(), "w");
      if (f == nullptr)
        throw std::runtime_error("trace_compare_same_event: can not open " + fn);
      return f;
    }

    // Prints to the summary file and to stdout.
    struct Out {
      FILE *f;
      template <typename... Args>
      void operator()(const char *fmt, Args... args) {
        fprintf(f, fmt, args...);
        printf(fmt, args...);
      }
      void operator()(const char *s) {
        fputs(s, f);
        fputs(s, stdout);
      }
    };

    std::uint64_t lkey(int layer, int key) { return (std::uint64_t(std::uint32_t(layer)) << 32) | std::uint32_t(key); }

    // The map from A's hits takes a B hit at most this far away, cm (10 um).
    constexpr double kMaxHitDist = 1e-3;

    //==========================================================================
    // The hit map: B's (layer, index) -> the key, the hit's index in CMSSW (the cluster index); A's (layer, index) ->
    // the key, from A's Hits (idx).
    //==========================================================================

    struct HitMap {
      const TrackerInfo &ti;
      const Event &B;
      int n_pix = 0, n_ot = 0;                    // B's hits
      std::vector<std::vector<int>> b_key;        // [layer][idx] -> key, -1 none
      std::vector<std::pair<int, int>> to_b[2];  // [0 pixel, 1 outer tracker][key] -> (layer, idx)
      std::vector<std::vector<int>> a_key;        // [layer][A's idx] -> key (A's Hits); empty without A's Hits
      int n_bad_mc = 0, n_dup_key = 0;

      // The map from A's hits (by_pos): what became of A's hits.
      bool by_pos = false;
      double max_d = 0;
      long long n_a = 0, n_mapped = 0, n_no_module = 0, n_far = 0, n_b_twice = 0, n_bad_key = 0;
      std::vector<double> d_mapped;  // A-B distance of each mapped hit, cm

      void count_b() {
        for (int l = 0; l < (int)B.layerHits_.size(); ++l)
          (pix(l) ? n_pix : n_ot) += B.layerHits_[l].size();
      }

      // From A's hits: each to the nearest B hit of the same layer and module, within max_dist (cm); a B hit taken
      // once. Keys are A's indices (index spaces n_hits_pixel, n_hits_outer).
      HitMap(const TrackerInfo &t, const Event &b, const EventFileInputs &in, double max_dist)
          : ti(t), B(b), by_pos(true), max_d(max_dist) {
        count_b();
        const int nl = b.layerHits_.size();
        b_key.resize(nl);
        for (int l = 0; l < nl; ++l)
          b_key[l].assign(b.layerHits_[l].size(), -1);
        to_b[0].assign(in.n_hits_pixel, {-1, -1});
        to_b[1].assign(in.n_hits_outer, {-1, -1});
        a_key.resize(nl);
        for (const auto &r : in.layers) {
          const int l = r.layer;
          if (l < 0 || l >= nl)
            continue;
          a_key[l] = r.idx;
          const HitVec &bh = b.layerHits_[l];
          std::unordered_map<unsigned int, std::vector<int>> by_module;
          for (int i = 0; i < (int)bh.size(); ++i)
            by_module[bh[i].detIDinLayer()].push_back(i);
          auto &tb = to_b[pix(l) ? 0 : 1];
          for (std::size_t k = 0; k < r.idx.size(); ++k) {
            ++n_a;
            const int key = r.idx[k];
            if (key < 0 || key >= (int)tb.size()) {
              ++n_bad_key;
              continue;
            }
            auto dist = [&](int i) {
              const Hit &h = bh[i];
              return std::sqrt((h.x() - r.x[k]) * (h.x() - r.x[k]) + (h.y() - r.y[k]) * (h.y() - r.y[k]) +
                               (h.z() - r.z[k]) * (h.z() - r.z[k]));
            };
            int best = -1;
            double best_d = 1e30;
            auto it = by_module.find(r.det_in_layer[k]);
            if (it == by_module.end()) {
              ++n_no_module;
              continue;
            }
            for (int i : it->second) {
              const double d = dist(i);
              if (d < best_d) {
                best_d = d;
                best = i;
              }
            }
            if (best_d > max_d) {
              ++n_far;
              continue;
            }
            if (b_key[l][best] >= 0) {
              ++n_b_twice;
              continue;
            }
            b_key[l][best] = key;
            tb[key] = {l, best};
            ++n_mapped;
            d_mapped.push_back(best_d);
          }
        }
      }

      HitMap(const TrackerInfo &t, const Event &b) : ti(t), B(b) {
        const int nl = b.layerHits_.size();
        count_b();
        b_key.resize(nl);
        to_b[0].assign(n_pix, {-1, -1});
        to_b[1].assign(n_ot, {-1, -1});
        for (int l = 0; l < nl; ++l) {
          const int part = pix(l) ? 0 : 1;
          const int n = part == 0 ? n_pix : n_ot;
          b_key[l].assign(b.layerHits_[l].size(), -1);
          for (int i = 0; i < (int)b.layerHits_[l].size(); ++i) {
            const int m = b.layerHits_[l][i].mcHitID();
            const int key = part == 0 ? m : m - n_pix;
            if (key < 0 || key >= n) {
              ++n_bad_mc;
              continue;
            }
            if (to_b[part][key].first >= 0) {
              ++n_dup_key;
              continue;
            }
            to_b[part][key] = {l, i};
            b_key[l][i] = key;
          }
        }
      }
      bool pix(int l) const { return ti[l].is_pixel(); }
      int key_b(int l, int i) const {
        if (l < 0 || l >= (int)b_key.size() || i < 0 || i >= (int)b_key[l].size())
          return -1;
        return b_key[l][i];
      }
      int key_a(int l, int i) const {
        if (l < 0 || l >= (int)a_key.size() || i < 0 || i >= (int)a_key[l].size())
          return -1;
        return a_key[l][i];
      }
      // B's (layer, idx) of the hit with that key in the part (pixel, outer tracker) of layer l, which can be on
      // another layer; (-1, -1) when B has no hit with that key.
      std::pair<int, int> b_of(int l, int key) const {
        if (l < 0 || l >= (int)b_key.size())
          return {-1, -1};
        const auto &v = to_b[pix(l) ? 0 : 1];
        if (key < 0 || key >= (int)v.size())
          return {-1, -1};
        return v[key];
      }
    };

    //==========================================================================
    // One side's records, indexed.
    //==========================================================================

    struct Side {
      const Event &E;
      bool is_a;
      const HitMap &hm;
      std::vector<std::vector<int>> states_of_meta;  // state ids of a meta, increasing
      std::vector<int> pos_in_meta;                  // [state id] -> position in states_of_meta[meta]
      std::vector<std::vector<int>> ls_of_state, hm_of_state, ku_of_state, bu_of_state;
      std::vector<int> ls_pos, hm_pos, ku_pos;  // [record id] -> position in its state's list
      std::vector<int> meta_of_seed;            // [seed index] -> meta id

      Side(const Event &e, bool a, const HitMap &h) : E(e), is_a(a), hm(h) {
        const int n_st = E.trCandStates_.size();
        states_of_meta.resize(E.trCandMetas_.size());
        pos_in_meta.assign(n_st, -1);
        for (const TrCandState &s : E.trCandStates_) {
          if (s.meta_id < 0 || s.meta_id >= (int)states_of_meta.size())
            throw std::runtime_error("TraceCompare: a state without a valid meta");
          pos_in_meta[s.id] = states_of_meta[s.meta_id].size();
          states_of_meta[s.meta_id].push_back(s.id);
        }
        ls_of_state.resize(n_st);
        hm_of_state.resize(n_st);
        ku_of_state.resize(n_st);
        bu_of_state.resize(n_st);
        ls_pos.assign(E.trLayerSearches_.size(), -1);
        hm_pos.assign(E.trHitMatches_.size(), -1);
        ku_pos.assign(E.trKalmanUpdates_.size(), -1);
        for (const TrLayerSearch &r : E.trLayerSearches_) {
          ls_pos[r.id] = ls_of_state.at(r.state_id).size();
          ls_of_state[r.state_id].push_back(r.id);
        }
        for (const TrHitMatch &r : E.trHitMatches_) {
          hm_pos[r.id] = hm_of_state.at(r.state_id).size();
          hm_of_state[r.state_id].push_back(r.id);
        }
        for (const TrKalmanUpdate &r : E.trKalmanUpdates_) {
          ku_pos[r.id] = ku_of_state.at(r.state_id_in).size();
          ku_of_state[r.state_id_in].push_back(r.id);
        }
        for (const TrBkFitUpdate &r : E.trBkFitUpdates_)
          bu_of_state.at(r.state_id_in).push_back(r.id);
        int max_seed = -1;
        for (const TrCandMeta &m : E.trCandMetas_)
          max_seed = std::max(max_seed, m.seed);
        meta_of_seed.assign(max_seed + 1, -1);
        for (const TrCandMeta &m : E.trCandMetas_)
          if (m.seed >= 0)
            meta_of_seed[m.seed] = m.id;
      }
      int key(int layer, int hit) const { return is_a ? hm.key_a(layer, hit) : hm.key_b(layer, hit); }
      int state_pos(int state_id) const { return state_id >= 0 ? pos_in_meta[state_id] : -1; }
    };

    //==========================================================================
    // Comparison of one seed pair.
    //==========================================================================

    struct Diff {
      bool found = false;
      int stage = -1, state_pos = -1, layer = -1, step = -1;
      std::string rec, field, va, vb;
    };

    // Largest differences of the floats compared before the first structural difference.
    struct Num {
      double par_sig = 0;  // |d par_i| / sqrt(cov_ii), A's covariance
      double err_rel = 0;  // |d cov_ij| / sqrt(cov_ii cov_jj)
      double ls_rel = 0, hm_rel = 0, hit_rel = 0, ku_rel = 0, bu_rel = 0;
      long long n_float = 0, n_neq = 0;
    };

    struct Cmp {
      Diff d;
      Num n;
      int stage = -1, spos = -1, layer = -1, step = -1;

      bool fail(const char *rec, const char *field, const std::string &va, const std::string &vb) {
        if (!d.found) {
          d.found = true;
          d.stage = stage;
          d.state_pos = spos;
          d.layer = layer;
          d.step = step;
          d.rec = rec;
          d.field = field;
          d.va = va;
          d.vb = vb;
        }
        return false;
      }
      bool eqi(const char *rec, const char *field, long long a, long long b) {
        return a == b || fail(rec, field, std::to_string(a), std::to_string(b));
      }
      // The first float that is not equal: where, as "stage pos record.field".
      std::string first_float;
      void neq(const char *what) {
        if (n.n_neq++ == 0)
          first_float = std::to_string(stage) + " " + std::to_string(spos) + " " + what;
      }
      void fl(double &mx, float a, float b, const char *what, float floor = 1e-6f) {
        ++n.n_float;
        if (a == b || (std::isnan(a) && std::isnan(b)))
          return;
        neq(what);
        const double r =
            std::abs(double(a) - double(b)) / std::max({std::abs(double(a)), std::abs(double(b)), double(floor)});
        mx = std::max(mx, r);
      }
      // Parameter differences in units of A's CCS sigmas on the plane perpendicular to the track
      // (TrackState::errCCS(momDir())); the covariance compared as stored, the 5x5 curvilinear matrix.
      void tstate(const TrackState &a, const TrackState &b) {
        const TrackErrCCS ca = a.errCCS(a.momDir());
        for (int i = 0; i < 6; ++i) {
          ++n.n_float;
          const float pa = a.parameters[i], pb = b.parameters[i];
          if (pa == pb)
            continue;
          neq("state.par");
          const double s = std::sqrt(std::abs(double(ca(i, i))));
          const double r = std::abs(double(pa) - double(pb)) / (s > 0 ? s : 1e-30);
          n.par_sig = std::max(n.par_sig, r);
        }
        for (int i = 0; i < 5; ++i)
          for (int j = 0; j <= i; ++j) {
            ++n.n_float;
            const float ea = a.errors.At(i, j), eb = b.errors.At(i, j);
            if (ea == eb)
              continue;
            neq("state.cov");
            const double s = std::sqrt(std::abs(double(a.errors.At(i, i)) * double(a.errors.At(j, j))));
            const double r = std::abs(double(ea) - double(eb)) / (s > 0 ? s : 1e-30);
            n.err_rel = std::max(n.err_rel, r);
          }
      }
    };

    // A's state ia against B's state ib, at position c.spos of the stage, with their layer searches, hit matches,
    // Kalman and backward-fit updates; returns false at the first discrete difference.
    bool cmp_state(Cmp &c, const Side &A, int ia, const Side &B, int ib) {
      const TrCandState &a = A.E.trCandStates_[ia], &b = B.E.trCandStates_[ib];
      c.layer = a.layer;
      c.step = a.step;
      if (!c.eqi("state", "layer", a.layer, b.layer) || !c.eqi("state", "step", a.step, b.step) ||
          !c.eqi("state", "parent", A.state_pos(a.parent_id), B.state_pos(b.parent_id)) ||
          !c.eqi("state", "charge", a.state.charge, b.state.charge))
        return false;
      c.tstate(a.state, b.state);

      // Layer searches.
      const auto &la = A.ls_of_state[ia], &lb = B.ls_of_state[ib];
      if (!c.eqi("ls", "count", la.size(), lb.size()))
        return false;
      for (std::size_t k = 0; k < la.size(); ++k) {
        const TrLayerSearch &x = A.E.trLayerSearches_[la[k]], &y = B.E.trLayerSearches_[lb[k]];
        if (!c.eqi("ls", "layer", x.layer, y.layer) || !c.eqi("ls", "layer_sec", x.layer_sec, y.layer_sec) ||
            !c.eqi("ls", "wsr", x.wsr, y.wsr) || !c.eqi("ls", "wsr_in_gap", x.wsr_in_gap, y.wsr_in_gap))
          return false;
        c.fl(c.n.ls_rel, x.phi_center, y.phi_center, "ls.phi_center");
        c.fl(c.n.ls_rel, x.phi_delta, y.phi_delta, "ls.phi_delta");
        c.fl(c.n.ls_rel, x.q_min, y.q_min, "ls.q_min");
        c.fl(c.n.ls_rel, x.q_max, y.q_max, "ls.q_max");
        c.fl(c.n.ls_rel, x.dphi_track, y.dphi_track, "ls.dphi_track");
        c.fl(c.n.ls_rel, x.dq_track, y.dq_track, "ls.dq_track");
        c.fl(c.n.ls_rel, x.cov_xx, y.cov_xx, "ls.cov_xx", 1e-12f);
        c.fl(c.n.ls_rel, x.cov_yy, y.cov_yy, "ls.cov_yy", 1e-12f);
        c.fl(c.n.ls_rel, x.cov_zz, y.cov_zz, "ls.cov_zz", 1e-12f);
        if (!c.eqi("ls", "p1", x.p1, y.p1) || !c.eqi("ls", "p2", x.p2, y.p2) || !c.eqi("ls", "q1", x.q1, y.q1) ||
            !c.eqi("ls", "q2", x.q2, y.q2) || !c.eqi("ls", "p1_sec", x.p1_sec, y.p1_sec) ||
            !c.eqi("ls", "p2_sec", x.p2_sec, y.p2_sec) || !c.eqi("ls", "q1_sec", x.q1_sec, y.q1_sec) ||
            !c.eqi("ls", "q2_sec", x.q2_sec, y.q2_sec))
          return false;
        if (!c.eqi("ls", "n_hits_scanned", x.n_hits_scanned, y.n_hits_scanned) ||
            !c.eqi("ls", "n_hits_masked", x.n_hits_masked, y.n_hits_masked) ||
            !c.eqi("ls", "n_hits_precut", x.n_hits_precut, y.n_hits_precut))
          return false;
      }

      // Hit matches: the hits by their key; then what the pre-selection made of them.
      const auto &ha = A.hm_of_state[ia], &hb = B.hm_of_state[ib];
      if (!c.eqi("hm", "count", ha.size(), hb.size()))
        return false;
      for (std::size_t k = 0; k < ha.size(); ++k) {
        const TrHitMatch &x = A.E.trHitMatches_[ha[k]], &y = B.E.trHitMatches_[hb[k]];
        if (!c.eqi("hm", "layer", x.layer, y.layer))
          return false;
        const int kx = A.key(x.layer, x.hit), ky = B.key(y.layer, y.hit);
        if (kx != ky) {
          std::multiset<std::uint64_t> sa, sb;
          for (int id : ha)
            sa.insert(lkey(A.E.trHitMatches_[id].layer, A.key(A.E.trHitMatches_[id].layer, A.E.trHitMatches_[id].hit)));
          for (int id : hb)
            sb.insert(lkey(B.E.trHitMatches_[id].layer, B.key(B.E.trHitMatches_[id].layer, B.E.trHitMatches_[id].hit)));
          return c.fail("hm", sa == sb ? "hit (same set, other order)" : "hit", std::to_string(kx), std::to_string(ky));
        }
        if (!c.eqi("hm", "search", x.search_id >= 0 ? A.ls_pos[x.search_id] : -1,
                   y.search_id >= 0 ? B.ls_pos[y.search_id] : -1) ||
            !c.eqi("hm", "is_sec_layer", x.is_sec_layer, y.is_sec_layer))
          return false;
        c.fl(c.n.hit_rel, x.hit_q_half_len, y.hit_q_half_len, "hm.hit_q_half_len");
        c.fl(c.n.hm_rel, x.dphi, y.dphi, "hm.dphi");
        c.fl(c.n.hm_rel, x.dq, y.dq, "hm.dq");
        c.fl(c.n.hm_rel, x.t_hermite, y.t_hermite, "hm.t_hermite");
        c.fl(c.n.hm_rel, x.score, y.score, "hm.score");
        c.fl(c.n.hm_rel, x.residual_x, y.residual_x, "hm.residual_x", 1e-4f);
        c.fl(c.n.hm_rel, x.residual_y, y.residual_y, "hm.residual_y", 1e-4f);
        if (!c.eqi("hm", "passed_preselect", x.passed_preselect, y.passed_preselect))
          return false;
      }
      for (std::size_t k = 0; k < ha.size(); ++k) {
        const TrHitMatch &x = A.E.trHitMatches_[ha[k]], &y = B.E.trHitMatches_[hb[k]];
        if (!c.eqi("hm", "passed_pqueue", x.passed_pqueue, y.passed_pqueue) ||
            !c.eqi("hm", "sub_rank", x.sub_rank, y.sub_rank) || !c.eqi("hm", "full_rank", x.full_rank, y.full_rank))
          return false;
      }
      for (std::size_t k = 0; k < la.size(); ++k) {
        const TrLayerSearch &x = A.E.trLayerSearches_[la[k]], &y = B.E.trLayerSearches_[lb[k]];
        if (!c.eqi("ls", "n_hits_presel", x.n_hits_presel, y.n_hits_presel) ||
            !c.eqi("ls", "n_hits_pqueue", x.n_hits_pqueue, y.n_hits_pqueue))
          return false;
      }

      // Kalman updates.
      const auto &ka = A.ku_of_state[ia], &kb = B.ku_of_state[ib];
      if (!c.eqi("ku", "count", ka.size(), kb.size()))
        return false;
      for (std::size_t k = 0; k < ka.size(); ++k) {
        const TrKalmanUpdate &x = A.E.trKalmanUpdates_[ka[k]], &y = B.E.trKalmanUpdates_[kb[k]];
        if (!c.eqi("ku", "hit_match", A.hm_pos[x.hit_match_id], B.hm_pos[y.hit_match_id]))
          return false;
        c.fl(c.n.ku_rel, x.chi2, y.chi2, "ku.chi2");
        c.fl(c.n.ku_rel, x.chi2_trk, y.chi2_trk, "ku.chi2_trk");
        c.fl(c.n.ku_rel, x.chi2_acc, y.chi2_acc, "ku.chi2_acc");
        if (!c.eqi("ku", "accepted", x.accepted, y.accepted) ||
            !c.eqi("ku", "state_out", A.state_pos(x.state_id_out), B.state_pos(y.state_id_out)))
          return false;
      }

      // Backward-fit updates.
      const auto &ba = A.bu_of_state[ia], &bb = B.bu_of_state[ib];
      if (!c.eqi("bu", "count", ba.size(), bb.size()))
        return false;
      for (std::size_t k = 0; k < ba.size(); ++k) {
        const TrBkFitUpdate &x = A.E.trBkFitUpdates_[ba[k]], &y = B.E.trBkFitUpdates_[bb[k]];
        if (!c.eqi("bu", "layer", x.layer, y.layer) ||
            !c.eqi("bu", "hit", A.key(x.layer, x.hit), B.key(y.layer, y.hit)) ||
            !c.eqi("bu", "step", x.step, y.step) || !c.eqi("bu", "fail", x.fail, y.fail) ||
            !c.eqi("bu", "state_out", A.state_pos(x.state_id_out), B.state_pos(y.state_id_out)))
          return false;
        c.fl(c.n.bu_rel, x.chi2, y.chi2, "bu.chi2");
        c.fl(c.n.bu_rel, x.chi2_cum, y.chi2_cum, "bu.chi2_cum");
        c.fl(c.n.bu_rel, x.residual_x, y.residual_x, "bu.residual_x", 1e-4f);
        c.fl(c.n.bu_rel, x.residual_y, y.residual_y, "bu.residual_y", 1e-4f);
      }

      return c.eqi("state", "has_children", a.has_children, b.has_children) &&
             c.eqi("state", "on_final_path", a.on_final_path, b.on_final_path);
    }

    // The three stages of a seed pair, then the meta. Returns the comparison.
    Cmp cmp_meta(const Side &A, int ma, const Side &B, int mb) {
      Cmp c;
      const TrCandMeta &a = A.E.trCandMetas_[ma], &b = B.E.trCandMetas_[mb];
      for (int s = 0; s < 3; ++s) {
        c.stage = s;
        c.spos = -1;
        c.layer = c.step = -1;
        const int sa = a.stage_ids[s], sb = b.stage_ids[s];
        if (!c.eqi("stage", "present", sa >= 0, sb >= 0))
          return c;
        if (sa < 0)
          continue;
        std::vector<int> va, vb;
        for (int id : A.states_of_meta[ma])
          if (A.E.trCandStates_[id].stage_id == sa)
            va.push_back(id);
        for (int id : B.states_of_meta[mb])
          if (B.E.trCandStates_[id].stage_id == sb)
            vb.push_back(id);
        const std::size_t n = std::min(va.size(), vb.size());
        for (std::size_t k = 0; k < n; ++k) {
          c.spos = k;
          if (!cmp_state(c, A, va[k], B, vb[k]))
            return c;
        }
        c.spos = n;
        c.layer = c.step = -1;
        if (!c.eqi("stage", "n_states", va.size(), vb.size()))
          return c;
        const TrCandStage &xa = A.E.trCandStages_[sa], &xb = B.E.trCandStages_[sb];
        if (!c.eqi("stage", "root_state", A.state_pos(xa.root_state_id), B.state_pos(xb.root_state_id)) ||
            !c.eqi("stage", "final_state", A.state_pos(xa.final_state_id), B.state_pos(xb.final_state_id)))
          return c;
      }
      c.stage = 3;
      c.spos = c.layer = c.step = -1;
      c.eqi("meta", "fwd_rank_max", a.fwd_rank_max, b.fwd_rank_max) &&
          c.eqi("meta", "fwd_rank_max_layer", a.fwd_rank_max_layer, b.fwd_rank_max_layer) &&
          c.eqi("meta", "fwd_rank_over_layer", a.fwd_rank_over_layer, b.fwd_rank_over_layer) &&
          c.eqi("meta", "fwd_stop_reason", a.fwd_stop_reason, b.fwd_stop_reason) &&
          c.eqi("meta", "exported", a.cand >= 0, b.cand >= 0);
      return c;
    }

    //==========================================================================
    // Printing for the detailed view.
    //==========================================================================

    // sig: the CCS sigmas on the plane perpendicular to the track (TrackState::errCCS(momDir())).
    void print_tstate(FILE *f, const char *pfx, const TrackState &s) {
      const TrackErrCCS e = s.errCCS(s.momDir());
      fprintf(f,
              "%s q=%+d par=(%.9g, %.9g, %.9g, %.9g, %.9g, %.9g) sig=(%.4g, %.4g, %.4g, %.4g, %.4g, %.4g)\n",
              pfx,
              s.charge,
              s.parameters[0],
              s.parameters[1],
              s.parameters[2],
              s.parameters[3],
              s.parameters[4],
              s.parameters[5],
              std::sqrt(e(0, 0)),
              std::sqrt(e(1, 1)),
              std::sqrt(e(2, 2)),
              std::sqrt(e(3, 3)),
              std::sqrt(e(4, 4)),
              std::sqrt(e(5, 5)));
    }

    void print_state_full(FILE *f, const Side &S, const char *name, int sid) {
      const Event &E = S.E;
      const TrCandState &s = E.trCandStates_[sid];
      fprintf(f,
              "  %s state pos %d (id %d) layer %d step %d parent pos %d children %d final %d\n",
              name,
              S.state_pos(sid),
              sid,
              s.layer,
              s.step,
              S.state_pos(s.parent_id),
              s.has_children,
              s.on_final_path);
      print_tstate(f, "     ", s.state);
      for (int id : S.ls_of_state[sid]) {
        const TrLayerSearch &x = E.trLayerSearches_[id];
        fprintf(f,
                "     LS layer %d/%d wsr %d gap %d phi %.7g+-%.7g q [%.7g, %.7g] dphi_trk %.7g dq_trk %.7g "
                "bins p[%d,%d) q[%d,%d) sec p[%d,%d) q[%d,%d) scanned %d masked %d precut %d presel %d pqueue %d\n",
                x.layer,
                x.layer_sec,
                x.wsr,
                x.wsr_in_gap,
                x.phi_center,
                x.phi_delta,
                x.q_min,
                x.q_max,
                x.dphi_track,
                x.dq_track,
                x.p1,
                x.p2,
                x.q1,
                x.q2,
                x.p1_sec,
                x.p2_sec,
                x.q1_sec,
                x.q2_sec,
                x.n_hits_scanned,
                x.n_hits_masked,
                x.n_hits_precut,
                x.n_hits_presel,
                x.n_hits_pqueue);
      }
      for (int id : S.hm_of_state[sid]) {
        const TrHitMatch &x = E.trHitMatches_[id];
        fprintf(f,
                "     HM layer %d key %d sec %d dphi %.7g dq %.7g qhl %.5g t %.5g res (%.5g, %.5g) presel %d "
                "pq %d rank %d/%d score %.7g kalman %d\n",
                x.layer,
                S.key(x.layer, x.hit),
                x.is_sec_layer,
                x.dphi,
                x.dq,
                x.hit_q_half_len,
                x.t_hermite,
                x.residual_x,
                x.residual_y,
                x.passed_preselect,
                x.passed_pqueue,
                x.sub_rank,
                x.full_rank,
                x.score,
                x.kalman_id >= 0 ? S.ku_pos[x.kalman_id] : -1);
      }
      for (int id : S.ku_of_state[sid]) {
        const TrKalmanUpdate &x = E.trKalmanUpdates_[id];
        const TrHitMatch &h = E.trHitMatches_[x.hit_match_id];
        fprintf(f,
                "     KU hm %d (layer %d key %d) chi2 %.7g chi2_trk %.7g chi2_acc %.7g accepted %d out pos %d\n",
                S.hm_pos[x.hit_match_id],
                h.layer,
                S.key(h.layer, h.hit),
                x.chi2,
                x.chi2_trk,
                x.chi2_acc,
                x.accepted,
                S.state_pos(x.state_id_out));
      }
      for (int id : S.bu_of_state[sid]) {
        const TrBkFitUpdate &x = E.trBkFitUpdates_[id];
        fprintf(f,
                "     BU layer %d key %d step %d chi2 %.7g chi2_cum %.7g res (%.5g, %.5g) out pos %d\n",
                x.layer,
                S.key(x.layer, x.hit),
                x.step,
                x.chi2,
                x.chi2_cum,
                x.residual_x,
                x.residual_y,
                S.state_pos(x.state_id_out));
      }
    }

    // The first difference; for one in a stage, the ancestry of A's differing state, then that state and its parent in
    // full, each beside B's state at the same position.
    void print_detail(FILE *f, const Side &A, int ma, const Side &B, int mb, const Cmp &c) {
      const Diff &d = c.d;
      fprintf(f,
              "first difference: stage %d state pos %d layer %d step %d: %s.%s A=%s B=%s\n",
              d.stage,
              d.state_pos,
              d.layer,
              d.step,
              d.rec.c_str(),
              d.field.c_str(),
              d.va.c_str(),
              d.vb.c_str());
      fprintf(f,
              "  floats before it: %lld compared, %lld not bitwise equal; max |dpar|/sigma %.3g, |dcov|/(sig sig) %.3g, "
              "ls %.3g, hm %.3g, hit %.3g, ku %.3g, bu %.3g\n",
              c.n.n_float,
              c.n.n_neq,
              c.n.par_sig,
              c.n.err_rel,
              c.n.ls_rel,
              c.n.hm_rel,
              c.n.hit_rel,
              c.n.ku_rel,
              c.n.bu_rel);
      if (d.stage < 0 || d.stage > 2)
        return;
      const int sa = A.E.trCandMetas_[ma].stage_ids[d.stage], sb = B.E.trCandMetas_[mb].stage_ids[d.stage];
      std::vector<int> va, vb;
      if (sa >= 0)
        for (int id : A.states_of_meta[ma])
          if (A.E.trCandStates_[id].stage_id == sa)
            va.push_back(id);
      if (sb >= 0)
        for (int id : B.states_of_meta[mb])
          if (B.E.trCandStates_[id].stage_id == sb)
            vb.push_back(id);
      // The path to the differing state: its ancestors in the stage, on side A.
      if (d.state_pos >= 0 && d.state_pos < (int)va.size()) {
        std::vector<int> path;
        for (int id = va[d.state_pos]; id >= 0; id = A.E.trCandStates_[id].parent_id)
          path.push_back(id);
        fprintf(f, "  ancestry of A's state (pos: layer):");
        for (auto it = path.rbegin(); it != path.rend(); ++it)
          fprintf(f, " %d:%d", A.state_pos(*it), A.E.trCandStates_[*it].layer);
        fprintf(f, "\n");
        if (path.size() > 1) {
          // A's parent of the differing state in full, and B's state at the parent's position ("B parent").
          const int pa = A.E.trCandStates_[va[d.state_pos]].parent_id;
          if (pa >= 0) {
            print_state_full(f, A, "A parent", pa);
            const int ppos = A.state_pos(pa);
            if (ppos >= 0 && ppos < (int)B.states_of_meta[mb].size())
              print_state_full(f, B, "B parent", B.states_of_meta[mb][ppos]);
          }
        }
      }
      if (d.state_pos >= 0 && d.state_pos < (int)va.size())
        print_state_full(f, A, "A", va[d.state_pos]);
      if (d.state_pos >= 0 && d.state_pos < (int)vb.size())
        print_state_full(f, B, "B", vb[d.state_pos]);
    }

    //==========================================================================
    // Tracks and efficiency with B's truth.
    //==========================================================================

    // A track's valid hits as sorted (layer, key) words; ok false when a hit has no key.
    std::vector<std::uint64_t> track_keys(const Track &t, bool is_a, const HitMap &hm, bool &ok) {
      std::vector<std::uint64_t> v;
      ok = true;
      for (int h = 0; h < t.nTotalHits(); ++h) {
        const int idx = t.getHitIdx(h), lyr = t.getHitLyr(h);
        if (idx < 0)
          continue;
        const int k = is_a ? hm.key_a(lyr, idx) : hm.key_b(lyr, idx);
        if (k < 0)
          ok = false;
        v.push_back(lkey(lyr, k));
      }
      std::sort(v.begin(), v.end());
      return v;
    }

    // A's track with its hits in B's index space; ok false when a hit has no B hit.
    Track to_b_space(const Track &t, const HitMap &hm, bool &ok) {
      Track r = t;
      ok = true;
      for (int h = 0; h < t.nTotalHits(); ++h) {
        HitOnTrack hot = t.getHitOnTrack(h);
        if (hot.index >= 0) {
          auto [l, i] = hm.b_of(hot.layer, hm.key_a(hot.layer, hot.index));
          if (l != hot.layer) {
            ok = false;
            hot.index = -1;
          } else
            hot.index = i;
        }
        r.setHitIdxAtPos(h, hot);
      }
      return r;
    }

    struct SimEff {
      std::vector<int> sel, seeded, found;  // per sim track of B
      int n_sel = 0, n_seeded = 0, n_found = 0;
    };

    // AnRun's RunSimTrackEfficiency() counts (AnRun-SimEff.cc) without its charge cut, with B's truth, for the given
    // seeds and tracks (both in B's hit index space). A track's seed is the first seed with the track's label, where
    // AnRun takes the iteration record's finalSeedIdx; with repeated seed labels the two can pick different seeds.
    SimEff sim_eff(const Event &B, const TrackVec &seeds, const TrackVec &tracks) {
      SimEff r;
      const int ns = B.simTracks_.size();
      r.sel.assign(ns, 0);
      r.seeded.assign(ns, 0);
      r.found.assign(ns, 0);
      std::map<int, int> seed_by_label;
      for (int i = 0; i < (int)seeds.size(); ++i)
        seed_by_label.emplace(seeds[i].label(), i);
      for (const Track &c : tracks) {
        TrackExtra extra(c.label());
        auto si = seed_by_label.find(c.label());
        if (si != seed_by_label.end())
          extra.findMatchingSeedHits(c, seeds[si->second], B.layerHits_);
        extra.setMCTrackIDInfo(c, B.layerHits_, B.simHitsInfo_, B.simTracks_, false, false);
        const int mc = extra.mcTrackID();
        if (mc >= 0 && mc < ns)
          ++r.found[mc];
      }
      for (const Track &s : seeds) {
        const int sl = B.simInfoForTrack(s).label;
        if (sl >= 0 && sl < ns)
          ++r.seeded[sl];
      }
      for (int i = 0; i < ns; ++i) {
        const Track &t = B.simTracks_[i];
        const float ae = std::abs(t.momEta()), pt = t.pT();
        const bool central = std::hypot(t.x(), t.y()) < 3.5f && std::abs(t.z()) < 30.0f;
        const bool base = t.isFindable() && central && t.nUniqueLayers() >= 4 && ae < 3.0f && pt > 0.2f;
        r.sel[i] = base && pt > 0.9f && ae < 2.5f;
        r.n_sel += r.sel[i];
        r.n_seeded += r.sel[i] && r.seeded[i] > 0;
        r.n_found += r.sel[i] && r.found[i] > 0;
      }
      return r;
    }

    struct Quantiles {
      std::vector<double> v;
      void add(double x) { v.push_back(x); }
      std::string str() {
        if (v.empty())
          return "(none)";
        std::sort(v.begin(), v.end());
        auto q = [&](double p) { return v[std::min<std::size_t>(v.size() - 1, std::size_t(p * v.size()))]; };
        char buf[256];
        double sum = 0;
        for (double x : v)
          sum += x;
        snprintf(buf,
                 sizeof(buf),
                 "n %zu min %.3g p10 %.3g median %.3g mean %.3g p90 %.3g p99 %.3g max %.3g",
                 v.size(),
                 v.front(),
                 q(0.1),
                 q(0.5),
                 sum / v.size(),
                 q(0.9),
                 q(0.99),
                 v.back());
        return buf;
      }
    };

  }  // namespace

  //============================================================================

  int trace_compare_map_tracks_to_b(const TrackVec &in, const Event &B, TrackVec &out, const EventFileExtras *xa) {
    const HitMap hm = xa && xa->has_hits ? HitMap(Config::TrkInfo, B, xa->inputs, kMaxHitDist) : HitMap(Config::TrkInfo, B);
    out.clear();
    out.reserve(in.size());
    int n_bad = 0;
    for (const Track &t : in) {
      bool ok;
      out.push_back(to_b_space(t, hm, ok));
      n_bad += !ok;
    }
    return n_bad;
  }

  void trace_compare_same_event(const Event &A, const EventFileExtras &xa, const Event &B,
                                const TraceCompareOptions &opt) {
    const TrackerInfo &ti = Config::TrkInfo;
    const int n_layers = ti.n_layers();
    FILE *fs = open_out(opt.prefix, "summary");
    Out out{fs};
    out("# trace_compare_same_event: A = %s, B = %s\n", opt.a_name.c_str(), opt.b_name.c_str());

    //--------------------------------------------------------------------------
    // 1. Hits
    //--------------------------------------------------------------------------

    // The map by B's mcHitID; with A's hits in the file also the map from them, which is then the one used.
    const HitMap hm_mc(ti, B);
    std::unique_ptr<HitMap> hm_pos;
    if (xa.has_hits)
      hm_pos = std::make_unique<HitMap>(ti, B, xa.inputs, kMaxHitDist);
    const HitMap &hm = hm_pos ? *hm_pos : hm_mc;
    long long n_b_hits = hm.n_pix + hm.n_ot;

    out("\n## 0. Inputs\n");
    {
      const BeamSpot &b = B.beamSpot_;
      out("B's beam spot: x %.9g y %.9g z %.9g sigma_z %.9g width_x %.9g width_y %.9g dxdz %.9g dydz %.9g\n",
          b.x, b.y, b.z, b.sigmaZ, b.beamWidthX, b.beamWidthY, b.dxdz, b.dydz);
      if (xa.has_inputs) {
        const BeamSpot &a = xa.inputs.beam_spot;
        out("A's beam spot: x %.9g y %.9g z %.9g sigma_z %.9g width_x %.9g width_y %.9g dxdz %.9g dydz %.9g\n",
            a.x, a.y, a.z, a.sigmaZ, a.beamWidthX, a.beamWidthY, a.dxdz, a.dydz);
        const float av[8] = {a.x, a.y, a.z, a.sigmaZ, a.beamWidthX, a.beamWidthY, a.dxdz, a.dydz};
        const float bv[8] = {b.x, b.y, b.z, b.sigmaZ, b.beamWidthX, b.beamWidthY, b.dxdz, b.dydz};
        const char *nm[8] = {"x", "y", "z", "sigma_z", "width_x", "width_y", "dxdz", "dydz"};
        std::string eq, ne;
        for (int i = 0; i < 8; ++i)
          (av[i] == bv[i] ? eq : ne) += std::string(" ") + nm[i];
        out("beam spot, A against B: equal:%s; different:%s\n", eq.empty() ? " none" : eq.c_str(),
            ne.empty() ? " none" : ne.c_str());
        out("A's dead bins: %zu (n_phi_bins %d); B: Config::useDeadModules %d, %zu layers of dead regions\n",
            xa.inputs.dead_layer.size(), xa.inputs.n_phi_bins, (int)Config::useDeadModules,
            internal::deadvectors.size());
        const EventFileGeometry here = event_file_geometry_of_config();
        out("geometry: A's md5 %s (stamp '%s'), this run's (B's) md5 %s (stamp '%s'): %s\n",
            xa.inputs.geom_md5.c_str(), xa.inputs.geom_version.c_str(), here.md5.c_str(), here.version.c_str(),
            xa.inputs.geom_md5 == here.md5 ? "the same" : "different");
      } else {
        out("A: no inputs in the file (beam spot, dead bins, geometry)\n");
      }
    }

    out("\n## 1. Hits\n");
    out("B: %lld hits, %d pixel and %d outer tracker; mcHitID outside the ntuple's index range: %d; keys twice: %d\n",
        n_b_hits,
        hm_mc.n_pix,
        hm_mc.n_ot,
        hm_mc.n_bad_mc,
        hm_mc.n_dup_key);
    if (hm_pos) {
      Quantiles qd;
      for (double d : hm_pos->d_mapped)
        qd.add(d);
      out("hit map from A's Hits (A's index spaces: pixel %d, outer %d): %lld A hits; mapped %lld (the nearest B hit "
          "of the same layer and module, within %.3g cm); no B hit in the module %lld; nearest farther %lld; B hit "
          "taken twice %lld; index outside its space %lld\n",
          xa.inputs.n_hits_pixel,
          xa.inputs.n_hits_outer,
          hm_pos->n_a,
          hm_pos->n_mapped,
          kMaxHitDist,
          hm_pos->n_no_module,
          hm_pos->n_far,
          hm_pos->n_b_twice,
          hm_pos->n_bad_key);
      out("  A-B distance of the mapped hits, cm: %s\n", qd.str().c_str());
      // The two maps, hit by hit, over all of A's hits.
      long long n_same = 0, n_diff = 0, n_pos_only = 0, n_mc_only = 0, n_none = 0;
      for (const auto &r : xa.inputs.layers)
        for (int key : r.idx) {
          const auto p = hm_pos->b_of(r.layer, key);
          const auto m = hm_mc.b_of(r.layer, key);
          if (p.first >= 0 && m.first >= 0)
            (p == m ? n_same : n_diff)++;
          else if (p.first >= 0)
            ++n_pos_only;
          else if (m.first >= 0)
            ++n_mc_only;
          else
            ++n_none;
        }
      out("the map from A's Hits against the mcHitID map, over A's hits: the same B hit %lld; another B hit %lld; "
          "mapped by Hits only %lld; by mcHitID only %lld; by neither %lld\n",
          n_same,
          n_diff,
          n_pos_only,
          n_mc_only,
          n_none);
      // The mapped hits compared field by field. The covariance per part (pixel, outer tracker): equal, and
      // the largest difference of the 6 terms per hit in units of the diagonal, |a_ij - b_ij| / sqrt(a_ii a_jj)
      // (A's diagonal), with the term it comes from.
      long long n_pair = 0, n_pos_eq = 0, n_err_eq = 0, n_packed_eq = 0, n_detid_eq = 0;
      long long n_part[2] = {0, 0}, n_err_eq_part[2] = {0, 0}, n_term_max[2][6] = {};
      Quantiles qe[2];
      static const int ti_i[6] = {0, 1, 1, 2, 2, 2}, ti_j[6] = {0, 0, 1, 0, 1, 2};  // SMatrixSym33 storage order
      static const int diag[3] = {0, 2, 5};
      static const char *term_name[6] = {"xx", "xy", "yy", "xz", "yz", "zz"};
      for (const auto &r : xa.inputs.layers) {
        const bool px = ti[r.layer].is_pixel();
        const int part = px ? 0 : 1;
        for (std::size_t k = 0; k < r.idx.size(); ++k) {
          const auto p = hm_pos->b_of(r.layer, r.idx[k]);
          if (p.first < 0)
            continue;
          ++n_pair;
          ++n_part[part];
          const Hit &h = B.layerHits_[p.first][p.second];
          const Hit ha = xa.inputs.make_hit(r, k, px);
          n_pos_eq += h.x() == r.x[k] && h.y() == r.y[k] && h.z() == r.z[k];
          const float *eb = h.errArray();
          const auto &ea = r.err[k];
          bool e_eq = true;
          double worst = 0;
          int worst_t = 0;
          for (int t = 0; t < 6; ++t) {
            e_eq = e_eq && eb[t] == ea[t];
            const double norm = std::sqrt(std::abs((double)ea[diag[ti_i[t]]] * ea[diag[ti_j[t]]]));
            const double d = norm > 0 ? std::abs((double)eb[t] - ea[t]) / norm : (eb[t] == ea[t] ? 0. : 1e30);
            if (d > worst) {
              worst = d;
              worst_t = t;
            }
          }
          n_err_eq += e_eq;
          n_err_eq_part[part] += e_eq;
          if (!e_eq)
            ++n_term_max[part][worst_t];
          qe[part].add(worst);
          n_packed_eq += h.detIDinLayer() == ha.detIDinLayer() && h.chargeSlot() == ha.chargeSlot() &&
                         h.spanRows() == ha.spanRows() && h.spanCols() == ha.spanCols();
          n_detid_eq += ti[r.layer].module_info(h.detIDinLayer()).detid == r.detid[k];
        }
      }
      out("mapped hits, A's Hits against B's hits: %lld pairs; position bitwise equal %lld; covariance bitwise equal "
          "%lld; detIDinLayer, charge slot, spanRows, spanCols all equal %lld; A's DetId = the DetId of B's module "
          "%lld\n",
          n_pair,
          n_pos_eq,
          n_err_eq,
          n_packed_eq,
          n_detid_eq);
      for (int part = 0; part < 2; ++part) {
        std::string terms;
        for (int t = 0; t < 6; ++t)
          terms += std::string(" ") + term_name[t] + " " + std::to_string(n_term_max[part][t]);
        out("  covariance, %s: %lld hits, bitwise equal %lld; largest |A - B| of the 6 terms per hit in units of A's "
            "diagonal, sqrt(A_ii A_jj): %s; the term of the largest, where unequal:%s\n",
            part == 0 ? "pixel" : "outer tracker",
            n_part[part],
            n_err_eq_part[part],
            qe[part].str().c_str(),
            terms.c_str());
      }
    }

    // A's largest key per layer (from Hits) against B's.
    {
      std::vector<int> a_n(n_layers, 0), b_n(n_layers, 0), b_cnt(n_layers, 0);
      for (const auto &l : xa.inputs.layers)
        if (l.layer >= 0 && l.layer < n_layers && !l.idx.empty())
          a_n[l.layer] = l.idx.back() + 1;
      for (int l = 0; l < n_layers; ++l)
        for (int i = 0; i < (int)B.layerHits_[l].size(); ++i) {
          b_n[l] = std::max(b_n[l], hm.key_b(l, i) + 1);
          ++b_cnt[l];
        }
      int n_eq = 0;
      std::string bad;
      for (int l = 0; l < n_layers; ++l) {
        if (a_n[l] == b_n[l])
          ++n_eq;
        else
          bad += " " + std::to_string(l) + ":" + std::to_string(a_n[l]) + "/" + std::to_string(b_n[l]);
      }
      out("largest key + 1 per layer (A's Hits against B's): %d of %d layers "
          "equal%s%s\n",
          n_eq,
          n_layers,
          bad.empty() ? "" : "; differ (layer:A/B):",
          bad.c_str());
      // No partition check: with a one-to-one map each key range is split among the layers of its part, but the
      // layers' key ranges interleave (cluster order is by module), so the check above compares only the largest key.
    }

    // Every (layer, key) A refers to: does B have a hit with that key in the same layer? With both maps: the same?
    {
      long long n_ref = 0, n_ok = 0, n_none = 0, n_other_layer = 0, n_maps_same = 0, n_maps_diff = 0;
      std::set<std::uint64_t> seen;
      auto chk = [&](int l, int k) {
        if (k < 0 || !seen.insert(lkey(l, k)).second)
          return;
        ++n_ref;
        auto [bl, bi] = hm.b_of(l, k);
        if (bl < 0)
          ++n_none;
        else if (bl != l)
          ++n_other_layer;
        else
          ++n_ok;
        if (hm_pos)
          (hm_mc.b_of(l, k) == hm_pos->b_of(l, k) ? n_maps_same : n_maps_diff)++;
      };
      for (const TrHitMatch &m : A.trHitMatches_)
        chk(m.layer, hm.key_a(m.layer, m.hit));
      for (const TrBkFitUpdate &u : A.trBkFitUpdates_)
        chk(u.layer, hm.key_a(u.layer, u.hit));
      for (const TrackVec *tv : {&xa.seeds, &xa.tracks, &xa.truth.simTracks})
        for (const Track &t : *tv)
          for (int h = 0; h < t.nTotalHits(); ++h)
            chk(t.getHitLyr(h), hm.key_a(t.getHitLyr(h), t.getHitIdx(h)));
      for (const auto &l : xa.truth.layers)
        for (int k : l.hit)
          chk(l.layer, hm.key_a(l.layer, k));
      out("distinct hits A refers to (records, seeds, tracks, truth): %lld; the key is a B hit in the same layer: "
          "%lld; in another layer: %lld; no B hit with the key: %lld (map %s)\n",
          n_ref,
          n_ok,
          n_other_layer,
          n_none,
          hm_pos ? "from A's Hits" : "by mcHitID");
      if (hm_pos)
        out("  of these, the two maps give the same B hit (or none) for %lld, different ones for %lld\n",
            n_maps_same,
            n_maps_diff);
    }

    // Positions: A's hit matches give the hit back as the state on the module plane minus the residual (module
    // frame of the mapped B hit's module). B's own hit matches, the same way, are the control.
    {
      struct PosStat {
        Quantiles d;
        long long n = 0, n_lt1um = 0, n_lt10um = 0, n_lt100um = 0, n_ge100um = 0, n_ge1mm = 0;
        std::unordered_map<std::uint64_t, double> max_by_hit;
      } pa, pb;
      auto rec = [&](PosStat &ps, const TrHitMatch &m, int bl, int bi) {
        if (m.residual_x < -999.f || bl < 0)
          return;
        const Hit &h = B.layerHits_[bl][bi];
        const ModuleInfo &mi = ti[bl].module_info(h.detIDinLayer());
        const SVector3 yd = mi.calc_ydir();
        const double px = m.kine_on_plane.pos.fX - (m.residual_x * mi.xdir[0] + m.residual_y * yd[0] + m.residual_z * mi.zdir[0]);
        const double py = m.kine_on_plane.pos.fY - (m.residual_x * mi.xdir[1] + m.residual_y * yd[1] + m.residual_z * mi.zdir[1]);
        const double pz = m.kine_on_plane.pos.fZ - (m.residual_x * mi.xdir[2] + m.residual_y * yd[2] + m.residual_z * mi.zdir[2]);
        const double d = std::sqrt((px - h.x()) * (px - h.x()) + (py - h.y()) * (py - h.y()) + (pz - h.z()) * (pz - h.z()));
        const std::uint64_t k = lkey(bl, bi);
        auto it = ps.max_by_hit.find(k);
        if (it == ps.max_by_hit.end())
          ps.max_by_hit.emplace(k, d);
        else
          it->second = std::max(it->second, d);
      };
      for (const TrHitMatch &m : A.trHitMatches_) {
        auto [bl, bi] = hm.b_of(m.layer, hm.key_a(m.layer, m.hit));
        rec(pa, m, bl == m.layer ? bl : -1, bi);
      }
      for (const TrHitMatch &m : B.trHitMatches_)
        rec(pb, m, m.layer, m.hit);
      for (PosStat *ps : {&pa, &pb}) {
        for (auto &[k, d] : ps->max_by_hit) {
          ps->d.add(d);
          ++ps->n;
          if (d < 1e-4)
            ++ps->n_lt1um;
          else if (d < 1e-3)
            ++ps->n_lt10um;
          else if (d < 1e-2)
            ++ps->n_lt100um;
          else
            ++ps->n_ge100um;
          if (d >= 0.1)
            ++ps->n_ge1mm;
        }
      }
      out("hit positions from the hit matches against B's hit of the same key (largest distance per hit, cm):\n");
      out("  A (cmsRun records, B's hits): %lld hits: < 1 um %lld, 1-10 um %lld, 10-100 um %lld, >= 100 um %lld "
          "(>= 1 mm %lld); %s\n",
          pa.n,
          pa.n_lt1um,
          pa.n_lt10um,
          pa.n_lt100um,
          pa.n_ge100um,
          pa.n_ge1mm,
          pa.d.str().c_str());
      out("  B (control, its own records): %lld hits: < 1 um %lld, 1-10 um %lld, 10-100 um %lld, >= 100 um %lld "
          "(>= 1 mm %lld); %s\n",
          pb.n,
          pb.n_lt1um,
          pb.n_lt10um,
          pb.n_lt100um,
          pb.n_ge100um,
          pb.n_ge1mm,
          pb.d.str().c_str());
      // The worst A hits, to <prefix>-hitpos.txt.
      std::vector<std::pair<double, std::uint64_t>> worst;
      for (auto &[k, d] : pa.max_by_hit)
        worst.emplace_back(d, k);
      std::sort(worst.rbegin(), worst.rend());
      FILE *fh = open_out(opt.prefix, "hitpos");
      fprintf(fh, "# A's hits by the distance of their position from the hit matches to B's hit of the same key\n");
      fprintf(fh, "# layer B-idx key d[cm] B-x B-y B-z\n");
      for (auto &[d, k] : worst) {
        const int l = k >> 32, i = k & 0xffffffff;
        const Hit &h = B.layerHits_[l][i];
        fprintf(fh, "%d %d %d %.4g %.6f %.6f %.6f\n", l, i, hm.key_b(l, i), d, h.x(), h.y(), h.z());
      }
      fclose(fh);
    }

    // Truth: B's sim track of a hit against A's, for the hits both label.
    {
      std::vector<std::unordered_map<int, int>> a_sim(n_layers);
      long long n_a_lab = 0;
      for (const auto &l : xa.truth.layers)
        if (l.layer >= 0 && l.layer < n_layers)
          for (std::size_t k = 0; k < l.hit.size(); ++k) {
            a_sim[l.layer][hm.key_a(l.layer, l.hit[k])] = l.sim[k];
            ++n_a_lab;
          }
      long long n_b_lab = 0, n_both = 0, n_b_only = 0, n_a_only = 0;
      std::map<int, std::map<int, int>> pairs;  // B sim -> A sim -> hits
      for (int l = 0; l < n_layers; ++l)
        for (int i = 0; i < (int)B.layerHits_[l].size(); ++i) {
          const int mc = B.layerHits_[l][i].mcHitID();
          const int sb = mc >= 0 && mc < (int)B.simHitsInfo_.size() ? B.simHitsInfo_[mc].mcTrackID() : -1;
          auto it = a_sim[l].find(hm.key_b(l, i));
          const int sa = it != a_sim[l].end() ? it->second : -1;
          n_b_lab += sb >= 0;
          if (sb >= 0 && sa >= 0) {
            ++n_both;
            ++pairs[sb][sa];
          } else if (sb >= 0)
            ++n_b_only;
          else if (sa >= 0)
            ++n_a_only;
        }
      long long n_major = 0;
      int n_sb = 0, n_sb_pure = 0;
      for (auto &[sb, m] : pairs) {
        int best = 0, tot = 0;
        for (auto &[sa, n] : m) {
          best = std::max(best, n);
          tot += n;
        }
        n_major += best;
        ++n_sb;
        n_sb_pure += best == tot;
      }
      out("truth: hits with a sim track: A %lld, B %lld; both %lld, B only %lld, A only %lld\n",
          n_a_lab,
          n_b_lab,
          n_both,
          n_b_only,
          n_a_only);
      out("  of the %lld hits both label, %lld (%.2f %%) carry the A sim track that most hits of their B sim track "
          "carry; %d of %d B sim tracks map to a single A sim track\n",
          n_both,
          n_major,
          n_both ? 100.0 * n_major / n_both : 0.0,
          n_sb_pure,
          n_sb);
    }

    //--------------------------------------------------------------------------
    // 2. Seeds (after mkFit's cleaning)
    //--------------------------------------------------------------------------

    out("\n## 2. Seeds after mkFit's seed cleaning\n");
    const TrackVec &sa_v = xa.seeds;
    const TrackVec &sb_v = B.trSeeds_;
    std::multimap<std::vector<std::uint64_t>, int> by_keys_b;
    int n_b_unmapped = 0;
    for (int i = 0; i < (int)sb_v.size(); ++i) {
      bool ok;
      auto k = track_keys(sb_v[i], false, hm, ok);
      n_b_unmapped += !ok;
      by_keys_b.emplace(k, i);
    }
    std::vector<int> b_of_a(sa_v.size(), -1), a_of_b(sb_v.size(), -1);
    int n_a_unmapped = 0;
    for (int i = 0; i < (int)sa_v.size(); ++i) {
      bool ok;
      auto k = track_keys(sa_v[i], true, hm, ok);
      n_a_unmapped += !ok;
      auto r = by_keys_b.equal_range(k);
      for (auto it = r.first; it != r.second; ++it)
        if (a_of_b[it->second] < 0) {
          a_of_b[it->second] = i;
          b_of_a[i] = it->second;
          break;
        }
    }
    int n_matched = 0;
    for (int i : b_of_a)
      n_matched += i >= 0;
    out("A %zu seeds, B %zu seeds; matched by their hits %d; A only %zu; B only %zu (seeds with a hit without a key: "
        "A %d, B %d)\n",
        sa_v.size(),
        sb_v.size(),
        n_matched,
        sa_v.size() - n_matched,
        sb_v.size() - n_matched,
        n_a_unmapped,
        n_b_unmapped);

    // Unmatched seeds: the most hits each shares with any seed of the other side, and with an unmatched one.
    {
      std::unordered_map<std::uint64_t, std::vector<int>> b_seeds_of_hit, a_seeds_of_hit;
      std::vector<std::vector<std::uint64_t>> ka(sa_v.size()), kb(sb_v.size());
      for (int i = 0; i < (int)sb_v.size(); ++i) {
        bool ok;
        kb[i] = track_keys(sb_v[i], false, hm, ok);
        for (auto k : kb[i])
          b_seeds_of_hit[k].push_back(i);
      }
      for (int i = 0; i < (int)sa_v.size(); ++i) {
        bool ok;
        ka[i] = track_keys(sa_v[i], true, hm, ok);
        for (auto k : ka[i])
          a_seeds_of_hit[k].push_back(i);
      }
      auto near = [](const std::vector<std::uint64_t> &k, const std::unordered_map<std::uint64_t, std::vector<int>> &idx,
                     const std::vector<int> &other_match) {
        std::map<int, int> shared;
        for (auto h : k) {
          auto it = idx.find(h);
          if (it != idx.end())
            for (int j : it->second)
              ++shared[j];
        }
        int best = 0, best_unmatched = 0;
        for (auto &[j, n] : shared) {
          best = std::max(best, n);
          if (other_match[j] < 0)
            best_unmatched = std::max(best_unmatched, n);
        }
        return std::pair<int, int>(best, best_unmatched);
      };
      std::map<std::string, int> cls_a, cls_b;
      for (int i = 0; i < (int)sa_v.size(); ++i)
        if (b_of_a[i] < 0) {
          auto [best, bu] = near(ka[i], b_seeds_of_hit, a_of_b);
          cls_a[std::to_string(ka[i].size()) + " hits, best B seed shares " + std::to_string(best) +
                " (an unmatched one " + std::to_string(bu) + ")"]++;
        }
      for (int i = 0; i < (int)sb_v.size(); ++i)
        if (a_of_b[i] < 0) {
          auto [best, bu] = near(kb[i], a_seeds_of_hit, b_of_a);
          cls_b[std::to_string(kb[i].size()) + " hits, best A seed shares " + std::to_string(best) +
                " (an unmatched one " + std::to_string(bu) + ")"]++;
        }
      out("A-only seeds by their overlap with B's seeds:\n");
      for (auto &[k, n] : cls_a)
        out("  %5d  %s\n", n, k.c_str());
      out("B-only seeds by their overlap with A's seeds:\n");
      for (auto &[k, n] : cls_b)
        out("  %5d  %s\n", n, k.c_str());
    }

    // Number of hits of the seeds, per side.
    {
      std::map<int, int> na, nb, nam, nbm;
      for (int i = 0; i < (int)sa_v.size(); ++i)
        ++(b_of_a[i] >= 0 ? nam : na)[sa_v[i].nFoundHits()];
      for (int i = 0; i < (int)sb_v.size(); ++i)
        ++(a_of_b[i] >= 0 ? nbm : nb)[sb_v[i].nFoundHits()];
      std::set<int> keys;
      for (auto *m : {&na, &nb, &nam, &nbm})
        for (auto &[k, n] : *m)
          keys.insert(k);
      out("seeds by number of hits (matched A, matched B, A only, B only):");
      for (int k : keys)
        out(" %d:(%d, %d, %d, %d)", k, nam[k], nbm[k], na[k], nb[k]);
      out("\n");
    }

    // Starting states of the matched seeds.
    FILE *fseed = open_out(opt.prefix, "seeds");
    fprintf(fseed,
            "# matched seeds: A-idx A-label B-idx B-label bitwise max|dpar|/sigma max|dcov|/(sig_i sig_j) "
            "worst-par-index\n");
    int n_seed_bitwise = 0;
    std::array<int, 6> seed_par_bins{};  // |dpar|/sigma: 0, < 1e-6, < 1e-4, < 1e-2, < 1, >= 1
    std::array<int, 6> seed_err_bins{};
    auto bin6 = [](double x) { return x == 0 ? 0 : x < 1e-6 ? 1 : x < 1e-4 ? 2 : x < 1e-2 ? 3 : x < 1 ? 4 : 5; };
    std::vector<int> seed_state_bitwise(sa_v.size(), 0);
    for (int i = 0; i < (int)sa_v.size(); ++i) {
      if (b_of_a[i] < 0)
        continue;
      const TrackState &a = sa_v[i].state(), &b = sb_v[b_of_a[i]].state();
      Cmp c;
      c.tstate(a, b);
      int worst = -1;
      double wv = -1;
      const TrackErrCCS ca = a.errCCS(a.momDir());
      for (int p = 0; p < 6; ++p) {
        const double s = std::sqrt(std::abs(double(ca(p, p))));
        const double r = std::abs(double(a.parameters[p]) - b.parameters[p]) / (s > 0 ? s : 1e-30);
        if (r > wv) {
          wv = r;
          worst = p;
        }
      }
      const bool bw = c.n.n_neq == 0 && a.charge == b.charge;
      seed_state_bitwise[i] = bw;
      n_seed_bitwise += bw;
      ++seed_par_bins[bin6(c.n.par_sig)];
      ++seed_err_bins[bin6(c.n.err_rel)];
      fprintf(fseed,
              "%d %d %d %d %d %.3g %.3g %d\n",
              i,
              sa_v[i].label(),
              b_of_a[i],
              sb_v[b_of_a[i]].label(),
              bw,
              c.n.par_sig,
              c.n.err_rel,
              worst);
    }
    fclose(fseed);
    // Per parameter: the ratio of the errors and the difference in units of A's error, over the matched seeds.
    {
      const char *pn[6] = {"x", "y", "z", "1/pT", "phi", "theta"};
      for (int p = 0; p < 6; ++p) {
        Quantiles qr, qd;
        for (int i = 0; i < (int)sa_v.size(); ++i) {
          if (b_of_a[i] < 0)
            continue;
          const TrackState &a = sa_v[i].state(), &b = sb_v[b_of_a[i]].state();
          const double sa = std::sqrt(std::abs(double(a.errCCS(a.momDir())(p, p)))),
                       sb = std::sqrt(std::abs(double(b.errCCS(b.momDir())(p, p))));
          if (sb > 0)
            qr.add(sa / sb);
          if (sa > 0)
            qd.add((double(a.parameters[p]) - double(b.parameters[p])) / sa);
        }
        out("  %-5s sigma_A/sigma_B: %s\n", pn[p], qr.str().c_str());
        out("  %-5s (A - B)/sigma_A: %s\n", pn[p], qd.str().c_str());
      }
    }
    out("matched seeds with bitwise equal starting states (parameters, errors, charge): %d of %d\n",
        n_seed_bitwise,
        n_matched);
    out("  max |d par|/sigma per seed:            0 %d, < 1e-6 %d, < 1e-4 %d, < 1e-2 %d, < 1 %d, >= 1 %d\n",
        seed_par_bins[0],
        seed_par_bins[1],
        seed_par_bins[2],
        seed_par_bins[3],
        seed_par_bins[4],
        seed_par_bins[5]);
    out("  max |d cov_ij|/(sig_i sig_j) per seed: 0 %d, < 1e-6 %d, < 1e-4 %d, < 1e-2 %d, < 1 %d, >= 1 %d\n",
        seed_err_bins[0],
        seed_err_bins[1],
        seed_err_bins[2],
        seed_err_bins[3],
        seed_err_bins[4],
        seed_err_bins[5]);

    //--------------------------------------------------------------------------
    // 3. The search, seed by seed
    //--------------------------------------------------------------------------

    out("\n## 3. The search of each matched seed\n");
    Side SA(A, true, hm), SB(B, false, hm);
    FILE *fsr = open_out(opt.prefix, "search");
    FILE *fdet = open_out(opt.prefix, "detail");
    fprintf(fsr,
            "# A-seed B-seed A-meta B-meta seed-bitwise verdict stage state-pos layer step rec field A B "
            "max|dpar|/sig max|dcov|rel ls hm hit ku bu n-float n-neq\n");
    int n_pairs = 0, n_identical = 0, n_samepath = 0, n_diverge = 0, n_nometa = 0;
    int n_identical_sb = 0, n_samepath_sb = 0, n_diverge_sb = 0;
    std::map<std::string, int> first_diff_kind, first_diff_kind_sb;
    std::map<int, int> first_diff_stage;
    std::map<std::string, int> first_float_kind;  // where the first float that is not equal is
    std::vector<int> verdict_of_a(sa_v.size(), -1);  // 0 identical, 1 same path, 2 diverge
    std::vector<Num> num_samepath;
    int n_detail = 0;
    for (int i = 0; i < (int)sa_v.size(); ++i) {
      const int j = b_of_a[i];
      if (j < 0)
        continue;
      const int ma = i < (int)SA.meta_of_seed.size() ? SA.meta_of_seed[i] : -1;
      const int mb = j < (int)SB.meta_of_seed.size() ? SB.meta_of_seed[j] : -1;
      if (ma < 0 || mb < 0) {
        ++n_nometa;
        continue;
      }
      ++n_pairs;
      Cmp c = cmp_meta(SA, ma, SB, mb);
      const bool sb = seed_state_bitwise[i];
      int v;
      if (!c.d.found && c.n.n_neq == 0) {
        v = 0;
        ++n_identical;
        n_identical_sb += sb;
      } else if (!c.d.found) {
        v = 1;
        ++n_samepath;
        n_samepath_sb += sb;
        num_samepath.push_back(c.n);
      } else {
        v = 2;
        ++n_diverge;
        n_diverge_sb += sb;
        const std::string kind = c.d.rec + "." + c.d.field;
        ++first_diff_kind[kind];
        if (sb)
          ++first_diff_kind_sb[kind];
        ++first_diff_stage[c.d.stage];
      }
      verdict_of_a[i] = v;
      if (!c.first_float.empty()) {
        // "stage pos what" -> "stage pos(0, 1, 2, 3-9, 10+) what"
        int st = -1, pos = -1;
        char what[64] = {0};
        sscanf(c.first_float.c_str(), "%d %d %63s", &st, &pos, what);
        const std::string pb = pos < 3 ? std::to_string(pos) : pos < 10 ? "3-9" : "10+";
        ++first_float_kind["stage " + std::to_string(st) + " state pos " + pb + " " + what];
      }
      fprintf(fsr,
              "%d %d %d %d %d %s %d %d %d %d %s %s %s %s %.3g %.3g %.3g %.3g %.3g %.3g %.3g %lld %lld\n",
              i,
              j,
              ma,
              mb,
              (int)sb,
              v == 0 ? "identical" : v == 1 ? "same-path" : "diverge",
              c.d.stage,
              c.d.state_pos,
              c.d.layer,
              c.d.step,
              c.d.found ? c.d.rec.c_str() : "-",
              c.d.found ? c.d.field.c_str() : "-",
              c.d.found ? c.d.va.c_str() : "-",
              c.d.found ? c.d.vb.c_str() : "-",
              c.n.par_sig,
              c.n.err_rel,
              c.n.ls_rel,
              c.n.hm_rel,
              c.n.hit_rel,
              c.n.ku_rel,
              c.n.bu_rel,
              c.n.n_float,
              c.n.n_neq);
      if (v == 2 && n_detail < opt.n_detail) {
        ++n_detail;
        fprintf(fdet, "\n######## seed pair: A seed %d (label %d, meta %d), B seed %d (label %d, meta %d)\n", i,
                sa_v[i].label(), ma, j, sb_v[j].label(), mb);
        print_tstate(fdet, "A seed", sa_v[i].state());
        print_tstate(fdet, "B seed", sb_v[j].state());
        print_detail(fdet, SA, ma, SB, mb, c);
      }
    }
    fclose(fsr);
    fclose(fdet);
    out("pairs %d (matched seeds without a meta: %d): identical %d (bitwise in every compared float), same path %d "
        "(every discrete field equal, floats not all bitwise), diverge %d\n",
        n_pairs,
        n_nometa,
        n_identical,
        n_samepath,
        n_diverge);
    out("  of which with bitwise equal seed states: identical %d, same path %d, diverge %d\n",
        n_identical_sb,
        n_samepath_sb,
        n_diverge_sb);
    out("first difference by stage (0 forward search, 1 backward fit, 2 backward search, 3 meta):");
    for (auto &[s, n] : first_diff_stage)
      out(" %d:%d", s, n);
    out("\nfirst difference by record and field (all diverging pairs; with bitwise equal seed states):\n");
    {
      std::vector<std::pair<int, std::string>> v;
      for (auto &[k, n] : first_diff_kind)
        v.emplace_back(n, k);
      std::sort(v.rbegin(), v.rend());
      for (auto &[n, k] : v)
        out("  %6d %6d  %s\n", n, first_diff_kind_sb[k], k.c_str());
    }
    out("first float not bitwise equal, by stage, state position and record.field (all pairs with one):\n");
    {
      std::vector<std::pair<int, std::string>> v;
      for (auto &[k, n] : first_float_kind)
        v.emplace_back(n, k);
      std::sort(v.rbegin(), v.rend());
      for (auto &[n, k] : v)
        out("  %6d  %s\n", n, k.c_str());
    }
    if (!num_samepath.empty()) {
      Quantiles qp, qe, qk;
      for (const Num &n : num_samepath) {
        qp.add(n.par_sig);
        qe.add(n.err_rel);
        qk.add(n.ku_rel);
      }
      out("same-path pairs, largest differences per pair: |dpar|/sigma %s\n", qp.str().c_str());
      out("                                               |dcov|/(sig sig) %s\n", qe.str().c_str());
      out("                                               Kalman chi2 rel %s\n", qk.str().c_str());
    }

    //--------------------------------------------------------------------------
    // 4. Output tracks
    //--------------------------------------------------------------------------

    out("\n## 4. Output tracks (after duplicate removal)\n");
    const TrackVec &ta_v = xa.tracks;
    const TrackVec tb_v = B.allFinalTracks();
    std::multimap<std::vector<std::uint64_t>, int> tb_by_keys;
    for (int i = 0; i < (int)tb_v.size(); ++i) {
      bool ok;
      tb_by_keys.emplace(track_keys(tb_v[i], false, hm, ok), i);
    }
    std::vector<int> tb_of_ta(ta_v.size(), -1), ta_of_tb(tb_v.size(), -1);
    for (int i = 0; i < (int)ta_v.size(); ++i) {
      bool ok;
      auto r = tb_by_keys.equal_range(track_keys(ta_v[i], true, hm, ok));
      for (auto it = r.first; it != r.second; ++it)
        if (ta_of_tb[it->second] < 0) {
          ta_of_tb[it->second] = i;
          tb_of_ta[i] = it->second;
          break;
        }
    }
    int n_tmatch = 0;
    for (int i : tb_of_ta)
      n_tmatch += i >= 0;
    out("A %zu tracks, B %zu tracks; the same hits: %d; A only %zu; B only %zu\n",
        ta_v.size(),
        tb_v.size(),
        n_tmatch,
        ta_v.size() - n_tmatch,
        tb_v.size() - n_tmatch);

    // Per seed: is there an output track of the seed on each side, and is it the same?
    {
      std::map<int, int> ta_by_label, tb_by_label;
      for (int i = 0; i < (int)ta_v.size(); ++i)
        ta_by_label[ta_v[i].label()] = i;
      for (int i = 0; i < (int)tb_v.size(); ++i)
        tb_by_label[tb_v[i].label()] = i;
      // [verdict][outcome]: outcome 0 both, same hits; 1 both, other hits; 2 A only; 3 B only; 4 neither
      int tab[3][5] = {};
      int n_unmatched_a_track = 0, n_unmatched_b_track = 0;
      for (int i = 0; i < (int)sa_v.size(); ++i) {
        const int j = b_of_a[i];
        if (j < 0 || verdict_of_a[i] < 0) {
          n_unmatched_a_track += ta_by_label.count(sa_v[i].label());
          continue;
        }
        auto ia = ta_by_label.find(sa_v[i].label());
        auto ib = tb_by_label.find(sb_v[j].label());
        int o;
        if (ia != ta_by_label.end() && ib != tb_by_label.end())
          o = tb_of_ta[ia->second] == ib->second ? 0 : 1;
        else if (ia != ta_by_label.end())
          o = 2;
        else if (ib != tb_by_label.end())
          o = 3;
        else
          o = 4;
        ++tab[verdict_of_a[i]][o];
      }
      for (int j = 0; j < (int)sb_v.size(); ++j)
        if (a_of_b[j] < 0)
          n_unmatched_b_track += tb_by_label.count(sb_v[j].label());
      out("per matched seed pair, its output track (after duplicate removal):\n");
      out("  search      both-same both-other  A-only  B-only neither\n");
      const char *vn[3] = {"identical", "same-path", "diverge"};
      for (int v = 0; v < 3; ++v)
        out("  %-10s %9d %10d %7d %7d %7d\n", vn[v], tab[v][0], tab[v][1], tab[v][2], tab[v][3], tab[v][4]);
      out("tracks of unmatched seeds: A %d, B %d\n", n_unmatched_a_track, n_unmatched_b_track);
    }

    // Every A track with the B track of the same hits (-1 none) and its number of valid hits.
    FILE *ftr = open_out(opt.prefix, "tracks");
    fprintf(ftr, "# A-track A-label B-track(same hits) n-valid-hits\n");
    for (int i = 0; i < (int)ta_v.size(); ++i) {
      bool ok;
      fprintf(ftr, "%d %d %d %zu\n", i, ta_v[i].label(), tb_of_ta[i], track_keys(ta_v[i], true, hm, ok).size());
    }
    fclose(ftr);

    //--------------------------------------------------------------------------
    // 5. Sim-track efficiency with B's truth
    //--------------------------------------------------------------------------

    out("\n## 5. Sim-track efficiency of both, with B's truth (AnRun's MTV selection)\n");
    {
      TrackVec a_seeds_b, a_tracks_b;
      int n_bad_s = 0, n_bad_t = 0;
      for (const Track &t : sa_v) {
        bool ok;
        a_seeds_b.push_back(to_b_space(t, hm, ok));
        n_bad_s += !ok;
      }
      for (const Track &t : ta_v) {
        bool ok;
        a_tracks_b.push_back(to_b_space(t, hm, ok));
        n_bad_t += !ok;
      }
      SimEff eb = sim_eff(B, sb_v, tb_v);
      SimEff ea = sim_eff(B, a_seeds_b, a_tracks_b);
      out("B (its own seeds and tracks): selected %d, seeded %d (%.1f %%), found %d (%.1f %%)\n",
          eb.n_sel,
          eb.n_seeded,
          100.0 * eb.n_seeded / std::max(1, eb.n_sel),
          eb.n_found,
          100.0 * eb.n_found / std::max(1, eb.n_sel));
      out("A (its seeds and tracks mapped into B's hits; hits without a B hit: seeds %d, tracks %d): selected %d, "
          "seeded %d (%.1f %%), found %d (%.1f %%)\n",
          n_bad_s,
          n_bad_t,
          ea.n_sel,
          ea.n_seeded,
          100.0 * ea.n_seeded / std::max(1, ea.n_sel),
          ea.n_found,
          100.0 * ea.n_found / std::max(1, ea.n_sel));
      int n_ff = 0, n_fa = 0, n_fb = 0, n_ss = 0, n_sa = 0, n_sbo = 0;
      FILE *fe = open_out(opt.prefix, "simeff");
      fprintf(fe, "# selected B sim tracks found or seeded by one side only: sim pt eta seeded-A seeded-B found-A found-B\n");
      for (int s = 0; s < (int)eb.sel.size(); ++s) {
        if (!eb.sel[s])
          continue;
        const bool fa = ea.found[s] > 0, fb = eb.found[s] > 0, sa = ea.seeded[s] > 0, sbb = eb.seeded[s] > 0;
        n_ff += fa && fb;
        n_fa += fa && !fb;
        n_fb += fb && !fa;
        n_ss += sa && sbb;
        n_sa += sa && !sbb;
        n_sbo += sbb && !sa;
        if (fa != fb || sa != sbb)
          fprintf(fe, "%d %.3f %.3f %d %d %d %d\n", s, B.simTracks_[s].pT(), B.simTracks_[s].momEta(), ea.seeded[s],
                  eb.seeded[s], ea.found[s], eb.found[s]);
      }
      fclose(fe);
      out("selected sim tracks: seeded by both %d, A only %d, B only %d; found by both %d, A only %d, B only %d\n",
          n_ss,
          n_sa,
          n_sbo,
          n_ff,
          n_fa,
          n_fb);
    }

    fclose(fs);
  }

}  // namespace mkfit
