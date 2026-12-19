#ifndef CmsJuice_Trace_TraceStore_h
#define CmsJuice_Trace_TraceStore_h

//==============================================================================
// The trace of MkFinderV2p2 (MKFIT_TRACE): the store the hooks write the
// records (TraceRecords.h) into, the truth questions, and apply_trace_truth().
//
// MkFitCore reaches this header through RecoTracker/MkFitCore/interface/
// Trace.h, which also declares the trace sink, and includes that only under
// MKFIT_TRACE. The standalone's ROOT data formats (mkFit-external,
// standalone/DataFormats/RntStructs.h) include TraceRecords.h in every ROOT
// build.
//==============================================================================

#include "CmsJuice/Trace/interface/TraceRecords.h"

#include <cassert>
#include <utility>
#include <vector>

namespace mkfit {

  //==============================================================================
  // TraceTruthSource -- what the hooks need beyond the records: the event
  // number, the seeds' labels and the sim truth of seeds and hits. The four
  // tr_* calls the hooks make are here; tr_mc_hit_id() is not asked by any hook
  // (they read the hit's mcHitID themselves) and serves apply_trace_truth(). The
  // defaults answer "unknown".
  //==============================================================================

  class TraceTruthSource {
  public:
    virtual ~TraceTruthSource() = default;

    // The event number written into TrCandMeta::event.
    virtual int tr_event_id() const { return -1; }
    // The label of seed seed_idx of the current search, for TrCandMeta::global_seed.
    virtual int tr_seed_label(int seed_idx) const { return -1; }
    // Whether the hit with sim index mc_hit_id was made by the sim track of seed
    // seed_idx, for TrHitMatch::mc_match.
    virtual bool tr_mc_match(int seed_idx, int mc_hit_id) const { return false; }
    // The sim track that made the hit with sim index mc_hit_id, -2 when not
    // resolved, for TrBkFitUpdate::mc_track_id.
    virtual int tr_mc_track_id(int mc_hit_id) const { return -2; }
    // The sim index (Hit::mcHitID()) of hit hit_idx of layer layer, the index
    // the records keep (TrHitMatch::hit, TrBkFitUpdate::hit); -1 when not known.
    virtual int tr_mc_hit_id(int layer, int hit_idx) const { return -1; }
  };

  //==============================================================================
  // TraceStore -- the seven record vectors of one event and the calls the hooks
  // make to append and reach records. Each append sets the record's id to its
  // index. Not thread safe within an event: one store per event in flight. The
  // vectors are mutable and the calls const, so that a hook holding a const
  // pointer can append.
  //
  // The standalone Event derives from TraceStore. The hooks ask the store the
  // questions of TraceTruthSource. A plain TraceStore answers "unknown", and the
  // standalone Event answers from its own sim information.
  //==============================================================================

  class TraceStore : public TraceTruthSource {
  public:
    TraceStore() = default;
    TraceStore(const TraceStore &) = default;
    TraceStore(TraceStore &&) = default;
    TraceStore &operator=(const TraceStore &) = default;
    TraceStore &operator=(TraceStore &&) = default;
    ~TraceStore() override = default;

    // ---- The records.

    mutable std::vector<TrCandMeta> trCandMetas_;
    mutable std::vector<TrCandStage> trCandStages_;
    mutable std::vector<TrCandState> trCandStates_;
    mutable std::vector<TrLayerSearch> trLayerSearches_;
    mutable std::vector<TrHitMatch> trHitMatches_;
    mutable std::vector<TrKalmanUpdate> trKalmanUpdates_;
    mutable std::vector<TrBkFitUpdate> trBkFitUpdates_;
    // The event's search counters (one struct, not a record vector).
    mutable TrCompPerf trCompPerf_;
    // The iteration being traced: trace_new_cand_meta() stamps it into TrCandMeta::iteration, and
    // trace_new_cand_stage_and_state() copies the meta's into TrCandStage::iteration_idx. -1 until a driver sets it;
    // clear_trace() resets it.
    int trCurrentIteration_ = -1;

    void clear_trace() {
      trCandMetas_.clear();
      trCandStages_.clear();
      trCandStates_.clear();
      trLayerSearches_.clear();
      trHitMatches_.clear();
      trKalmanUpdates_.clear();
      trBkFitUpdates_.clear();
      trCompPerf_ = {};
      trCurrentIteration_ = -1;
    }

    void set_trace_iteration(int iteration) { trCurrentIteration_ = iteration; }
    int tr_current_iteration() const { return trCurrentIteration_; }

    TrCompPerf &tr_comp_perf() const { return trCompPerf_; }

    TrCandMeta &tr_candmeta(int i) const { return trCandMetas_[i]; }
    TrCandStage &tr_candstage(int i) const { return trCandStages_[i]; }
    TrCandState &tr_candstate(int i) const { return trCandStates_[i]; }
    TrLayerSearch &tr_layersearch(int i) const { return trLayerSearches_[i]; }
    TrHitMatch &tr_hitmatch(int i) const { return trHitMatches_[i]; }
    TrKalmanUpdate &tr_kalmanupdate(int i) const { return trKalmanUpdates_[i]; }
    TrBkFitUpdate &tr_bkfitupdate(int i) const { return trBkFitUpdates_[i]; }

    TrCandMeta &trace_candmeta(TrCandMeta &&cm) const {
      int s = trCandMetas_.size();
      auto &t = trCandMetas_.emplace_back(cm);
      t.id = s;
      return t;
    }
    TrCandStage &trace_candstage(TrCandStage &&cs) const {
      int s = trCandStages_.size();
      auto &t = trCandStages_.emplace_back(cs);
      t.id = s;
      return t;
    }
    TrCandState &trace_candstate(TrCandState &&cs) const {
      int s = trCandStates_.size();
      auto &t = trCandStates_.emplace_back(cs);
      t.id = s;
      return t;
    }
    TrLayerSearch &trace_layersearch(TrLayerSearch &&ls) const {
      int s = trLayerSearches_.size();
      auto &t = trLayerSearches_.emplace_back(ls);
      t.id = s;
      return t;
    }
    TrHitMatch &trace_hitmatch(TrHitMatch &&hm) const {
      int s = trHitMatches_.size();
      auto &t = trHitMatches_.emplace_back(hm);
      t.id = s;
      return t;
    }
    TrKalmanUpdate &trace_kalmanupdate(TrKalmanUpdate &&ku) const {
      int s = trKalmanUpdates_.size();
      auto &t = trKalmanUpdates_.emplace_back(ku);
      t.id = s;
      return t;
    }
    TrBkFitUpdate &trace_bkfitupdate(TrBkFitUpdate &&bu) const {
      int s = trBkFitUpdates_.size();
      auto &t = trBkFitUpdates_.emplace_back(bu);
      t.id = s;
      return t;
    }

    int trace_new_cand_meta(int event, int seed_index) const {
      auto &cm = trace_candmeta({-1, event, seed_index});
      cm.iteration = trCurrentIteration_;
      return cm.id;
    }
    // always do stage and initial state together
    // int trace_new_cand_stage(int meta_id, int parent_stage_id, int stage) {
    //   auto &cstg = trace_candstage({ -1, meta_id, parent_stage_id, stage });
    //   return cstg.id;
    // }
    std::pair<int, int> trace_new_cand_stage_and_state(
        int meta_id, int parent_stage_id, int stage, int layer, const EBiVec3 &kine, const TrackState &state) const {
      assert(stage >= 0 && stage <= 2 && "stage expected to be between 0 and 2");
      auto &cstage = trace_candstage({-1, meta_id, parent_stage_id, stage});
      cstage.iteration_idx = trCandMetas_[meta_id].iteration;
      auto &cstate = trace_candstate({-1, -1, meta_id, cstage.id, layer, 0, kine, state});
      cstage.root_state_id = cstate.id;
      return {cstage.id, cstate.id};
    }
    int trace_new_cand_state(int parent_state_id, int layer, const EBiVec3 &kine, const TrackState &state) const {
      auto &pcs = trCandStates_[parent_state_id];
      pcs.has_children = true;
      auto &cs = trace_candstate({-1, parent_state_id, pcs.meta_id, pcs.stage_id, layer, pcs.step + 1, kine, state});
      return cs.id;
    }
    int trace_new_kalman_update(int hit_match_id, int state_id_in, float chi2, float chi2_trk) const {
      auto &ku = trace_kalmanupdate({-1, hit_match_id, state_id_in, -1, chi2, chi2_trk});
      return ku.id;
    }
  };

  //==============================================================================
  // apply_trace_truth -- sets the record fields the hooks fill from the store's
  // TraceTruthSource answers, from truth instead, through the same four calls
  // and from each record's own content:
  //   TrCandMeta::event        = tr_event_id(), every meta;
  //   TrCandMeta::global_seed  = tr_seed_label(meta.seed), every meta with
  //                              cand >= 0: the export hook asks for the label
  //                              exactly when it sets cand
  //                              (MkBuilder::export_best_comb_cands()); the other
  //                              metas keep theirs;
  //   TrHitMatch::mc_match     = tr_mc_match(seed, tr_mc_hit_id(layer, hit)), with
  //                              seed the meta's seed of the match's state;
  //   TrBkFitUpdate::mc_track_id = tr_mc_track_id(tr_mc_hit_id(layer, hit)).
  // A trace recorded through a store without truth and then given the same
  // truth here equals the trace recorded with that truth. This holds as long as
  // the export hook is the last writer of global_seed for an exported meta (no
  // backward fit traced after the export in the same event).
  //==============================================================================

  inline void apply_trace_truth(TraceStore &s, const TraceTruthSource &t) {
    const int event = t.tr_event_id();
    for (TrCandMeta &m : s.trCandMetas_) {
      m.event = event;
      if (m.cand >= 0)
        m.global_seed = t.tr_seed_label(m.seed);
    }
    for (TrHitMatch &h : s.trHitMatches_) {
      const int seed = s.trCandMetas_[s.trCandStates_[h.state_id].meta_id].seed;
      h.mc_match = t.tr_mc_match(seed, t.tr_mc_hit_id(h.layer, h.hit));
    }
    for (TrBkFitUpdate &u : s.trBkFitUpdates_)
      u.mc_track_id = t.tr_mc_track_id(t.tr_mc_hit_id(u.layer, u.hit));
  }

}  // namespace mkfit

#endif
