#ifndef RecoTracker_MkFitCore_standalone_Event_h
#define RecoTracker_MkFitCore_standalone_Event_h

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/Track.h"
#include "RecoTracker/MkFitCore/interface/BeamSpot.h"
#include "RecoTracker/MkFitCore/standalone/ConfigStandalone.h"
#include "RecoTracker/MkFitCore/standalone/TrackExtra.h"

#ifdef MKFIT_TRACE
#include "RecoTracker/MkFitCore/interface/Trace.h"
#include "RecoTracker/MkFitCore/standalone/DataFormats/RntStructs.h"
#endif

#include <mutex>

namespace mkfit {

  class EventOfCombCandidates;

  //==============================================================================
  // SimHitState
  //==============================================================================

  // Truth state at a SIM HIT: position and momentum, and nothing else.
  //
  // Indexed by mcHitID, i.e. parallel to Event::simHitsInfo_ -- the same
  // convention the legacy Event::simTrackStates_ uses.
  //
  // Deliberately NOT a TrackState, which is 112 B:
  //  - no covariance. A Geant truth state has none, and the sim TRACK's own
  //    covariance is a documented placeholder (err(i,i) = value^2, a 100 %
  //    relative error, singular at the origin). Writing it would be 84 bytes of
  //    zeros per sim hit.
  //  - no charge. It is a per-TRACK property, reachable from the same index as
  //      simTracks_[ simHitsInfo_[mcHitID].mcTrackID() ].charge()
  //
  // That is 24 B against 112, which is what makes the section affordable: the
  // April PU sample carries 383k-471k sim hits per event, so the full TrackState
  // form would be 49 MB/event and more than double the file, against 10.5
  // MB/event (+30 %) for this.
  //
  // INVALID IS ZERO MOMENTUM. There is no separate valid flag -- a real sim hit
  // never has |p| = 0, so `mom` all-zero means "no truth state for this hit",
  // which is the case for a rec hit whose sim link was not established. Test it
  // with is_valid() rather than by reading mcTrackID, because the two are not
  // equivalent: bestTkIdx() can clear the track link while the sim hit itself is
  // perfectly well defined (see bestTkIdx() in WriteMemoryFile.cc).
  struct SimHitState {
    SVector3 pos;
    SVector3 mom;

    SimHitState() : pos(0.f, 0.f, 0.f), mom(0.f, 0.f, 0.f) {}
    SimHitState(const SVector3 &p, const SVector3 &m) : pos(p), mom(m) {}
    SimHitState(float x, float y, float z, float px, float py, float pz)
        : pos(x, y, z), mom(px, py, pz) {}

    bool is_valid() const { return mom[0] != 0.f || mom[1] != 0.f || mom[2] != 0.f; }

    float x() const { return pos[0]; }
    float y() const { return pos[1]; }
    float z() const { return pos[2]; }
    float px() const { return mom[0]; }
    float py() const { return mom[1]; }
    float pz() const { return mom[2]; }

    float r() const { return std::hypot(pos[0], pos[1]); }
    float pT() const { return std::hypot(mom[0], mom[1]); }
    float p() const { return std::sqrt(mom[0] * mom[0] + mom[1] * mom[1] + mom[2] * mom[2]); }
    float momPhi() const { return std::atan2(mom[1], mom[0]); }
    float momEta() const {
      const float pt = pT();
      return std::log((p() + mom[2]) / (pt > 0.f ? pt : 1e-9f));
    }
  };

  typedef std::vector<SimHitState> SHSVec;

  //==============================================================================
  // IterationRecord
  //==============================================================================

  // One iteration's run in the shell (Shell::ProcessEvent()): the seeds given to mkFit, after cleaning and selection,
  // and the tracks at each stage with one slot per seed, indexed by CombCandidate::seed_origin_index(). A slot of a
  // seed removed before the stage holds a default Track (nTotalHits() == 0). The stage slots keep the missing hits;
  // Shell::ProcessEvent() exports finalTracks without them. A vector or mask is empty when its stage or step did not
  // run. Shell::RunLSTintoPix() fills only the seeds and the final tracks.
  struct IterationRecord {
    // Mask values. Filters: the index of the candidate that passed (0 the best, k > 0 promoted), or -1, removed.
    // Gate: 1 kept the backward search's candidate, 0 restored the candidate from before the search. Duplicates:
    // 1 marked duplicate and removed, 0 kept. kNotReached: the seed had no candidate at that step.
    static constexpr signed char kNotReached = -2;

    int iteration_index = -1;  // index of the iteration's IterationConfig in Config::ItrInfo
    int track_algorithm = -1;
    TrackVec seeds;

    TrackVec fwdTracks;    // after the forward search, before the pre-fit filter
    TrackVec bkFitTracks;  // after the backward fit, before the backward search or the post-fit filter
    TrackVec bkTracks;     // after the backward search, before the gate and the post-fit filter
    std::vector<TrackState> pcaStates;  // at the point of closest approach, for the post-fit filter's survivors

    std::vector<signed char> preFilterMask, gateMask, postFilterMask, dupMask;

    TrackVec finalTracks;           // the output, after the duplicate cleaner
    std::vector<int> finalSeedIdx;  // each final track's seed, parallel to finalTracks

    // The stage vector of the last stage that ran (bkTracks, bkFitTracks or fwdTracks); empty if none did.
    const TrackVec &lastStageTracks() const {
      return !bkTracks.empty() ? bkTracks : !bkFitTracks.empty() ? bkFitTracks : fwdTracks;
    }
    // For each seed, the index of its final track, -1 if it has none.
    std::vector<int> finalIdxBySeed() const {
      std::vector<int> idx(seeds.size(), -1);
      for (int i = 0; i < (int)finalSeedIdx.size(); ++i)
        idx[finalSeedIdx[i]] = i;
      return idx;
    }
  };

  struct DataFile;

  // With MKFIT_TRACE the Event is the trace store of its event: the records and
  // the calls the hooks make are in TraceStore (CmsJuice/Trace/interface/TraceStore.h), and the
  // Event answers the store's questions about the event number, seed labels and
  // sim truth (the tr_* overrides below).
  class Event
#ifdef MKFIT_TRACE
      : public TraceStore
#endif
  {
  public:
    explicit Event(int evtID, int nLayers);

    void reset(int evtID);

    int evtID() const { return evtID_; }
    void resetLayerHitMap(bool resetSimHits);

    void write_out(DataFile &data_file);
    void read_in(DataFile &data_file, FILE *in_fp = 0);
    int write_tracks(FILE *fp, const TrackVec &tracks);
    // format_version: of the data file; before 10 the tracks have CCS errors, converted to curvilinear here.
    int read_tracks(FILE *fp, TrackVec &tracks, bool skip_reading, int format_version);

    void setInputFromCMSSW(std::vector<HitVec> hits, TrackVec seeds);

    int use_seeds_from_cmsswtracks();  //special mode --> use only seeds which generated cmssw reco track
    int clean_cms_seedtracks(
        TrackVec *seed_ptr = nullptr);    //operates on seedTracks_; returns the number of cleaned seeds
    int clean_cms_seedtracks_badlabel();  //operates on seedTracks_, removes those with label == -1;
    void relabel_bad_seedtracks();


    void fill_hitmask_bool_vectors(int track_algo, std::vector<std::vector<bool>> &layer_masks);
    void fill_hitmask_bool_vectors(std::vector<int> &track_algo_vec, std::vector<std::vector<bool>> &layer_masks);

    // For seed access in deep data dumpers.
    struct SimInfoFromHits {
      int label = -1, n_hits = 0, n_valid = 0, n_match = 0;
      int n_pix = 0, n_pix_match = 0;
      int n_strip = 0, n_strip_match = 0;
      float good_frac() const { return (float)n_match / n_valid; }
      int n_invalid() const { return n_hits - n_valid; }
      int n_pix_bad() const { return n_pix - n_pix_match; }
      int n_strip_bad() const { return n_strip - n_strip_match; }
      bool is_set() const { return label >= 0; }
    };
    SimInfoFromHits simInfoForTrack(const Track &s) const;
    SimInfoFromHits simInfoForTrack(Track &s, bool relabel);

    int countSimHitsInLayer(int label, int layer) const;

    int countPixelHits(const Track &track, bool inner_only) const;
    int countInnerPixelHits(const Track &track) const { return countPixelHits(track, true); }
    int countAllPixelHits(const Track &track) const { return countPixelHits(track, false); }

    int countPixelLayers(const Track &track, bool inner_only) const;
    int countInnerPixelLayers(const Track &track) const { return countPixelLayers(track, true); }
    int countAllPixelLayers(const Track &track) const { return countPixelLayers(track, false); }

    int firstInnerPixelLayer(const Track &track, int offset = 0) const;
    int lastInnerPixelLayer(const Track &track, int offset = 0) const;
    std::vector<int> getInnerPixelLayers(const Track &track) const;

    int countStripHits(const Track &track, bool outer_only) const;
    int countOuterStripHits(const Track &track) const { return countStripHits(track, true); }
    int countAllStripHits(const Track &track) const { return countStripHits(track, false); }

    int countStripLayers(const Track &track, bool outer_only) const;
    int countOuterStripLayers(const Track &track) const { return countStripLayers(track, true); }
    int countAllStripLayers(const Track &track) const { return countStripLayers(track, false); }

    int firstInnerStripLayer(const Track &track) const;

    void setCurrentSeedTracks(const TrackVec &seeds);
    void resetCurrentSeedTracks();
    const Track &currentSeed(int i) const { return (*currentSeedTracks_)[i]; }
    SimInfoFromHits simInfoForCurrentSeed(int i) const { return currentSeedSimFromHits_[i]; }
    const TrackVec& currentSeedTracks() const { return *currentSeedTracks_; }

    void relabelSeedTracksSequentially();
    void filterOutMislabeledHitsInSimTracks();

    void print_tracks(const TrackVec &tracks, bool print_hits) const;

    size_t memUsage() const;
    void printMemUsage() const;

  private:
    int evtID_;

  public:
    BeamSpot beamSpot_;  // XXXX Read/Write of BeamSpot + file-version bump or extra-section to be added.
    std::vector<HitVec> layerHits_;
    std::vector<std::vector<uint64_t>> layerHitMasks_;  //aligned with layerHits_
    MCHitInfoVec simHitsInfo_;

    // Filled by the buildtestMPlex drivers; the shell keeps its tracks in iterations_. candidateTracks_: the tracks as
    // exported, before the duplicate cleaner. fitTracks_: the final tracks, after the backward fit and the duplicate
    // cleaner where they run; the drivers fill it only with --backward-fit.
    TrackVec simTracks_, seedTracks_, candidateTracks_, fitTracks_;
    TrackVec cmsswTracks_;

    // The shell's iteration records, in the order the iterations ran. begin_iteration() starts one with the seeds
    // given to mkFit and makes them the current seeds; the trace stamps each candidate with the record's index, which
    // begin_iteration() hands to the TraceStore.
    // The record stays valid until the next begin_iteration().
    std::vector<IterationRecord> iterations_;
    IterationRecord &begin_iteration(int iteration_index, int track_algorithm, const TrackVec &seeds);
    int currentIteration() const { return currentIteration_; }
    // All records' seeds and final tracks, each concatenated in record order.
    TrackVec allSeeds() const;
    TrackVec allFinalTracks() const;

    // Where each candidate track's seed is: the seeds each iteration gave to mkFit (after cleaning and merging, as
    // imported), and for each track in candidateTracks_ its iteration and seed_origin_index() there. Filled at each
    // export, before the duplicate cleaner, by the drivers; quality-val reads it when there are no iteration records.
    struct CandSeedLink {
      int iteration;  // index into importedSeeds_
      int seed_idx;   // seed_origin_index() in that iteration's imported seeds
    };
    std::vector<TrackVec> importedSeeds_;
    std::vector<CandSeedLink> candSeedLinks_;  // parallel to candidateTracks_
    void resetCandSeedLinks();
    // Records one export: the iteration's imported seeds, and a link for each track just appended to
    // candidateTracks_, one per non-empty comb candidate, in order.
    void recordCandSeedLinks(const TrackVec &imported, const EventOfCombCandidates &eoccs);
    const Track &importedSeedOfCand(int icand) const;

    TSVec simTrackStates_;
    // Truth state per SIM HIT, indexed by mcHitID (parallel to simHitsInfo_).
    // Optional on both sides: written only with --write-sim-hit-states, and read
    // only with --read-sim-hit-states (otherwise the section is seeked past, so
    // it costs nothing but disk). See SimHitState in TrackState.h for why it is
    // not a TrackState.
    SHSVec simHitStates_;

    const TrackVec *currentSeedTracks_ = nullptr;
    mutable std::vector<SimInfoFromHits> currentSeedSimFromHits_;
    int currentIteration_ = -1;  // index into iterations_, -1 without records

  #ifdef MKFIT_TRACE
    // The trace records and the calls that fill them are in TraceStore. Not
    // thread safe within event, multiple Events ok.

    // TraceStore's record-time information, from this Event's current seeds and
    // sim hits: tr_mc_match() tells whether a hit was made by the seed's sim
    // track, tr_mc_track_id() gives a sim hit's track, -2 for an id out of range.
    //
    // With tr_truth_masked, tr_event_id(), tr_seed_label(), tr_mc_match() and
    // tr_mc_track_id() answer as a plain TraceStore does, as in cmsRun;
    // apply_trace_truth(*this, *this) afterwards, unmasked, gives the records
    // their truth (Shell::SetTraceTruthMode()). tr_mc_hit_id() is not a hook's
    // question and is never masked.
    bool tr_truth_masked = false;
    int tr_event_id() const override { return tr_truth_masked ? TraceStore::tr_event_id() : evtID_; }
    int tr_seed_label(int seed_idx) const override {
      return tr_truth_masked ? TraceStore::tr_seed_label(seed_idx) : currentSeed(seed_idx).label();
    }
    bool tr_mc_match(int seed_idx, int mc_hit_id) const override {
      if (tr_truth_masked)
        return TraceStore::tr_mc_match(seed_idx, mc_hit_id);
      return simInfoForCurrentSeed(seed_idx).label == simHitsInfo_[mc_hit_id].mcTrackID();
    }
    int tr_mc_track_id(int mc_hit_id) const override {
      if (tr_truth_masked)
        return TraceStore::tr_mc_track_id(mc_hit_id);
      if (mc_hit_id >= 0 && mc_hit_id < (int)simHitsInfo_.size())
        return simHitsInfo_[mc_hit_id].mcTrackID();
      return -2;
    }
    int tr_mc_hit_id(int layer, int hit_idx) const override {
      if (layer >= 0 && layer < (int)layerHits_.size() && hit_idx >= 0 && hit_idx < (int)layerHits_[layer].size())
        return layerHits_[layer][hit_idx].mcHitID();
      return -1;
    }

    // The seeds of all iteration records, concatenated in record order by build_trace_maps_etc(), for the RDF
    // columns; trSeedIdxByMeta_ gives each meta's seed in it. No link to a seed's index in seedTracks_.
    mutable TrackVec trSeeds_;

    mutable SeedVecInsp seedVecInsp_; // describe mixture of input seeds for HLT setup

    // Aggregators, maps
    // build_trace_maps(): the index maps below, from the records alone; changes no
    // record. A trace loaded from a file without truth gets these and the seed
    // maps (EventFile/EventFile.h).
    // build_trace_maps_etc(): build_trace_maps(), then TrCandState::search_id,
    // trSeeds_, trSeedIdxByMeta_, trMetaBySeed_, the per-meta sim info and
    // TrCandMeta::sim, from the iteration records and this Event's sim
    // information.
    void build_trace_maps();
    void build_trace_maps_etc();

    std::vector<int> trRootCands_;
    std::unordered_map<int, std::vector<int>> trChildrenByState_;
    std::unordered_map<int, std::vector<int>> trHitMatchesByState_;
    std::unordered_map<int, std::vector<int>> trKalmanUpdatesByState_;
    std::unordered_map<int, std::vector<int>> trBkFitUpdatesByState_;

    // By meta: the truth of its seed and of its track, and the index of its seed in trSeeds_ (-1 without a record).
    // The track is the seed's final track, else, if the post-fit filter kept the seed, its last stage slot.
    std::vector<SimInfoFromHits> trSIFHforSeedByMeta_;
    std::vector<SimInfoFromHits> trSIFHforCandByMeta_;
    std::vector<int> trSeedIdxByMeta_;
    // By record and seed: the seed's meta, -1 if none.
    std::vector<std::vector<int>> trMetaBySeed_;
  #endif

    static std::mutex printmutex;
  };

  typedef std::vector<Event> EventVec;

  struct DataFileHeader {
    int f_magic = 0xBEEF;
    // Format versions: v10 curvilinear track errors (TrackState holds an SMatrixSym55); v9 added f_geom_version;
    // v8 added ES_SimHitStates. DataFile::openRead() accepts v7 to v10; the CCS errors of v7 to v9 are converted.
    int f_format_version = 10;
    int f_sizeof_track = sizeof(Track);
    int f_sizeof_hit = sizeof(Hit);
    int f_sizeof_hot = sizeof(HitOnTrack);
    int f_n_layers = -1;
    int f_n_events = -1;

    int f_extra_sections = 0;

    // The fields above are the v7/v8 header. Later fields go below; openRead() reads size_of_version() bytes.

    // The stamp of the geometry the sample was written against (writeMemoryFile); empty in v7/v8 files.
    static constexpr int s_geom_version_size = 64;
    char f_geom_version[s_geom_version_size] = {0};

    DataFileHeader() = default;

    // Size of the v7/v8 header: the 8 ints above.
    static constexpr size_t s_v8_size = 8 * sizeof(int);

    // Header size on file for format version v; magic and version come first so that it is known before the rest
    // is read. sizeof(DataFileHeader) is the size of the current version only.
    static constexpr size_t size_of_version(int v) {
      return v >= 9 ? s_v8_size + s_geom_version_size : s_v8_size;
    }
  };

  struct DataFile {
    enum ExtraSection {
      ES_SimTrackStates = 0x1,
      ES_Seeds = 0x2,
      ES_CmsswTracks = 0x4,
      ES_HitIterMasks = 0x8,
      ES_BeamSpot = 0x10,
      ES_SimHitStates = 0x20
    };

    FILE *f_fp = 0;
    // Byte offset of the first event, i.e. the header size AS IT IS ON THIS FILE.
    // Not sizeof(DataFileHeader): that grows with every format version, and a v7
    // or v8 file has a shorter header, so positioning off sizeof() would seek
    // past the first event's size word and read nothing at all.
    long f_data_start = sizeof(DataFileHeader);
    long f_pos = sizeof(DataFileHeader);

    DataFileHeader f_header;

    std::mutex f_next_ev_mutex;

    // ----------------------------------------------------------------

    bool hasSimTrackStates() const { return f_header.f_extra_sections & ES_SimTrackStates; }
    bool hasSeeds() const { return f_header.f_extra_sections & ES_Seeds; }
    bool hasCmsswTracks() const { return f_header.f_extra_sections & ES_CmsswTracks; }
    bool hasHitIterMasks() const { return f_header.f_extra_sections & ES_HitIterMasks; }
    bool hasBeamSpot() const { return f_header.f_extra_sections & ES_BeamSpot; }
    bool hasSimHitStates() const { return f_header.f_extra_sections & ES_SimHitStates; }
    const char* geomVersion() const { return f_header.f_geom_version; }

    int openRead(const std::string &fname, int expected_n_layers,
                 const std::string &expected_geom_version = "");
    void openWrite(const std::string &fname, int n_layers, int n_ev, int extra_sections = 0,
                   const std::string &geom_version = "");

    void rewind();

    int advancePosToNextEvent(FILE *fp);

    void skipNEvents(int n_to_skip);

    void close();
    void CloseWrite(int n_written);  //override nevents in the header and close
  };

  void print(std::string pfx, int itrack, const Track &trk, const Event &ev);

  void print(std::string pfx, int itrack, const Track &trk, int hit_begin, int hit_end, const Event &ev);

  void print(std::string pfx, const TrackVec &tvec, const Event &ev);

  void print(std::string pfx, const Event::SimInfoFromHits &si);

#ifdef MKFIT_TRACE
  std::string format(const ::EVec3 &v, int width=8, int prec=3, char feg=' ');
  void print(std::string prefix, const ::EBiVec3 &s, std::string postfix="\n");
  void print(std::string pfx, const TrCandMeta &cm, const Event *ev);
  void print(std::string pfx, const TrCandStage &cs);
  void print(std::string pfx, const TrCandState &cs);
  void print(std::string pfx, const TrLayerSearch &ls);
  void print(std::string pfx, const TrHitMatch &hm);
  void print(std::string pfx, const TrKalmanUpdate &ku);
#endif

}  // end namespace mkfit
#endif
