#ifndef RecoTracker_MkFitCore_standalone_RdfTrace_TraceFile_h
#define RecoTracker_MkFitCore_standalone_RdfTrace_TraceFile_h

// Trace files: the v2p2 trace of several events in one ROOT file, in the layout
// of CmsJuice's MkFit package (JuiceWriter, written by the cmsRun service
// MkFitJuiceWriter):
//
// - one RNTuple per record type, named as the record (TrCandMeta, TrCandStage,
//   TrCandState, TrLayerSearch, TrHitMatch, TrKalmanUpdate, TrBkFitUpdate), one
//   entry per record in store order. Fields: run, lumi, event, module, pass, and
//   the record itself as the class field "rec".
// - the RNTuple "Events", one entry per traced event: the same five key fields,
//   n_seeds_in, n_seeds, n_tracks, n_TrCandMeta ... n_TrBkFitUpdate (the record
//   counts) and out_labels.
//
// - the RNTuples Seeds and Tracks, one entry per seed after mkFit's cleaning
//   (TrCandMeta::seed indexes them) and per output track: the five key fields,
//   idx, label, state, chi2, score, status (Track::Status as 32 bits), n_found,
//   hit_lyr and hit_idx.
// - the truth, when the writing job had it (cmsRun: the module MkFitJuiceTruthTP),
//   keyed like the records, with passes of its own: TruthHits (one entry per
//   layer: layer, n_hits, hit, sim: the hits that have a sim track and that
//   track), SimTracks (the fields of Seeds; a sim track's label is its index)
//   and TruthSeeds (one entry per input seed: seed, sim, sim_frac, best_sim,
//   best_frac). CmsJuice's MkFit/interface/JuiceWriter.h says
//   how cmsRun makes them. These are the truth source "tp".
// - the truth of other sources (since 2026-11-26; cmsRun: MkFitJuiceTruthNtuple
//   writes "ntuple"): TruthHits_<source> and SimTracks_<source> with the
//   fields of TruthHits and SimTracks, TruthSeeds_<source> with those of
//   TruthSeeds and the input seed's hits (hit_lyr, hit_idx), and
//   SimHitStates_<source> (one entry per layer: layer, n_hits, and per hit with
//   a sim hit chosen by the source hit, sh_idx, x, y, z, px, py, pz, ts_q,
//   ts_par, linked). trace_file_load_extras() reads one source, chosen by name;
//   trace_file_truth_sources() lists those of a file.
// - mkFit's inputs, when the writing job had them (cmsRun: the module
//   MkFitJuiceInputs), keyed like the records, with passes of their own: Hits
//   (one entry per layer: layer, n_hits, and per hit idx, x, y, z, err,
//   detid, det_in_layer, charge_pcm, span_rows, span_cols, and in files since
//   2026-12-15 charge_raw, the packed 8-bit charge slot that charge_pcm
//   decodes: for a pixel hit its cluster charge per cm of sensor thickness in
//   units of Hit::kPixelChargeUnit), Inputs (one entry
//   per event: the beam spot bs_*, n_hits_pixel, n_hits_outer, the dead bins
//   n_phi_bins, dead_layer, dead_q_bin, dead_phi_bin, and geom_md5,
//   geom_version) and Geometry (one entry per distinct geometry: md5, version,
//   bin, the bytes of TrackerInfo::write_bin_file()).
// - the origin of each hit's charge, when the writing job had it (cmsRun: the
//   module MkFitJuiceHitOrigin), keyed like the records, with passes of its
//   own: TruthHitOrigin (one entry per layer: layer, n_hits, and per hit with
//   simulated charge hit, sim, f_own, f_sec, f_pu, f_unm, cls, sec_pdg,
//   sec_proc, and in files since 2026-11-24 the pileup's part f_pu_own,
//   f_pu_sec, f_pu_unm, cls_all, sim_all, sec_pdg_all, sec_proc_all). CMSSW's
//   JuiceWriter.h says what they mean.
//
// TraceFileWriter writes this layout from the standalone. trace_file_events()
// and trace_file_load() read such a file back into TraceStores (in the
// standalone: Events, which AnRun analyses); trace_file_load_extras() reads
// the tracks and the truth, and trace_file_set_event() gives them to a loaded
// Event. The layout is CMSSW's: a change there must be made here too. A file
// without the tracks, the truth or the input RNTuples (written before they
// existed) still loads; its events have none of them.
//
// A file holds the records exactly as the hooks left them. A trace from cmsRun
// has no truth in its records (TrHitMatch::mc_match false, TrCandMeta::sim -1,
// TrBkFitUpdate::mc_track_id -2, TrCandMeta::event -1) and no
// TrCandState::search_id (the standalone sets it in
// Event::build_trace_maps_etc(), after the event). trace_file_set_event()
// gives the records their truth from the truth tables (apply_trace_truth() of
// MkFitCore) and then builds the maps, as the standalone does.
//
// The records are read through the dictionaries of libMkFitRootDataFormats, so
// the reading build must have the record layout of the writing one: the CMSSW
// trace build has neither MKFIT_TRACE_KALMAN_DEBUG nor MKFIT_TRACE_PROP_COMPARE.

#include "RecoTracker/MkFitCore/interface/BeamSpot.h"
#include "RecoTracker/MkFitCore/interface/Hit.h"
#include "RecoTracker/MkFitCore/interface/Trace.h"
#include "RecoTracker/MkFitCore/interface/Track.h"

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace mkfit {

  // One entry of the Events RNTuple.
  struct TraceFileEvent {
    std::uint32_t run = 0;
    std::uint32_t lumi = 0;
    std::uint64_t event = 0;
    std::string module;
    int pass = 0;        // how often this (run, lumi, event, module) was written before, in the writing job
    int n_seeds_in = 0;  // seeds given to mkFit
    int n_seeds = 0;     // seeds after cleaning; TrCandMeta::seed indexes them
    int n_tracks = 0;    // output tracks
    std::array<int, 7> n_rec{};  // record counts, in TraceStore order (trCandMetas_ ... trBkFitUpdates_)
    std::vector<int> out_labels;  // labels of the output tracks

    // "<run>:<lumi>:<event> <module> pass=<pass>", as in the MKFITTRACE lines.
    std::string key_string() const;
  };

  // The record RNTuple names, in TraceStore order.
  extern const std::array<const char *, 7> kTraceFileRecordNames;

  class Event;

  // The truth of one traced event: TruthHits, SimTracks and TruthSeeds.
  struct TraceFileTruth {
    struct LayerHits {
      int layer = -1;
      int n_hits = 0;        // 1 + the largest index of a hit in the layer
      std::vector<int> hit;  // indices of the hits that have a sim track
      std::vector<int> sim;  // their sim track, an index into simTracks
    };
    struct SeedSim {
      int seed = -1;  // index in the input seed collection (cmsRun: the mkFit seed's label)
      int sim = -1;   // the seed's sim track as the writer's association gives it, -1 none
      float sim_frac = 0;
      int best_sim = -1;  // the sim track with most of the seed's clusters (at least 3), -1 none
      float best_frac = 0;
      std::vector<int> hit_lyr, hit_idx;  // the input seed's hits (a named source's TruthSeeds), else empty
    };
    // A named source's SimHitStates: per hit the sim hit the source chose (Event::simHitStates_), and the state at
    // it (Event::simTrackStates_: charge and CCS parameters, no covariance).
    struct LayerSimHitStates {
      int layer = -1;
      int n_hits = 0;
      std::vector<int> hit, sh_idx;
      std::vector<float> x, y, z, px, py, pz;
      std::vector<std::int8_t> ts_q;
      std::vector<std::array<float, 6>> ts_par;
      std::vector<std::int8_t> linked;  // 1: a digi-sim link of the cluster names the sim hit; 0: none; -1: not checked
    };
    std::string source;  // the truth source loaded ("tp", "ntuple", ...)
    std::vector<LayerHits> layers;
    TrackVec simTracks;
    std::vector<SeedSim> seeds;
    bool has_sim_hit_states = false;  // the source has SimHitStates entries for this event
    std::vector<LayerSimHitStates> sim_hit_states;
  };

  // mkFit's inputs of one traced event: Hits and Inputs.
  struct TraceFileInputs {
    struct LayerHits {
      int layer = -1;
      int n_hits = 0;  // 1 + the largest index of a hit in the layer
      std::vector<int> idx;  // the index the records use (cmsRun: the cluster's index in its collection)
      std::vector<float> x, y, z;
      std::vector<std::array<float, 6>> err;  // Hit::errArray(): xx, xy, yy, xz, yz, zz
      std::vector<std::uint32_t> detid;       // CMSSW DetId of the module
      std::vector<std::uint16_t> det_in_layer, charge_pcm;
      std::vector<std::uint8_t> span_rows, span_cols;
      // The packed charge slot that charge_pcm decodes. For a pixel hit: the cluster charge per cm in units of
      // Hit::kPixelChargeUnit, Hit::kPixelChargeMax for that or more, Hit::kPixelChargeUnknown when not known.
      // Empty when the file has no charge_raw (written before 2026-12-15).
      std::vector<std::uint8_t> charge_raw;
    };
    std::vector<LayerHits> layers;  // Hits

    BeamSpot beam_spot;  // the EventOfHits' beam spot
    int n_hits_pixel = 0, n_hits_outer = 0;  // index spaces of the pixel and the outer-tracker layers
    int n_phi_bins = 0;                      // phi bins of a LayerOfHits
    std::vector<int> dead_layer, dead_q_bin, dead_phi_bin;  // the EventOfHits' dead bins
    std::string geom_md5, geom_version;  // TrackerInfo::write_bin_file() of the writing job, and its stamp

    // The Hit of entry k of layer row lr, as the writing job had it (mcHitID as given). A pixel hit gets the charge
    // slot of charge_raw, bit for bit; without charge_raw it gets Hit::kPixelChargeUnknown, as every pixel hit did
    // before. A strip hit gets the charge of charge_pcm.
    Hit make_hit(const LayerHits &lr, int k, bool is_pixel, int mc_hit_id = -1) const;
  };

  // The origin of each hit's charge in one traced event: TruthHitOrigin. Per hit
  // with simulated charge (a digi-sim link on its cluster), the fractions of its
  // charge from a SimTrack's own particle (f_own), from secondaries that are not
  // SimTracks (f_sec), from pileup (f_pu, not classified: the writing job had no
  // pileup sim hits) and from signal links whose sim hit was not found (f_unm);
  // the rest is noise. cls: the largest of own, secondary, unknown (pileup +
  // unmatched). These fields are the signal's.
  // The pileup's part (files written with it; CmsJuice's JuiceWriter.h):
  // f_pu split into f_pu_own, f_pu_sec, f_pu_unm by the same rule with the
  // pileup event's SimTracks (f_pu_unm: pileup charge whose sim hit was not
  // found or not given to the writing job); cls_all, the largest of own (f_own
  // + f_pu_own), secondary (f_sec + f_pu_sec) and unknown (f_unm + f_pu_unm);
  // sim_all, sec_pdg_all, sec_proc_all as sim, sec_pdg, sec_proc over the
  // signal and the pileup. A file without these fields loads with f_pu_unm =
  // f_pu, f_pu_own = f_pu_sec = 0, cls_all = cls, sim_all = sim and
  // sec_*_all = sec_*, which is what a writing job without the pileup's sim
  // hits writes; has_pileup_fields says which.
  struct TraceFileHitOrigin {
    enum Class { kNone = 0, kOwn = 1, kSecondary = 2, kUnknown = 3 };
    struct LayerHits {
      int layer = -1;
      int n_hits = 0;        // 1 + the largest index of a hit in the layer
      std::vector<int> hit;  // indices of the hits with simulated charge
      std::vector<int> sim;  // sim track (index into the truth's simTracks) with most signal charge, -1 none
      std::vector<float> f_own, f_sec, f_pu, f_unm;
      std::vector<std::uint8_t> cls;
      std::vector<int> sec_pdg, sec_proc;  // the secondary sim hit with most charge in the hit, 0 none
      std::vector<float> f_pu_own, f_pu_sec, f_pu_unm;
      std::vector<std::uint8_t> cls_all;
      std::vector<int> sim_all, sec_pdg_all, sec_proc_all;
    };
    std::vector<LayerHits> layers;
    bool has_pileup_fields = false;  // the file has the pileup's fields (else they were filled as above)
  };

  // One entry of the Geometry RNTuple.
  struct TraceFileGeometry {
    std::string md5, version;
    std::vector<std::uint8_t> bin;  // a geometry file, as TrackerInfo::read_bin_file() reads it
  };

  // What a traced event has in the file beyond its records.
  struct TraceFileExtras {
    bool has_seeds = false;   // an entry of Seeds with this key, or n_seeds == 0
    bool has_tracks = false;  // likewise for Tracks and n_tracks
    bool has_truth = false;   // TruthHits or SimTracks entries with this key
    bool has_hits = false;    // Hits entries with this key
    bool has_inputs = false;  // an Inputs entry with this key
    bool has_hit_origin = false;  // TruthHitOrigin entries with this key
    TrackVec seeds;           // after cleaning: TrCandMeta::seed indexes them
    TrackVec tracks;          // mkFit's output
    // Each track's seed, an index into seeds (the Tracks column seed_idx, which the standalone's TraceFileWriter
    // writes); empty when the file does not have it.
    std::vector<int> track_seed_idx;
    TraceFileTruth truth;
    TraceFileInputs inputs;
    TraceFileHitOrigin hit_origin;
  };

  //==============================================================================
  // TraceFileWriter -- the layout of CmsJuice's JuiceWriter, from the standalone
  //==============================================================================

  class TraceFileWriter {
  public:
    // Creates (recreates) the file; throws std::runtime_error if it cannot.
    explicit TraceFileWriter(const std::string &fname);
    ~TraceFileWriter();

    TraceFileWriter(const TraceFileWriter &) = delete;
    TraceFileWriter &operator=(const TraceFileWriter &) = delete;

    // Appends the store's records and an Events entry, and with extras the
    // seeds and tracks (has_seeds, has_tracks), the truth (has_truth), the
    // inputs (has_hits and has_inputs: Hits and Inputs) and the hit origin
    // (has_hit_origin). Tracks gets the column seed_idx, each track's seed
    // (track_seed_idx, -1 when empty), which CmsJuice's writer does not write.
    // The record counts come from the store, and pass is
    // counted here per (run, lumi, event, module), as CMSSW's writer does, for
    // the records, the truth, the inputs and the hit origin apart; ev.n_rec and
    // ev.pass are ignored. Returns the records' pass.
    int write(const TraceStore &store, const TraceFileEvent &ev, const TraceFileExtras *extras = nullptr);

    // Appends a Geometry entry, keyed by ev, unless the file has one with geom.md5.
    void write_geometry(const TraceFileEvent &ev, const TraceFileGeometry &geom);

    // Commits the RNTuples and closes the file. The destructor calls it.
    void close();

  private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
  };

  //==============================================================================
  // Reading
  //==============================================================================

  // The entries of the Events RNTuple, in file order. Throws std::runtime_error
  // if the file or the RNTuple cannot be opened.
  std::vector<TraceFileEvent> trace_file_events(const std::string &fname);

  struct TraceFileLoadInfo {
    long long n_records = 0;     // records read, all types
    long long n_id_misplaced = 0;  // records whose id is not their index in their vector
    double seconds = 0;
  };

  // Fills store_for(i) with the records of events[i], for every i: each record
  // vector is cleared, then filled in file order. events must be what
  // trace_file_events() returned for the same file. Throws std::runtime_error
  // when a record's key has no entry in events, or when an event's record count
  // differs from the one in Events.
  TraceFileLoadInfo trace_file_load(const std::string &fname,
                                    const std::vector<TraceFileEvent> &events,
                                    const std::function<TraceStore *(int)> &store_for);

  struct TraceFileExtrasInfo {
    bool file_has_tracks = false;  // the file has the Seeds and Tracks RNTuples
    bool file_has_truth = false;   // the file has the three truth RNTuples of the source read
    std::string truth_source;      // the source read; empty when the file has no truth
    bool file_has_inputs = false;  // the file has the Hits and Inputs RNTuples
    bool file_has_hit_origin = false;  // the file has the TruthHitOrigin RNTuple
    int n_with_seeds = 0, n_with_tracks = 0, n_with_truth = 0, n_with_hits = 0, n_with_inputs = 0,
        n_with_hit_origin = 0;  // events
    long long n_orphans = 0;  // truth and input entries whose key has no event in events
    double seconds = 0;
  };

  // The truth sources of a file: "tp" when it has TruthHits, SimTracks and
  // TruthSeeds, and each <source> with TruthHits_<source>, SimTracks_<source>
  // and TruthSeeds_<source>; in that order, the named ones sorted.
  std::vector<std::string> trace_file_truth_sources(const std::string &fname);

  // Reads Seeds, Tracks, the truth of truth_source (TruthHits, SimTracks,
  // TruthSeeds for "tp"; TruthHits_<source>, SimTracks_<source>,
  // TruthSeeds_<source> and SimHitStates_<source> for another), Hits, Inputs and
  // TruthHitOrigin, as far as the file has them, into extras[i] for events[i] (resized to
  // events). The truth and the inputs are matched to the events by their key,
  // their passes counted apart from the records'. Throws std::runtime_error
  // when a seed or track entry has no event, when an event's numbers of
  // seeds or tracks differ from Events, or when the file does not have the
  // truth source asked for (a file with no truth at all loads without truth
  // when "tp" is asked for, as before sources existed).
  TraceFileExtrasInfo trace_file_load_extras(const std::string &fname,
                                             const std::vector<TraceFileEvent> &events,
                                             std::vector<TraceFileExtras> &extras,
                                             const std::string &truth_source = "tp");

  // Gives a loaded Event what the file has beyond the records. Seeds go into
  // seedTracks_ (the cleaned seeds: a file has no other). With seeds the event
  // is one iteration, with one record (Event::iterations_, index 0): the seeds,
  // and the tracks as its final tracks, each with its seed (track_seed_idx, else
  // the seed with the track's label; throws when that is not one seed). A meta
  // loaded with iteration -1 (a file from before TrCandMeta::iteration) gets 0,
  // and so does a stage with iteration_idx -1. With inputs the Event gets their beam
  // spot. With truth or hits, layerHits_ get one Hit per index of the layer:
  // with hits, the hits of Hits (position, covariance, packed data) and empty
  // Hits for the indices between them; without, empty Hits. With truth a hit's
  // mcHitID points at an entry of simHitsInfo_ with the hit's sim track (the
  // others at one shared entry with mcTrackID -1), simTracks_ get the sim
  // tracks, and the Event is then left as Shell::ProcessEventStd() leaves it:
  // filterOutMislabeledHitsInSimTracks(), the record's seeds as the current seeds,
  // apply_trace_truth() with the Event as the source, build_trace_maps_etc().
  // With the source's SimHitStates, a hit with a chosen sim hit also has its own
  // entry of simHitsInfo_ (mcTrackID -1 when it has no sim track), and
  // simHitStates_ and simTrackStates_ get one entry per entry of simHitsInfo_
  // (invalid, zero momentum, for the shared entry and for hits without a state).
  // Without truth: every hit points at the shared entry, build_trace_maps() runs,
  // and trSeeds_, trSeedIdxByMeta_ and trMetaBySeed_ are filled from the record
  // as build_trace_maps_etc() fills them; the records stay as loaded. n_layers: the
  // tracker's (Config::TrkInfo, which also says which layers are pixel ones).
  void trace_file_set_event(Event &ev, TraceFileExtras &extras, int n_layers);

  // A rule that changes the truth (TruthHits) of an event by the hit origin,
  // before trace_file_set_event(). 0: none. 1: a hit whose charge is mostly a
  // secondary's (TruthHitOrigin cls_all kSecondary, signal and pileup) loses
  // its sim track, so that it is no particle's hit: not on the sim track's hit
  // list, not mc_match in the records, not counted for the track in the
  // reco-to-sim association. 2: as 1, only the hits of class kSecondary without
  // any own charge (f_own + f_pu_own 0), whose cluster holds no crossing of a
  // SimTrack's own particle. For a file without the pileup's fields these are
  // cls and f_own, as before. Returns the number
  // of hits that lost their sim track; throws for another rule or when the rule
  // needs a hit origin the extras do not have.
  long long trace_file_apply_hit_origin_rule(TraceFileExtras &x, int rule);

  // The extras of a standalone Event for TraceFileWriter, after the traced
  // search (Shell::ProcessEventStd()), which leaves one iteration record (throws
  // for another number of records): the record's seeds, its final tracks with their seeds
  // (track_seed_idx), the truth and the inputs. TruthSeeds gets the input seeds
  // (seedTracks_) with their labels as sim, as the sample gives a seed its sim
  // track (writeMemoryFile); best_sim stays -1. Hits get layerHits_ (idx the
  // position in the layer, detid from Config::TrkInfo's module, charge_raw the
  // slot recovered from Hit::stripChargePerCM()), Inputs the
  // beam spot, no dead bins, and the md5 of Config::TrkInfo as
  // trace_file_geometry_of() writes it.
  TraceFileExtras trace_file_extras_of(const Event &ev);

  // Config::TrkInfo as a Geometry entry: TrackerInfo::write_bin_file() with its
  // own stamp, into a temporary file read back.
  TraceFileGeometry trace_file_geometry_of_config();

  // The Geometry entries of the file, in file order; empty when it has none.
  std::vector<TraceFileGeometry> trace_file_geometries(const std::string &fname);

  // The md5 of a byte buffer, as 32 hex digits.
  std::string trace_file_md5(const std::vector<std::uint8_t> &bytes);

  // One line about a loaded Event's hits, for comparing two loads or a load
  // with the Event written: the number of hits and a hash over each hit's
  // layer, index, position, covariance and packed data (not mcHitID).
  std::string trace_file_hits_digest(const Event &ev);

}  // namespace mkfit

#endif
