#ifndef RecoTracker_MkFitCore_standalone_EventFile_EventFile_h
#define RecoTracker_MkFitCore_standalone_EventFile_EventFile_h

// Event files: mkFit's view of CMSSW events, as CmsJuice's MkFit package writes
// them (JuiceWriter, written by the cmsRun service MkFitJuiceWriter;
// CmsJuice/README.md says what a file holds, CmsJuice/MkFit/interface/JuiceWriter.h
// its layout field by field), read into standalone Event objects. Compiled in every
// build with ROOT. The layout is JuiceWriter's: a change there must be made here too.
//
// A file starts with the RNTuple Format, one entry: version and hit_index. Every
// reading call checks it first (event_file_check_format()) and refuses a file
// without it, or with another version or hit_index than kEventFileFormatVersion
// and kEventFileHitIndex. A hit index in the file is the hit's position in the
// Hits row of its layer, event and module; Hits' idx keeps the hit's index in
// CMSSW, the index of its cluster in its cluster collection.
//
// Every other RNTuple of the file is keyed by run, lumi, event, module (the label
// of the MkFitProducer) and pass (how often the job wrote that key before; each
// group of tables below counts its passes on its own). Read here:
//
// - mkFit's inputs (cmsRun: the module MkFitJuiceInputs; no simulation needed):
//   Hits (one entry per layer: layer, n_hits, and per hit, in increasing order
//   of idx, idx, x, y, z, err, detid, det_in_layer, charge_slot, span_rows,
//   span_cols; charge_slot is the packed 8-bit charge, for a pixel hit its
//   cluster charge per cm of sensor thickness in units of
//   Hit::kPixelChargeUnit), Inputs (one entry per event: the beam spot bs_*,
//   n_hits_pixel, n_hits_outer, the dead bins n_phi_bins, dead_layer,
//   dead_q_bin, dead_phi_bin, and geom_md5, geom_version), Geometry (one entry
//   per distinct geometry: md5, version, bin, the bytes of
//   TrackerInfo::write_bin_file()), InputSeeds (one entry per seed given to
//   mkFit, before its seed cleaning, with the fields of Seeds below; idx is the
//   seed's index in the input seed collection), OutputTracks (one entry per
//   output track of the MkFitProducer, after its duplicate cleaner, with the
//   fields of Seeds; idx is the track's index in the producer's output; unlike
//   Tracks it needs no trace build) and ModuleConfig (one entry per
//   MkFitProducer label, keyed by the module's first inputs: json_path,
//   json_md5, building_routine, seed_cleaning, remove_duplicates,
//   backward_fit_in_cmssw).
// - the truth, when the writing job had it (cmsRun: the module MkFitJuiceTruthTP),
//   with passes of its own: TruthHits (one entry per layer: layer, n_hits, hit,
//   sim: the hits that have a sim track and that track), SimTracks (the fields
//   of Seeds; a sim track's label is its index) and TruthSeeds (one entry per
//   input seed: seed, sim, sim_frac, best_sim, best_frac). These are the truth
//   source "tp".
// - the truth of other sources (cmsRun: MkFitJuiceTruthNtuple
//   writes "ntuple", MkFitJuiceTruthSim "sim" and "simanc"): TruthHits_<source>
//   and SimTracks_<source> with the fields of TruthHits and SimTracks,
//   TruthSeeds_<source> with those of TruthSeeds and the input seed's hits
//   (hit_lyr, hit_idx), and SimHitStates_<source> (one entry per layer: layer,
//   n_hits, and per hit with a sim hit chosen by the source: hit, sh_idx, x, y,
//   z, px, py, pz, ts_q, ts_par, linked). event_file_load() reads one source,
//   chosen by name; event_file_truth_sources() lists those of a file.
// - the origin of each hit's charge, when the writing job had it (cmsRun: the
//   module MkFitJuiceHitOrigin), with passes of its own: TruthHitOrigin (one
//   entry per layer: layer, n_hits, and per hit with simulated charge: hit, sim,
//   f_own, f_sec, f_pu, f_unm, cls, sec_pdg, sec_proc, and the pileup's part
//   f_pu_own, f_pu_sec, f_pu_unm, cls_all, sim_all, sec_pdg_all, sec_proc_all).
//   CmsJuice's JuiceWriter.h says what they mean.
// - in a file with a trace (written by a build with MKFIT_TRACE): the RNTuple
//   Events, one entry per traced event: the five key fields, n_seeds_in,
//   n_seeds, n_tracks, n_TrCandMeta ... n_TrBkFitUpdate (the record counts)
//   and out_labels; and the RNTuples Seeds and Tracks, one entry per seed after
//   mkFit's cleaning (TrCandMeta::seed indexes them) and per output track: the
//   five key fields, idx, label, state, chi2, score, status (Track::Status as
//   32 bits), n_found, hit_lyr and hit_idx. The trace's records themselves, one
//   RNTuple per record type, are read by RdfTrace/TraceFile.h, in a trace build.
//
// event_file_events() lists a file's events: the entries of Events when the file
// has it, else one per entry of Inputs; of all modules, or of one. event_file_load()
// reads everything above but Events, the records and Geometry (event_file_geometries()
// reads that) into one EventFileExtras per event, and refuses an event made with
// another geometry than the job's unless told to allow it; event_file_set_event()
// gives the extras to an Event. A file without some of the tables (written by a
// job without their module) still loads; its events have none of them.
//
// In a trace build, RdfTrace/TraceFile.h's trace_file_load() loads the records of
// a file with a trace into the same Event objects, before event_file_set_event(), which
// then gives the records their truth and builds the trace maps. RdfTrace/TraceFile.h
// also has the standalone's writer of this layout, TraceFileWriter.

#include "RecoTracker/MkFitCore/interface/BeamSpot.h"
#include "RecoTracker/MkFitCore/interface/Hit.h"
#include "RecoTracker/MkFitCore/interface/Track.h"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace mkfit {

  class Event;

  // RNTuple and field names, and the Format entry, that the reading here shares with TraceFileWriter
  // (RdfTrace/TraceFile.h); CmsJuice's JuiceWriter has the same.
  extern const char *const kEventFileFormatName;                         // "Format"
  extern const int kEventFileFormatVersion;                              // 1
  extern const char *const kEventFileHitIndex;                           // "position_in_hits_row"
  extern const char *const kEventFileEventsName;                         // "Events"
  extern const std::array<const char *, 7> kEventFileRecordCountNames;  // Events' n_TrCandMeta ... n_TrBkFitUpdate
  extern const std::array<const char *, 8> kEventFileBeamSpotNames;     // Inputs' bs_x ... bs_dydz

  // One event of the file: its key, and the entry of Events when the file has a trace.
  struct EventFileEvent {
    std::uint32_t run = 0;
    std::uint32_t lumi = 0;
    std::uint64_t event = 0;
    std::string module;
    int pass = 0;        // how often this (run, lumi, event, module) was written before, in the writing job
    int n_seeds_in = 0;  // seeds given to mkFit (Events; without a trace, the event's InputSeeds entries)
    int n_seeds = 0;     // seeds after cleaning; TrCandMeta::seed indexes them (0 without a trace)
    int n_tracks = 0;    // output tracks (0 without a trace)
    // The record counts, in TraceStore order (trCandMetas_ ... trBkFitUpdates_); 0 without a trace.
    std::array<int, 7> n_rec{};
    std::vector<int> out_labels;  // labels of the output tracks (empty without a trace)
    bool has_trace = false;       // listed from Events: the file has this event's trace

    // "<run>:<lumi>:<event> <module> pass=<pass>", as in the MKFITTRACE lines.
    std::string key_string() const;
  };

  // The truth of one event: TruthHits, SimTracks and TruthSeeds.
  struct EventFileTruth {
    struct LayerHits {
      int layer = -1;
      int n_hits = 0;        // the number of the layer's hits in Hits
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

  // mkFit's inputs of one event: Hits and Inputs.
  struct EventFileInputs {
    // A layer's hits; a hit's index in the file and in the Event is its position here.
    struct LayerHits {
      int layer = -1;
      int n_hits = 0;  // the number of hits in the row
      std::vector<int> idx;  // the hit's index in CMSSW (the cluster's index in its collection), increasing
      std::vector<float> x, y, z;
      std::vector<std::array<float, 6>> err;  // Hit::errArray(): xx, xy, yy, xz, yz, zz
      std::vector<std::uint32_t> detid;       // CMSSW DetId of the module
      std::vector<std::uint16_t> det_in_layer;
      // Hit::chargeSlot(), the packed charge. For a pixel hit: the cluster charge per cm in units of
      // Hit::kPixelChargeUnit, Hit::kPixelChargeMax for that or more, Hit::kPixelChargeUnknown when not known.
      std::vector<std::uint8_t> charge_slot;
      std::vector<std::uint8_t> span_rows, span_cols;
    };
    std::vector<LayerHits> layers;  // Hits

    BeamSpot beam_spot;  // the EventOfHits' beam spot
    int n_hits_pixel = 0, n_hits_outer = 0;  // ranges of CMSSW's pixel and outer-tracker hit indices
    int n_phi_bins = 0;                      // phi bins of a LayerOfHits
    std::vector<int> dead_layer, dead_q_bin, dead_phi_bin;  // the EventOfHits' dead bins
    std::string geom_md5, geom_version;  // the md5 of TrackerInfo::write_bin_file() of the writing job, and its stamp

    // The Hit of entry k of layer row lr, as the writing job had it (mcHitID as given): set up as a pixel or a
    // strip hit, then given the charge slot of charge_slot (Hit::setChargeSlot()).
    Hit make_hit(const LayerHits &lr, int k, bool is_pixel, int mc_hit_id = -1) const;
  };

  // The origin of each hit's charge in one event: TruthHitOrigin. Per hit
  // with simulated charge (a digi-sim link on its cluster), the fractions of its
  // charge from a SimTrack's own particle (f_own), from secondaries that are not
  // SimTracks (f_sec), from pileup (f_pu, not classified in these fields) and
  // from signal links whose sim hit was not found (f_unm);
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
  struct EventFileHitOrigin {
    enum Class { kNone = 0, kOwn = 1, kSecondary = 2, kUnknown = 3 };
    struct LayerHits {
      int layer = -1;
      int n_hits = 0;        // the number of the layer's hits in Hits
      std::vector<int> hit;  // indices of the hits with simulated charge
      std::vector<int> sim;  // sim track (index into SimTracks, the source "tp") with most signal charge, -1 none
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

  // The ModuleConfig entry of a module: the MkFitProducer's settings at its first inputs.
  struct EventFileModuleConfig {
    std::string module;
    std::string json_path;         // the iteration JSON as configured (an edm::FileInPath)
    std::string json_md5;          // the md5 of its bytes
    std::string building_routine;  // "?" when the producer's parameter set does not have it
    int seed_cleaning = -1, remove_duplicates = -1, backward_fit_in_cmssw = -1;  // 1 true, 0 false, -1 not set
  };

  // One entry of the Geometry RNTuple.
  struct EventFileGeometry {
    std::string md5, version;
    std::vector<std::uint8_t> bin;  // a geometry file, as TrackerInfo::read_bin_file() reads it
  };

  // What an event has in the file besides its trace records.
  struct EventFileExtras {
    bool has_trace = false;   // the event is an entry of Events (EventFileEvent::has_trace)
    bool has_seeds = false;   // an entry of Seeds with this key, or n_seeds == 0
    bool has_tracks = false;  // likewise for Tracks and n_tracks
    bool has_truth = false;   // TruthHits or SimTracks entries with this key
    bool has_hits = false;    // Hits entries with this key
    bool has_inputs = false;  // an Inputs entry with this key
    bool has_input_seeds = false;  // InputSeeds entries with this key (none for an event given no seeds)
    bool has_output_tracks = false;  // OutputTracks entries with this key (none for an event without tracks)
    bool has_module_config = false;  // a ModuleConfig entry for this event's module
    bool has_hit_origin = false;   // TruthHitOrigin entries with this key
    TrackVec seeds;           // after cleaning: TrCandMeta::seed indexes them
    TrackVec tracks;          // mkFit's output
    // Each track's seed, an index into seeds (the Tracks column seed_idx, which the standalone's TraceFileWriter
    // writes); empty when the file does not have it.
    std::vector<int> track_seed_idx;
    TrackVec input_seeds;     // the seeds given to mkFit, before its cleaning (InputSeeds), in input order
    TrackVec output_tracks;   // the MkFitProducer's output (OutputTracks), after its duplicate cleaner if it runs one
    EventFileModuleConfig module_config;  // the ModuleConfig entry of the event's module
    EventFileTruth truth;
    EventFileInputs inputs;
    EventFileHitOrigin hit_origin;
  };

  // The events of the file, in file order: the entries of Events when the file
  // has that RNTuple (has_trace true), else one per entry of Inputs, with
  // n_seeds_in the number of the event's InputSeeds entries (0 when the file has
  // no InputSeeds) and the other counts 0. With a module label, only that
  // module's events; empty: all. Throws std::runtime_error if the file cannot be
  // opened, has neither Events nor Inputs, or, without Events, has a key twice in
  // Inputs.
  std::vector<EventFileEvent> event_file_events(const std::string &fname, const std::string &module = "");

  struct EventFileLoadInfo {
    bool file_has_tracks = false;  // the file has the Seeds and Tracks RNTuples
    bool file_has_truth = false;   // the file has the three truth RNTuples of the source read
    std::string truth_source;      // the source read; empty when the file has no truth
    bool file_has_inputs = false;  // the file has the Hits and Inputs RNTuples
    bool file_has_input_seeds = false;    // the file has the InputSeeds RNTuple
    bool file_has_output_tracks = false;  // the file has the OutputTracks RNTuple
    bool file_has_module_config = false;  // the file has the ModuleConfig RNTuple
    bool file_has_hit_origin = false;     // the file has the TruthHitOrigin RNTuple
    int n_with_seeds = 0, n_with_tracks = 0, n_with_truth = 0, n_with_hits = 0, n_with_inputs = 0,
        n_with_input_seeds = 0, n_with_output_tracks = 0, n_with_module_config = 0, n_with_hit_origin = 0;  // events
    // Entries of the truth, of the inputs (Hits, Inputs, InputSeeds, OutputTracks) and of TruthHitOrigin whose key has
    // no event in events (of the module chosen).
    long long n_orphans = 0;
    double seconds = 0;
  };

  // The truth sources of a file: "tp" when it has TruthHits, SimTracks and
  // TruthSeeds, and each <source> with TruthHits_<source>, SimTracks_<source>
  // and TruthSeeds_<source>; in that order, the named ones sorted.
  std::vector<std::string> event_file_truth_sources(const std::string &fname);

  // Reads Seeds, Tracks, the truth of truth_source (TruthHits, SimTracks,
  // TruthSeeds for "tp"; TruthHits_<source>, SimTracks_<source>,
  // TruthSeeds_<source> and SimHitStates_<source> for another), Hits, Inputs,
  // TruthHitOrigin, InputSeeds, OutputTracks and ModuleConfig, as far as the file
  // has them, into extras[i] for events[i] (resized to events); events must be
  // what event_file_events() returned for the same file and module, and module
  // the label it was given: the entries of other modules are skipped. The truth
  // and the inputs are matched to the events by their key, their passes counted
  // apart from the events'; ModuleConfig by the module label. Throws
  // std::runtime_error when a seed or track entry has no event, when an event's
  // numbers of seeds or tracks differ from Events, when the file does not have
  // the truth source asked for (a file with no truth at all loads without truth
  // when "tp" is asked for), or, unless
  // allow_other_geometry, when an event's Inputs name another geometry than the
  // job's (geom_md5 against the md5 of event_file_geometry_of_config()).
  EventFileLoadInfo event_file_load(const std::string &fname,
                                    const std::vector<EventFileEvent> &events,
                                    std::vector<EventFileExtras> &extras,
                                    const std::string &truth_source = "tp",
                                    const std::string &module = "",
                                    bool allow_other_geometry = false);

  // Gives a loaded Event what the file has for it.
  //
  // Seeds: with the cleaned seeds of a file with a trace (Seeds), seedTracks_
  // gets them, and the event is one iteration, with one record
  // (Event::iterations_, index 0): the seeds, and the tracks as its final
  // tracks, each with its seed (track_seed_idx, else the seed with the track's
  // label; throws when that is not one seed). Without them, seedTracks_ gets the
  // input seeds (InputSeeds), as a standalone sample has them, and there is no
  // iteration record; without either, seedTracks_ is empty.
  //
  // With inputs the Event gets their beam spot. With hits, layerHits_ get the
  // hits of Hits, one vector per layer in the order of its row (position,
  // covariance, packed data), as a standalone sample has them: a hit's index is
  // its position in its layer's vector. Throws for an event with truth and
  // without Hits, when a hit index of a track (seeds, tracks, input seeds,
  // output tracks, sim tracks, truth seeds), of the truth or of the hit origin
  // is not one of its layer's hits, and when a table's n_hits differs from the
  // layer's number of hits. With truth a hit's mcHitID points at an entry of
  // simHitsInfo_ with the hit's sim track (the others at one shared entry with
  // mcTrackID -1), simTracks_ get the sim tracks, their hit lists filtered by
  // filterOutMislabeledHitsInSimTracks(), and the iteration record's seeds,
  // when there is one, become the current seeds. With the source's
  // SimHitStates, a hit with a chosen sim hit also has its own entry of
  // simHitsInfo_ (mcTrackID -1 when it has no sim track), and simHitStates_ and
  // simTrackStates_ get one entry per entry of simHitsInfo_ (invalid, zero
  // momentum, for the shared entry and for hits without a state). Without truth
  // every hit points at the shared entry.
  //
  // The trace, in a trace build only: the records (loaded by
  // RdfTrace/TraceFile.h's trace_file_load() before this call) are checked too:
  // the hit index of every TrHitMatch and TrBkFitUpdate must be one of its
  // layer's hits. A meta loaded with iteration -1 gets 0, and so does a stage
  // with iteration_idx -1.
  // For an event with a trace (has_trace), with truth the Event is then left as
  // Shell::ProcessEventStd() leaves it: apply_trace_truth() with the Event as
  // the source, build_trace_maps_etc(). Without truth, build_trace_maps() runs,
  // and trSeeds_, trSeedIdxByMeta_ and trMetaBySeed_ are filled from the record
  // as build_trace_maps_etc() fills them; the records stay as loaded.
  //
  // n_layers: the tracker's (Config::TrkInfo, which also says which layers are
  // pixel ones).
  void event_file_set_event(Event &ev, EventFileExtras &extras, int n_layers);

  // A rule that changes the truth (TruthHits) of an event by the hit origin,
  // before event_file_set_event(). 0: none. 1: a hit of class secondary
  // (TruthHitOrigin cls_all kSecondary: secondaries, signal and pileup together,
  // have the largest part of its charge) loses
  // its sim track, so that it is no particle's hit: not on the sim track's hit
  // list, not mc_match in the records, not counted for the track in the
  // reco-to-sim association. 2: as 1, only the hits of class kSecondary without
  // any own charge (f_own + f_pu_own 0), whose cluster holds no crossing of a
  // SimTrack's own particle. For a file without the pileup's fields these are
  // cls and f_own. Returns the number
  // of hits that lost their sim track; throws for another rule or when the rule
  // needs a hit origin the extras do not have.
  long long event_file_apply_hit_origin_rule(EventFileExtras &x, int rule);

  // Config::TrkInfo as a Geometry entry: TrackerInfo::write_bin_file() with its
  // own stamp, into a temporary file read back.
  EventFileGeometry event_file_geometry_of_config();

  // The Geometry entries of the file, in file order; empty when it has none.
  std::vector<EventFileGeometry> event_file_geometries(const std::string &fname);

  // The md5 of a byte buffer, as 32 hex digits.
  std::string event_file_md5(const std::vector<std::uint8_t> &bytes);

  // One line about a loaded Event's hits, for comparing two loads or a load
  // with the Event written: the number of hits and a hash over each hit's
  // layer, index, position, covariance and packed data (not mcHitID).
  std::string event_file_hits_digest(const Event &ev);

  // Throws std::runtime_error, naming the file and what is missing or different, unless the file has the Format
  // entry with kEventFileFormatVersion and kEventFileHitIndex.
  void event_file_check_format(const std::string &fname);

  // The hash of the positions of the hits of tracks, taken through their hit indices and a loaded Event's
  // layerHits_, as CmsJuice's writer takes it through CMSSW's indices and the CMSSW hit vectors
  // (JuiceWriter::HitPositions): FNV-1a (64 bits) over each track in order and each of its entries in order that is
  // a hit (an index >= 0, or a fit outlier's hit): the layer (int32), 1 for a fit outlier else 0 (one byte), and x,
  // y, z (float). Equal hashes on both sides check the file's numbering of the hits without using an index. Throws
  // when a hit is not in layerHits_.
  struct EventFileHitPositions {
    long long n_tracks = 0, n_hits = 0;
    std::uint64_t hash = 0;
  };
  EventFileHitPositions event_file_hit_positions(const TrackVec &tracks, const Event &ev);

}  // namespace mkfit

#endif
