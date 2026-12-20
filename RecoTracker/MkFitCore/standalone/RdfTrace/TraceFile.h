#ifndef RecoTracker_MkFitCore_standalone_RdfTrace_TraceFile_h
#define RecoTracker_MkFitCore_standalone_RdfTrace_TraceFile_h

// The trace in an event file (EventFile/EventFile.h, the layout of CmsJuice's
// MkFit package, written by the cmsRun service MkFitJuiceWriter in a build with
// MKFIT_TRACE): the part that needs the trace store. Compiled in trace builds
// only. EventFile/EventFile.h lists the events (Events), and reads the cleaned
// seeds and the output tracks (Seeds, Tracks), the truth, the inputs and the
// hit origin; here are the records themselves:
//
// - one RNTuple per record type, named as the record (TrCandMeta, TrCandStage,
//   TrCandState, TrLayerSearch, TrHitMatch, TrKalmanUpdate, TrBkFitUpdate), one
//   entry per record in store order. Fields: run, lumi, event, module, pass, and
//   the record itself as the class field "rec".
//
// trace_file_load() reads them into one TraceStore per entry of Events (in the
// standalone: an Event, which AnRun analyses); event_file_load() and
// event_file_set_event() of EventFile/EventFile.h then give each Event the rest
// of the file, the records their truth (apply_trace_truth() of CmsJuice/Trace)
// and the trace maps. TraceFileWriter writes the layout from the standalone: the
// Format entry, the records and Events, Seeds and Tracks, the truth ("tp"), the
// inputs (Hits, Inputs without eoh_label, bs_label, bsp_label and the bsp_
// fields, Geometry) and the hit origin, but not InputSeeds,
// OutputTracks, ModuleConfig or a named truth source; trace_file_extras_of()
// gives it a standalone Event's part beyond the records. A standalone Event's
// hit indices are already positions in its layers' hit vectors, which its Hits
// rows hold in order, so the writer writes them as they are.
//
// A file holds the records exactly as the hooks left them. A trace from cmsRun
// has no truth in its records (TrHitMatch::mc_match false, TrCandMeta::sim -1,
// TrBkFitUpdate::mc_track_id -2, TrCandMeta::event -1) and no
// TrCandState::search_id (the standalone sets it in
// Event::build_trace_maps_etc(), after the event).
//
// The records are read through the dictionaries of libMkFitRootDataFormats, so
// the reading build must have the record layout of the writing one: the CMSSW
// trace build has neither MKFIT_TRACE_KALMAN_DEBUG nor MKFIT_TRACE_PROP_COMPARE.

#include "RecoTracker/MkFitCore/standalone/EventFile/EventFile.h"

#include "RecoTracker/MkFitCore/interface/Trace.h"

#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace mkfit {

  // The record RNTuple names, in TraceStore order.
  extern const std::array<const char *, 7> kTraceFileRecordNames;

  class Event;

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
    // InputSeeds, OutputTracks and ModuleConfig are not written, and Inputs has no
    // eoh_label, bs_label, bsp_label or bsp_ fields.
    // The record counts come from the store, and pass is counted here per (run,
    // lumi, event, module), as CmsJuice's JuiceWriter does, for the records, the
    // truth, the inputs and the hit origin apart; ev.n_rec and ev.pass are
    // ignored. Returns the records' pass.
    int write(const TraceStore &store, const EventFileEvent &ev, const EventFileExtras *extras = nullptr);

    // Appends a Geometry entry, keyed by ev, unless the file has one with geom.md5.
    void write_geometry(const EventFileEvent &ev, const EventFileGeometry &geom);

    // Commits the RNTuples and closes the file. The destructor calls it.
    void close();

  private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
  };

  //==============================================================================
  // Reading
  //==============================================================================

  struct TraceFileLoadInfo {
    long long n_records = 0;     // records read, all types
    long long n_id_misplaced = 0;  // records whose id is not their index in their vector
    double seconds = 0;
  };

  // Fills store_for(i) with the records of events[i], for every i: each record
  // vector is cleared, then filled in file order. events must be what
  // event_file_events() returned for the same file without a module label: a
  // record of another event throws. Throws std::runtime_error for a file
  // without the Format entry (event_file_check_format()), when an event is not
  // one of Events (a file without a trace) or is in events twice, when
  // store_for() gives no store, when a record's key has no entry in events, or
  // when an event's record count differs from the one in Events.
  TraceFileLoadInfo trace_file_load(const std::string &fname,
                                    const std::vector<EventFileEvent> &events,
                                    const std::function<TraceStore *(int)> &store_for);

  // The extras of a standalone Event for TraceFileWriter, after the traced
  // search (Shell::ProcessEventStd()), which leaves one iteration record (throws
  // for another number of records): the record's seeds, its final tracks with their seeds
  // (track_seed_idx), the truth and the inputs. TruthSeeds gets the input seeds
  // (seedTracks_) with their labels as sim, as the sample gives a seed its sim
  // track (writeMemoryFile); best_sim stays -1. Hits get layerHits_ (idx the
  // position in the layer, which a standalone Event has in place of CMSSW's
  // index; detid from Config::TrkInfo's module; charge_slot Hit::chargeSlot()),
  // Inputs the beam spot, no dead bins, and the md5 of Config::TrkInfo as
  // event_file_geometry_of_config() writes it.
  EventFileExtras trace_file_extras_of(const Event &ev);

}  // namespace mkfit

#endif
