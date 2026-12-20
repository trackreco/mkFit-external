#ifndef RecoTracker_MkFitCore_standalone_RdfTrace_TraceHitOrigin_h
#define RecoTracker_MkFitCore_standalone_RdfTrace_TraceHitOrigin_h

// The origin of each hit's charge (the event file's TruthHitOrigin, written by
// CmsJuice's module MkFitJuiceHitOrigin) against the other truth of the same
// event: the hit labels of the truth source loaded ("way 1"; for "tp" the
// TrackingParticle labels of TruthHits, MkFitJuiceTruthTP) and, when given, the
// labels of a standalone sample's event of the same physics event
// (writeMemoryFile's). And what mkFit picked: the accepted hit matches of the
// trace, the backward fit's hits and the output tracks' hits, with the
// reco-to-sim association of the loaded truth.
//
// The classes (EventFileHitOrigin::cls_all), by the largest of three parts of
// the hit's charge, own winning a tie, then secondary: 1 own (from a SimTrack's
// own particle, signal or pileup), 2 secondary (from secondaries that are not
// SimTracks: delta rays, interaction products), 3 unknown (charge whose sim hit
// was not found, and the pileup's when the cmsRun job did not have the
// pileup's sim hits), 0 none; "unlisted" is a hit
// without any digi-sim link. For a file without the pileup's fields cls_all is
// cls, the signal's classes, with all pileup charge unknown.

#include <cstdio>
#include <vector>

namespace mkfit {

  class Event;
  struct EventFileExtras;
  struct EventFileTruth;

  // The reco-to-sim association of an Event's output tracks under its truth, and the sim-track efficiency of AnRun's
  // MTV selection without its charge cut (AnRun::RunSimTrackEfficiency()), as section 5 of trace_hit_origin_report()
  // prints them. mtv false: AnRun's default rule (50 % of the hits beyond the seed, at least Config::nMinFoundHits;
  // fake: any negative TrackExtra code, so also a track too short, of a sim track not findable, or a duplicate);
  // true: the MTV-like rule as --mtv-like-val sets it (75 % of all hits, no minimum length; fake: no sim track by the
  // hits). Config is restored on return.
  struct TraceTrackSimSummary {
    std::vector<int> track_sim;  // per output track: its sim track, or TrackExtra::mcTrackID()'s negative code
    std::vector<int> n_assoc;    // per sim track: the output tracks associated with it
    long long n_trk = 0, n_fake = 0;     // output tracks, fakes
    long long n_sel = 0, n_sel_fake = 0;  // output tracks with pT > 0.9, |eta| < 2.5, and fakes among them
    long long s_sel = 0, s_found = 0, s_dup = 0;  // sim tracks selected, found, with more than one track
  };
  TraceTrackSimSummary trace_track_sim_summary(const Event &ev, bool mtv);

  // AnRun::RunSimTrackEfficiency()'s selection of a sim track, without its charge cut.
  bool trace_sim_track_selected(const Event &ev, int sim);

  // Writes the report of one loaded traced event into f:
  //   ev        as event_file_set_event() left it, with the truth of x (possibly changed by a rule,
  //             event_file_apply_hit_origin_rule());
  //   x         its extras, with the hit origin and the inputs;
  //   truth_w1  the event's truth as the file has it, before any rule;
  //   rule      the rule applied, for the log;
  //   sample    the standalone's Event of the same physics event, its labels by mcHitID (pixel layers: the hit's
  //             index; outer layers: n_hits_pixel + index, as the tracking ntuple numbers them), or null.
  // Sections: 1 the table (classes by detector part, secondary types); 2 way 1's labelled hits by class and by the
  // label's production type; 3 way 1 against the sample (the hits only one of them labels); 4 mkFit's picks on the
  // classes; 5 the reco-to-sim association of the output tracks and the sim-track efficiency (AnRun's MTV
  // selection without its charge cut) under the loaded truth, by AnRun's default rule and by the MTV-like rule; 5b
  // one line per output track (TRK); 5c one line per sim track of that selection (SIM).
  void trace_hit_origin_report(
      FILE *f, Event &ev, const EventFileExtras &x, const EventFileTruth &truth_w1, int rule, const Event *sample);

}  // namespace mkfit

#endif
