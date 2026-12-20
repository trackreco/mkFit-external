#ifndef RecoTracker_MkFitCore_standalone_RdfTrace_TraceCompare_h
#define RecoTracker_MkFitCore_standalone_RdfTrace_TraceCompare_h

// Compares the v2p2 trace of one physics event from two runs that index the
// hits differently:
//
// - A, a traced event loaded from a trace file of cmsRun (RdfTrace/TraceFile.h,
//   with its seeds, tracks and truth from EventFile/EventFile.h). A hit index
//   there is the hit's position in its layer's Hits row; the hit's key is the
//   index of its cluster in its whole collection, the pixel or the
//   outer-tracker one, which Hits keeps (idx).
// - B, the standalone's traced search of the same event from a .bin sample
//   (Shell::ProcessEventStd()). A hit index there is the hit's position in its
//   layer's hit vector; Hit::mcHitID() is the tracking ntuple's hit index as
//   writeMemoryFile numbers it: the pixel hits first, in ntuple order, then the
//   outer-tracker hits. The ntuple stores the hits of each kind in cluster-index
//   order, so mcHitID (pixel) and mcHitID - n_pixel (outer tracker) are the
//   cluster indices of the ntuple's own reconstruction.
//
// The hit map takes B's cluster index as the key of the hit in A. It is a
// hypothesis about two reconstructions of the same RAW event; the comparison
// checks it against what the file has: the layer of every hit A references, the
// largest index per layer, the hits' truth, and the hit positions that A's hit
// matches give back (the state on the module plane minus the residual, in the
// module frame of the mapped hit).
//
// When the file has A's hits (the Hits RNTuple of MkFitJuiceInputs), the map is
// built from them instead: each A hit goes to the nearest B hit of the same
// layer and module (detIDinLayer), within 10 um. That map is used for the rest
// of the comparison, and is compared with the mcHitID map above, hit by hit;
// the positions, covariances and packed data of the mapped hits are compared
// directly, and so are the beam spot and the geometry (A's md5 against this
// run's). Of the dead bins, the summary shows A's count beside this run's
// dead-module setting.
//
// Then the seeds (matched by their mapped hits; starting states), the search of
// each matched seed (stages, states, layer searches, hit matches by mapped hit,
// Kalman and backward-fit updates; the first difference), the output tracks, and
// the sim-track efficiency of both runs with B's truth.
//
// Output: <prefix>-summary.txt and the per-item tables <prefix>-seeds.txt,
// <prefix>-search.txt, <prefix>-tracks.txt, <prefix>-simeff.txt; for the
// first n_detail diverging seed pairs, in <prefix>-detail.txt, the seed states,
// the first difference, the ancestry of A's differing state, and that state and
// its parent in full, each beside B's state at the same position; A's hits by
// the distance of the position their hit matches give back from B's hit, in
// <prefix>-hitpos.txt.

#include "RecoTracker/MkFitCore/interface/Track.h"

#include <string>

namespace mkfit {

  class Event;
  struct EventFileExtras;

  struct TraceCompareOptions {
    std::string prefix = "trace-compare";  // output files <prefix>-*.txt
    std::string a_name = "A";              // names of the two sides in the output
    std::string b_name = "B";
    int n_detail = 10;  // diverging seed pairs detailed in <prefix>-detail.txt
  };

  // A as event_file_set_event() leaves it (seedTracks_ the cleaned seeds, an
  // iteration record with them and the output tracks, truth applied), xa its
  // extras; B as Shell::ProcessEventStd() leaves it (its iteration record), with
  // its current seeds set to trSeeds_.
  void trace_compare_same_event(const Event &A, const EventFileExtras &xa, const Event &B,
                                const TraceCompareOptions &opt);

  // Fills out with the tracks of in, which carry A's hit indices, as tracks of
  // B: each hit index replaced by the index of B's hit with the same key in the
  // same layer, or -1 when B has none. The keys of A's hits come from xa's Hits,
  // through the map from them (above); without them every hit gets -1. Returns
  // the number of tracks with a hit set to -1.
  int trace_compare_map_tracks_to_b(const TrackVec &in, const Event &B, TrackVec &out,
                                    const EventFileExtras *xa = nullptr);

}  // namespace mkfit

#endif
