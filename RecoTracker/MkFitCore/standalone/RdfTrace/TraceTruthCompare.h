#ifndef RecoTracker_MkFitCore_standalone_RdfTrace_TraceTruthCompare_h
#define RecoTracker_MkFitCore_standalone_RdfTrace_TraceTruthCompare_h

// Compares the truth of a traced event loaded from a cmsRun trace file (one
// truth source of the file, EventFile/EventFile.h) with the truth a standalone
// sample has for the same physics event (writeMemoryFile's, from the tracking
// ntuple):
//
// - A: the extras of the traced event as event_file_load() read them,
//   the truth tables as the file has them (before any filtering). A hit is
//   (layer, its position in the layer's Hits row); its key is its cluster
//   index, which Hits keeps (idx).
// - B: the sample's Event as Event::read_in() leaves it (Shell::GoToEvent()),
//   before ProcessEventStd() filters its sim tracks: simHitsInfo_, simTracks_,
//   seedTracks_ (the input seeds, labelled by writeMemoryFile), simHitStates_
//   (with --read-sim-hit-states). A hit is (layer, index in the layer); its
//   mcHitID is the tracking ntuple's hit index, pixels first, so mcHitID
//   (pixel) and mcHitID - n_pixel (outer tracker) are the cluster indices
//   (RdfTrace/TraceCompare.h); that is the hit map.
//
// Sections of <prefix>-truth.txt: 1 the hit map; 2 the label of every hit,
// A against B; 3 the sim tracks, matched by index, which pairs the same
// particles only when A's source numbers the TrackingParticles as the sample's
// tracking ntuple does ("sim" numbers SimTracks), and checked by their charge,
// production type, state, chi2 (writeMemoryFile: the layers of the
// first matched CMSSW track) and hit lists; 4 the seed labels, seeds matched by
// their hits; 5 the sim hit states at the hits where both have one; 6 A's link
// check (SimHitStates' linked), with the distance of A's sim hit from B's hit
// on pixels. Every hit whose label differs goes to <prefix>-labels.txt (class,
// layer, cluster index, pixel, B's hit index, A's label, B's label, A's sim hit
// index, link flag and state, B's state); every sim track whose hits differ,
// and every one whose chi2 differs (CHI2 lines), to <prefix>-simtracks.txt;
// every matched seed whose label differs to <prefix>-seeds.txt.

#include <string>

namespace mkfit {

  class Event;
  struct EventFileExtras;

  struct TraceTruthCompareOptions {
    std::string prefix = "truth-compare";
    std::string a_name = "A", b_name = "B";
    int n_examples = 10;  // examples printed per class of difference
  };

  void trace_truth_compare_sample(const EventFileExtras &xa, const Event &B, const TraceTruthCompareOptions &opt);

}  // namespace mkfit

#endif
