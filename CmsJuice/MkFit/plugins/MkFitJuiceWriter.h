#ifndef CmsJuice_MkFit_plugins_MkFitJuiceWriter_h
#define CmsJuice_MkFit_plugins_MkFitJuiceWriter_h

// Package:    CmsJuice/MkFit
// Class:      MkFitJuiceWriter
//
// A service that writes the dump of mkFit's inputs and their truth, and in a trace build the mkFit V2p2 trace of every
// MkFitProducer in the job, into one ROOT file of plain RNTuples (JuiceWriter.h has the layout). In a trace
// build it registers mkFit's trace sink (MkFitCore/interface/Trace.h), which
// each MkFitProducer calls at the end of its event with its stream's store. With writerThreads > 0 the sink takes the
// store's record vectors by swap and returns; the writer's threads write them (JuiceWriter.h). The producer
// clears its store at the start of each event and does not read it after the sink. The file is closed at the end of
// the job, after the queued events are written.
//
// The trace needs a build with -DMKFIT_TRACE in MkFitCore, MkFitCMS and RecoTracker/MkFit. Without it the file holds
// the dump only: the tables the modules below give it, and no record RNTuples, Events, Seeds or Tracks.
//
// With printDigest, it also prints for each event and record vector a digest line computed from the store in
// memory, in the format mkFitTraceDigest prints from the file:
//   MKFITTRACE digest <run>:<lumi>:<event> <module> pass=<p> <vector> <size> <hash>
// and one line per event, once it is written:
//   MKFITTRACE event <run>:<lumi>:<event> <module> pass=<p> records=<n> sink_ms=<s> write_ms=<w> done_ms=<d>
// sink_ms: the time the producer spent in the sink; write_ms: the time spent writing the event, summed over the
// RNTuples; done_ms: from the sink's call until the event was written.
//
// The writer numbers each event's hits by their position in its Hits (JuiceWriter.h, "Hit indices"), so a table of an
// event that comes before MkFitJuiceInputs gives the event's inputs waits in the writer until then. After each event
// the service ends it in the writer (JuiceWriter::endEvent()), which throws when a table of the event is still
// waiting. With the inputs
// it prints, per table of tracks written in that call, the hash of the positions of the tracks' hits through CMSSW's
// indices (JuiceWriter::HitPositions), which a reader computes again through the file's indices:
//   MKFITJUICE hitpos <run>:<lumi>:<event> <module> <table> pass=<p> tracks=<n> hits=<n> hash=<hash>
//
// Modules in this plugin library reach the service as edm::Service<juice::MkFitJuiceWriter>: MkFitJuiceTruthTP
// gives it the truth of each traced event (writeTruth()), MkFitJuiceInputs mkFit's inputs of it (writeInputs():
// the hits, the beam spot, the dead bins, the geometry), and MkFitJuiceHitOrigin the origin of each hit's charge
// (writeHitOrigin()), which it writes into the same file. These modules need no trace build.

#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ServiceRegistry/interface/ActivityRegistry.h"
#include "FWCore/ServiceRegistry/interface/StreamContext.h"

#include "CmsJuice/MkFit/interface/JuiceWriter.h"

#include <memory>
#include <mutex>
#include <string>

namespace juice {

  class MkFitJuiceWriter {
  public:
    MkFitJuiceWriter(edm::ParameterSet const& iPS, edm::ActivityRegistry& iAR);
    ~MkFitJuiceWriter();

    static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

    // Writes the truth of one event into the file (JuiceWriter::writeTruth()). Thread safe. Throws when the
    // writer is closed.
    int writeTruth(const JuiceTruthTables& truth);

    // Writes mkFit's inputs of one event into the file (JuiceWriter::writeInputs()). Thread safe. Throws when
    // the writer is closed.
    int writeInputs(const JuiceInputTables& inputs, bool* geomWritten = nullptr);

    // Writes the origin of each hit's charge of one event into the file (JuiceWriter::writeHitOrigin()).
    // Thread safe. Throws when the writer is closed.
    int writeHitOrigin(const JuiceHitOriginTables& origin);

  private:
    void eventDone(const mkfit::TraceStore& records, const JuiceWriter::EventDone& done);
    void postEvent(edm::StreamContext const& sc);
    void finish();

    const std::string fileName_;
    const bool printDigest_;
    JuiceWriter::Options options_;
    std::unique_ptr<JuiceWriter> writer_;
    std::mutex printMutex_;
  };

}  // namespace juice

#endif
