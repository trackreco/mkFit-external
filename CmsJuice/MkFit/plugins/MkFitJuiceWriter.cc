// Package:    CmsJuice/MkFit
// Class:      MkFitJuiceWriter
//
// The service; its description is in MkFitJuiceWriter.h.

#include "CmsJuice/MkFit/plugins/MkFitJuiceWriter.h"

#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ServiceRegistry/interface/ServiceMaker.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "CmsJuice/MkFit/interface/TraceFileDigest.h"
#include "RecoTracker/MkFitCore/interface/Trace.h"

#include <cstdio>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

namespace juice {

  MkFitJuiceWriter::MkFitJuiceWriter(edm::ParameterSet const& iPS, edm::ActivityRegistry& iAR)
      : fileName_(iPS.getUntrackedParameter<std::string>("fileName")),
        printDigest_(iPS.getUntrackedParameter<bool>("printDigest")) {
    options_.compression = iPS.getUntrackedParameter<int>("compression");
    options_.maxUnzippedPageSize = iPS.getUntrackedParameter<unsigned int>("maxPageSize");
    options_.threads = iPS.getUntrackedParameter<int>("writerThreads");
#ifdef MKFIT_TRACE
    options_.trace = true;
#else
    // A build without the trace: the file holds the dump only (the input, truth and hit-origin tables).
    options_.trace = false;
#endif
    try {
      writer_ = std::make_unique<JuiceWriter>(
          fileName_, options_, [this](const mkfit::TraceStore& r, const JuiceWriter::EventDone& d) {
            eventDone(r, d);
          });
    } catch (std::exception const& e) {
      throw cms::Exception("Configuration") << "MkFitJuiceWriter: " << e.what();
    }
#ifdef MKFIT_TRACE
    if (mkfit::trace_sink())
      throw cms::Exception("Configuration") << "MkFitJuiceWriter: another mkFit trace sink is registered";
    mkfit::set_trace_sink([this](const mkfit::TraceStore& s, const mkfit::TraceEventInfo& i) { writer_->write(s, i); });
#endif
    iAR.watchPostEvent(this, &MkFitJuiceWriter::postEvent);
    iAR.watchPostEndJob(this, &MkFitJuiceWriter::finish);
    edm::LogInfo("MkFitJuiceWriter") << "writing " << (options_.trace ? "the mkFit trace and the dump" : "the dump")
                                     << " to " << fileName_ << " (compression " << options_.compression
                                     << ", pages up to " << options_.maxUnzippedPageSize << " B, " << options_.threads
                                     << " writer threads)";
  }

  MkFitJuiceWriter::~MkFitJuiceWriter() {
    try {
      finish();
    } catch (std::exception const& e) {
      edm::LogError("MkFitJuiceWriter") << "closing " << fileName_ << ": " << e.what();
    }
  }

  void MkFitJuiceWriter::eventDone(const mkfit::TraceStore& records, const JuiceWriter::EventDone& d) {
    std::ostringstream os;
    if (printDigest_) {
      for (auto const& dg : mkfit::trace_digest::digest_store(records))
        os << digestLine(d.run, d.lumi, d.event, d.module, d.pass, dg) << "\n";
    }
    char buf[320];
    std::snprintf(buf,
                  sizeof(buf),
                  "MKFITTRACE event %u:%u:%llu %.*s pass=%d records=%zu sink_ms=%.1f write_ms=%.1f done_ms=%.1f",
                  d.run,
                  d.lumi,
                  (unsigned long long)d.event,
                  (int)d.module.size(),
                  d.module.data(),
                  d.pass,
                  d.n_records,
                  d.take_ms,
                  d.write_ms,
                  d.done_ms);
    os << buf << "\n";
    std::lock_guard<std::mutex> lock(printMutex_);
    std::cout << os.str() << std::flush;
  }

  int MkFitJuiceWriter::writeTruth(const JuiceTruthTables& truth) {
    if (!writer_)
      throw cms::Exception("LogicError") << "MkFitJuiceWriter: the file is not open";
    return writer_->writeTruth(truth);
  }

  int MkFitJuiceWriter::writeInputs(const JuiceInputTables& inputs, bool* geomWritten) {
    if (!writer_)
      throw cms::Exception("LogicError") << "MkFitJuiceWriter: the file is not open";
    std::vector<JuiceWriter::HitPositions> positions;
    const int pass = writer_->writeInputs(inputs, geomWritten, &positions);
    std::ostringstream os;
    for (const auto& p : positions) {
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "MKFITJUICE hitpos %u:%u:%llu %s %s pass=%d tracks=%lld hits=%lld hash=%016llx",
                    inputs.run,
                    inputs.lumi,
                    inputs.event,
                    inputs.module.c_str(),
                    p.table.c_str(),
                    p.pass,
                    p.n_tracks,
                    p.n_hits,
                    (unsigned long long)p.hash);
      os << buf << "\n";
    }
    std::lock_guard<std::mutex> lock(printMutex_);
    std::cout << os.str() << std::flush;
    return pass;
  }

  int MkFitJuiceWriter::writeHitOrigin(const JuiceHitOriginTables& origin) {
    if (!writer_)
      throw cms::Exception("LogicError") << "MkFitJuiceWriter: the file is not open";
    return writer_->writeHitOrigin(origin);
  }

  void MkFitJuiceWriter::postEvent(edm::StreamContext const& sc) {
    if (!writer_)
      return;
    try {
      writer_->endEvent(sc.eventID().run(), sc.eventID().luminosityBlock(), sc.eventID().event());
    } catch (std::exception const& e) {
      throw cms::Exception("LogicError") << "MkFitJuiceWriter: " << e.what();
    }
  }

  void MkFitJuiceWriter::finish() {
    if (!writer_)
      return;
#ifdef MKFIT_TRACE
    mkfit::set_trace_sink(nullptr);
#endif
    writer_->close();
    edm::LogInfo("MkFitJuiceWriter") << "wrote " << (options_.trace ? "the mkFit trace and the dump" : "the dump")
                                     << " to " << fileName_ << " (" << writer_->nEventsWritten() << " traced events)";
    writer_.reset();
  }

  void MkFitJuiceWriter::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.addUntracked<std::string>("fileName", "mkfit-trace.root")
        ->setComment("the ROOT file of the RNTuples: the dump, and in a trace build the trace");
    desc.addUntracked<bool>("printDigest", false)
        ->setComment("print a digest line per event and record vector, computed from the store in memory");
    desc.addUntracked<int>("compression", 501)
        ->setComment("ROOT compression setting, 100 * algorithm + level; 501 is zstd at level 1, 505 ROOT's default");
    desc.addUntracked<unsigned int>("maxPageSize", 4 * 1024 * 1024)
        ->setComment("the size in bytes up to which an uncompressed RNTuple page grows; ROOT's default is 1 MiB");
    desc.addUntracked<int>("writerThreads", 4)
        ->setComment("threads that write the trace in the background; 0 writes in the producer's call");
    descriptions.add("MkFitJuiceWriter", desc);
  }

}  // namespace juice

using juice::MkFitJuiceWriter;
DEFINE_FWK_SERVICE(MkFitJuiceWriter);
