# CmsJuice

mkFit's view of CMSSW events, extracted in a cmsRun job into an event file that the mkFit standalone reads, and a
looper that re-runs an event with edited mkFit configuration. The event file holds the hits, seeds, beam spot,
geometry, sim tracks and truth tables of each event. In a build with `-DMKFIT_TRACE` it also holds mkFit's v2p2
trace, the seven `Tr*` record vectors of the search.

CmsJuice is a CMSSW subsystem kept outside CMSSW, in mkFit-external next to the standalone's `RecoTracker/` overlay.
To build it in a scram area, link its packages into `src/`, with `$EXT` the mkFit-external checkout:

```
mkdir -p $CMSSW_BASE/src/CmsJuice
ln -s $EXT/CmsJuice/Trace $EXT/CmsJuice/MkFit $CMSSW_BASE/src/CmsJuice/
cd $CMSSW_BASE/src && scram b -j 8
```

Link `CmsJuice/Looper` as well only in an area with the changes to CMSSW it needs (below). Link the packages, do not
copy or clone them: the mkFit standalone takes `CmsJuice/Trace` from this checkout, and the area must use the same
headers. The standalone itself needs no link.

## Requirements

`RecoTracker/MkFitCore` with the trace store (`interface/Trace.h`) and mkFit's curvilinear `TrackState`, as on
the branch `v2p2-bench-trace` of https://github.com/trackreco/cmssw. For the trace, build `RecoTracker/MkFitCore`,
`RecoTracker/MkFitCMS`, `RecoTracker/MkFit` and CmsJuice with `USER_CXXFLAGS=-DMKFIT_TRACE`.

## The package `CmsJuice/MkFit`

| module | writes |
|---|---|
| `MkFitJuiceWriter` (service) | one ROOT file of RNTuples per job, from the tables the modules below give it; in a trace build also the trace of every `MkFitProducer` |
| `MkFitJuiceInputs` | the hits, the beam spot, the dead bins, the geometry, and the seeds as `MkFitProducer` receives them (`InputSeeds`) |
| `MkFitJuiceTruthTP` | truth source "tp": TrackingParticles and their cluster association |
| `MkFitJuiceTruthNtuple` | truth source "ntuple": what the tracking ntuple and `writeMemoryFile` give, made in memory |
| `MkFitJuiceTruthSim` | truth sources "sim" and "simanc": from SimTracks, PSimHits and the digi-sim links |
| `MkFitJuiceHitOrigin` | the origin of each hit's charge: own ionisation, secondaries, pileup |
| `MkFitJuiceCrossingFrame*` | helpers that make the pileup's sim hits available from a replay of the mixing |
| `mkFitTraceDigest` (binary) | a digest of the trace in a file, to compare it with the in-memory one |

The layout of the file, RNTuple by RNTuple, is described in `MkFit/interface/JuiceWriter.h`. The standalone reads
it with `RdfTrace/TraceFile`, which is on the branch `fwff-bench` of https://github.com/osschar/mkFit-external and not
yet on `v2p2-bench-trace`.

## The package `CmsJuice/Looper`

An `EDLooper` that re-runs one event of a cmsRun job with edited mkFit configuration, as the Fireworks
full-framework mode did, scripted (`edits`) or interactively (`controlDir`, client `scripts/fwffLooperCtl.py`):
`FWFFMkFitLooper`, the digest of mkFit's output per event `MkFitOutputDigest`, and the service `MkFitV2p2Knobs`.
`python/customizeFWFFLooper.py` attaches them; its docstring is the usage. It builds with the CMSSW of
`v2p2-bench-trace`. Three changes to CMSSW, all on the branch `fwff-bench` of https://github.com/osschar/cmssw, make it
complete:

- three fixes in `FWCore/Framework` for rebuilding a module in a looper. Without them, set
  `process.options.wantSummary = False` (after a rebuild the end-of-job summary reads freed memory), a replaced
  module gets no `endStream` and no `endJob`, and an `@alpaka` module cannot be rebuilt;
- the iteration configuration in a record of its own, `MkFitIterationConfigRecord` (`RecoTracker/MkFit`), which the
  looper finds by name and resets after a JSON edit. Without it the looper resets `TrackerRecoGeometryRecord`, which
  also makes the tracker reco geometry, mkFit's and LST's, again: about 0.8 s more per JSON edit at the phase-2 HLT;
- mkFit's V2p2 knobs by name (`RecoTracker/MkFitCore/interface/V2p2Knobs.h`), settable in a build with
  `USER_CXXFLAGS=-DMKFIT_V2P2_MUTABLE`. Without the header, knob edits are refused.

## History

`CmsJuice/MkFit` was `MkFitFWFF/Trace` and `CmsJuice/Looper` was `MkFitFWFF/Looper`, on the branches `fwff-tracing`
and `fwff-bench` of osschar/cmssw (2026-11-23 to 2026-12-18). On 2026-12-18 they moved, with their commits (14 and 9),
to a repository of their own, https://github.com/osschar/CmsJuice, and `CmsJuice/Trace` was split off MkFitCore's
trace store. On 2026-12-19 CmsJuice moved into mkFit-external, from osschar/CmsJuice 9bbc691, which keeps its
history.
