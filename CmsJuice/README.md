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

## Writing an event file

`MkFit/python/customizeJuice.py` attaches the writer and the modules that fill the file to a cmsRun job; its
docstring lists the options. For example, in the offline reconstruction of the phase-2 RAW files, every truth source,
the origin of the hits' charge and the pileup's mixing replayed in the job:

```
from CmsJuice.MkFit.customizeJuice import customizeJuice
process = customizeJuice(process, 'juice.root', truth = ['tp', 'ntuple', 'sim'], origin = True,
                         pileup = 'playback', playbackLFNs = 'pu-lfns.txt')
```

The inputs alone (`customizeJuice(process, 'juice.root')`) need no simulation. At the HLT the modules record
`hltInitialStepTrackCandidatesMkFit` when the process has it. In a build with `-DMKFIT_TRACE`
the file also gets the trace of every `MkFitProducer`.

## What the file holds

One ROOT file of RNTuples per job, each keyed by run, lumi, event, the `MkFitProducer`'s label and a pass (repeats of
an event, as in a looper):

- **mkFit's inputs** (`MkFitJuiceInputs`, no simulation needed): `Hits` (per layer, each hit as mkFit has it, with
  its index in CMSSW, the CMSSW DetId, the packed charge `charge_slot` and the cluster's spans), `Inputs` (the beam
  spot, the dead bins, the geometry's md5 and stamp), `Geometry` (the job's `TrackerInfo` as `write_bin_file()` writes
  it, once per md5), `InputSeeds` (the seeds as `MkFitProducer` receives them, before its seed cleaning),
  `OutputTracks` (the producer's output tracks, after its duplicate cleaner) and `ModuleConfig` (the producer's
  settings, once per label);
- **the truth**, by source: "tp" in `TruthHits`, `SimTracks`, `TruthSeeds`; any other source in the same tables with
  the suffix `_<source>`, plus `SimHitStates_<source>` and, for "sim", `SimTrackMap_<source>`;
- **the origin of each hit's charge** (`MkFitJuiceHitOrigin`): `TruthHitOrigin`;
- **in a trace build, the trace**: one RNTuple per record type (`TrCandMeta` ... `TrBkFitUpdate`), `Events`, and the
  cleaned seeds and output tracks, `Seeds` and `Tracks`.

The file starts with `Format`, one entry: the version of the layout and what a hit index in the file is. A hit's
index is its position in the `Hits` row of its layer, event and module, so each layer's hits are numbered from 0 in
the order of `Hits`; `Hits.idx` keeps the hit's index in CMSSW, the index of its cluster in the pixel or
outer-tracker cluster collection. The modules give the writer CMSSW's indices, and the writer maps every hit index of
the file when it writes it: those of the tracks (`Seeds`, `Tracks`, `SimTracks*`, `InputSeeds`, `OutputTracks`,
`TruthSeeds_<source>`), of the truth and hit-origin tables, and of the trace's hit matches and backward-fit updates.
A table of an event that comes before `MkFitJuiceInputs` gives the event's hits waits in the writer until then, so a
job that writes the truth, the hit origin or the trace must write the inputs too; otherwise the job fails at the end
of the event. A reader refuses a file without `Format`.

The layout, field by field, is in `MkFit/interface/JuiceWriter.h`; it is the one description, kept with the code that
writes it.

## Reading it in the standalone

`RecoTracker/MkFitCore/standalone/EventFile/EventFile`, compiled in every standalone build with ROOT, reads the file
into the standalone's `Event`s, one per event: the entries of `Events` in a file with a trace, else those of `Inputs`.
Each `Event` gets the hits, one vector per layer in the order of `Hits`, as a standalone sample has them, the beam spot
and the truth of a chosen source. A file with a trace gives it the cleaned seeds (`Seeds`) and one iteration record,
with mkFit's tracks of the trace (`Tracks`) as the record's final tracks; a file without a trace gives it the input
seeds (`InputSeeds`). The output tracks (`OutputTracks`) and the module's settings (`ModuleConfig`) are read when the
file has them. A module label selects the events of one `MkFitProducer`. An event made with another geometry than the
job's is refused unless the caller allows it. `Shell::EventFileRead()` prints a line per event.

`RecoTracker/MkFitCore/standalone/RdfTrace/TraceFile`, in trace builds, adds the trace's records to the same `Event`s;
`Shell::TraceReadFile()` loads a file and runs `AnRun` over it, and `TraceCompare`, `TraceTruthCompare` and
`TraceHitOrigin` compare a file with the standalone and report on the truth; they key a file's hits by the CMSSW index
in `Hits.idx` when they match them to a standalone sample's hits. `RdfTrace/README.md`, section "Trace files", has the
details.

## The package `CmsJuice/MkFit`

| module | writes |
|---|---|
| `MkFitJuiceWriter` (service) | one ROOT file of RNTuples per job, from the tables the modules below give it; in a trace build also the trace of every `MkFitProducer` |
| `MkFitJuiceInputs` | the hits, the beam spot, the dead bins, the geometry, the seeds as `MkFitProducer` receives them (`InputSeeds`), the producer's output tracks (`OutputTracks`) and its settings (`ModuleConfig`) |
| `MkFitJuiceTruthTP` | truth source "tp": TrackingParticles and their cluster association |
| `MkFitJuiceTruthNtuple` | truth source "ntuple": what the tracking ntuple and `writeMemoryFile` give, made in memory |
| `MkFitJuiceTruthSim` | truth sources "sim" and "simanc": from SimTracks, PSimHits and the digi-sim links |
| `MkFitJuiceHitOrigin` | the origin of each hit's charge: own ionisation, secondaries, pileup |
| `MkFitJuiceCrossingFrame*` | helpers that make the pileup's sim hits available from a replay of the mixing |
| `mkFitTraceDigest` (binary) | a digest of the trace in a file, to compare it with the in-memory one |
| `customizeJuice` (`python/customizeJuice.py`) | attaches the writer and the modules above to a job |

## The package `CmsJuice/Looper`

An `EDLooper` that re-runs one event of a cmsRun job with edited mkFit configuration, as the Fireworks
full-framework mode did, scripted (`edits`) or interactively (`controlDir`, client `scripts/fwffLooperCtl.py`):
`FWFFMkFitLooper`, the digest of mkFit's output per event `MkFitOutputDigest`, and the service `MkFitV2p2Knobs`.
`python/customizeFWFFLooper.py` attaches them; its docstring is the usage. It builds with the CMSSW of
`v2p2-bench-trace` and uses two of its changes, and builds without them too:

- the iteration configuration in a record of its own, `MkFitIterationConfigRecord` (`RecoTracker/MkFit`), which the
  looper finds by name and resets after a JSON edit. Without it the looper resets `TrackerRecoGeometryRecord`, which
  also makes the tracker reco geometry, mkFit's and LST's, again: about 0.8 s more per JSON edit at the phase-2 HLT;
- mkFit's V2p2 knobs by name (`RecoTracker/MkFitCore/interface/V2p2Knobs.h`), settable in a build with
  `USER_CXXFLAGS=-DMKFIT_V2P2_MUTABLE`. Without the header, knob edits are refused.

Three fixes in `FWCore/Framework` for rebuilding a module in a looper are on the branch `fwff-bench` of
https://github.com/osschar/cmssw, not in CMSSW. Without them, set `process.options.wantSummary = False` (after a
rebuild the end-of-job summary reads freed memory); a replaced module gets no `endStream` and no `endJob`, and an
`@alpaka` module cannot be rebuilt. Until CMSSW has the fixes, rebuild no LST module in the looper.

## History

`CmsJuice/MkFit` was `MkFitFWFF/Trace` and `CmsJuice/Looper` was `MkFitFWFF/Looper`, on the branches `fwff-tracing`
and `fwff-bench` of osschar/cmssw (2026-11-23 to 2026-12-18). On 2026-12-18 they moved, with their commits (14 and 9),
to a repository of their own, https://github.com/osschar/CmsJuice, and `CmsJuice/Trace` was split off MkFitCore's
trace store. On 2026-12-19 CmsJuice moved into mkFit-external, from osschar/CmsJuice 9bbc691, which keeps its
history.
