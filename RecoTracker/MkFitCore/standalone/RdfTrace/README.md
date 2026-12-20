# RdfTrace: tracing the v2p2 search

The v2p2 finder records what each candidate did, layer by layer, into the
`Event`. RDataFrame reads it back, one entry per event.

## Turn it on

In the build directory's `Makefile.config`:

    EVENT_RDF_TRACE := 1

This sets `MKFIT_TRACE`, `WITH_ROOT`, `WITH_REVE` and `TBB_DEBUG`. With
`TBB_DEBUG` the TBB loops run serially, so an event is traced on one thread.
Parallelism comes from several events in flight.

Only the v2p2 path records anything: run with `--build-mimi --build-mimi-v2p2`.
V1 and V2 run fine in a trace build, but their trace is empty.

## Where it is written

| core file | records |
|---|---|
| `MkBuilder.cc`, `trace_begin_v2p2_search()` | at the start of each v2p2 search: a meta per seed (once), a stage, the root state |
| `MkFinderV2p2.cc` | `TrLayerSearch`, `TrHitMatch`, the new `TrCandState`s after each layer |
| `MkFinderV2p2Structures.cc` | `TrKalmanUpdate` |
| `MkFinderV2p2-BkFit.cc` | the backward fit's stage and states, `TrBkFitUpdate` |
| `TrackStructures.h` | `CombCandidate::m_trace_meta_id`, which ties a seed's candidates to their meta across stages |

All under `#ifdef MKFIT_TRACE`. Core calls the `trace_*()` methods of
`TraceStore` (`CmsJuice/Trace/interface/TraceStore.h` of this repository, which MkFitCore reaches
through its own `interface/Trace.h`, together with the trace sink), from
which the standalone `Event` derives; MkFitCore's `src/TraceFill.h` fills records from core
state (`fill_layer()`, `fill_window()`, `fill_bins()`, `make_hitmatch()`). The
event number, seed labels and sim truth the hooks record come from the store's
virtual `tr_event_id()`, `tr_seed_label()`, `tr_mc_match()` and
`tr_mc_track_id()`, which `Event` implements from its sim information.

## Where it lands

`TraceStore` members, and so members of `Event`, cleared per event in
`Event::reset()`:

| member | one per | links |
|---|---|---|
| `trCandMetas_` | seed's candidate family | `iteration` (the record, `Event::iterations_`), `seed` (into the record's seeds; `trSeedIdxByMeta_` gives its index in `trSeeds_`), `global_seed` (the seed's label, see Traps), `stage_ids[3]` |
| `trCandStages_` | stage of a family | `stage` 0 forward search, 1 backward fit, 2 backward search; `root_state_id`, `final_state_id`, `parent_stage_id` |
| `trCandStates_` | candidate state at a layer | `parent_id` (the tree), `meta_id`, `stage_id`, `layer` |
| `trLayerSearches_` | search of one layer from one state | `state_id`; windows, bin ranges, mini-propagator ends |
| `trHitMatches_` | hit scanned | `state_id`, `search_id` |
| `trKalmanUpdates_` | Kalman update tried | `hit_match_id`, `state_id_in`, `state_id_out` (-1 if not accepted) |
| `trBkFitUpdates_` | hit of the backward fit | `state_id_in`, `state_id_out`; a chain, not a tree |

Accessors `tr_candmeta(i)`, `tr_candstate(i)`, ... are in
`CmsJuice/Trace/interface/TraceStore.h` of this repository, the record types in
`TraceRecords.h` next to it, which `DataFormats/RntStructs.h` includes;
dictionary in `DataFormats/RootDFs_LinkDef.h`. The trace digest
(`Shell::TraceDigest()`, the trace-file loader) is
`CmsJuice/Trace/interface/TraceDigest.h`, the one cmsRun's writer and
`mkFitTraceDigest` use too.

## Reading it

| file | what |
|---|---|
| `RdfSources.{h,cc}` | `MakeEventDF()`: one RDF entry per `Event` |
| `AnRunEvMap.h` | projects an `Event`'s vectors into `RVec` columns |
| `AnRun.{h,cc}` | the canned analyses: `RunBasicSeedCandCheck()`, duplicate checks, T5s into pixels, stage-2 root-state checks |
| `AnRun-SimEff.cc` | `RunSimTrackEfficiency()` |
| `CanvasGroup.{h,cc}` | groups of histograms drawn and written together |
| `RdfVectorSource.{h,cc}` | one RDF entry per vector element. Not used by the current path; kept as a working example of a custom `RDataSource` |

Probes that read these records event by event: `RecoTracker/MkFitCMS/standalone/Probe/`.

## Drivers, in the shell (`--shell`)

| call | does |
|---|---|
| `s.TraceFwdSearch(n_ev, prefix, n_thr)` | outward forward search on the iteration's seeds, then `AnRun`. The events stay reachable as `ar.m_ev_vec` |
| `s.ProcessEventStd()` | one event, standard search, traced |
| `s.TraceDigest(n_ev, fname, prefix, n_thr)` | as `TraceFwdSearch()`, and writes to `fname` a digest of each event's trace: per record vector its size and a hash of its contents (`TraceDigest.h`). Two builds traced the same events identically when the files are equal. `AnRun` runs only with a prefix |
| `s.LoopNEventsHlt(n)`, `s.ProcessEventHlt()`, `s.RunLSTintoPix()` | inward search of LST T5 seeds into the pixels (`Shell-LST.cc`) |
| `s.TraceVectorSource()`, `s.TraceEventSource()` | smoke tests of the two RDF sources |
| `s.TraceReadFile(fname, digest_fname, prefix)` | loads a trace file (below), one `Event` per traced event, and runs `AnRun` |
| `s.TraceWriteFile(n_ev, fname, digest_fname, prefix, content_mask, n_thr)` | as `TraceDigest()`, and writes the trace into a trace file |

Example:

    ./mkFit --input-file <sample.bin> --geom CMS-phase2 --seed-input cmssw \
      --build-mimi --build-mimi-v2p2 --num-iters-cmssw 1 --num-events 10 --shell \
      --shell-command 's.TraceFwdSearch(10, "fwd", 4)'

## Trace files: a trace from cmsRun

`TraceFile.{h,cc}` read and write the layout of CmsJuice's `MkFit` package
(`JuiceWriter`, the cmsRun service `MkFitJuiceWriter`): one RNTuple per
record type, named as the record, a row per record with the fields `run`,
`lumi`, `event`, `module`, `pass` and the record as `rec`, in store order; and
the RNTuple `Events`, one row per traced event (the five keys, `n_seeds_in`,
`n_seeds`, `n_tracks`, the record counts `n_TrCandMeta` ..., `out_labels`).
The layout is CMSSW's; a change there must be made here too.

Since 2026-11-24 a file also has the RNTuples `Seeds` and `Tracks` (the seeds
after cleaning, which `TrCandMeta::seed` indexes, and the output tracks, a row
per track: `idx`, `label`, `state`, `chi2`, `score`, `status`, `n_found`,
`hit_lyr`, `hit_idx`) and, when the writing job had truth, `TruthHits` (a row
per layer: the hits with a sim track and that track), `SimTracks` (the sim
tracks, as `Seeds`) and `TruthSeeds` (a row per input seed: its sim track by
the writer's association). In cmsRun the module `MkFitJuiceTruthTP` makes the
truth as the tracking ntuple and `writeMemoryFile` do (CMSSW's
`CmsJuice/MkFit/plugins/MkFitJuiceTruthTP.cc` says how, and where it differs).
The truth has passes of its own, matched to the records' by the key.

Since 2026-11-26 the truth is a named source. The tables above are the source
"tp". Any other source has `TruthHits_<source>`, `SimTracks_<source>` and
`TruthSeeds_<source>` (the same fields, and the input seeds' hits as `hit_lyr`,
`hit_idx`), and `SimHitStates_<source>` (per hit the sim hit the source chose:
`Event::simHitStates_`, and the state at it, `Event::simTrackStates_`). In
cmsRun the module `MkFitJuiceTruthNtuple` writes the source "ntuple": what the
tracking ntuple and `writeMemoryFile` give a sample, made in memory.
`trace_file_truth_sources()` lists a file's sources; `trace_file_load_extras()`
reads one by name (default "tp"); `s.TraceReadFile()`,
`s.TraceHitOriginReport()` and `s.TraceCompareFile()` take it as an argument of
an overload. `s.TraceTruthCompare()` compares a source with the truth of a
sample's event of the same physics event (`TraceTruthCompare.{h,cc}`).

- `trace_file_events()` reads `Events`; `trace_file_load()` fills one
  `TraceStore` per row with that event's records and checks every record's key
  and the counts. `trace_file_load_extras()` reads the tracks and the truth.
  `TraceFileWriter` writes the same layout from the standalone
  (`trace_file_extras_of()` gives a standalone `Event`'s tracks and truth),
  with one more column in `Tracks`, `seed_idx`, each track's seed: the
  standalone's seed labels are sim tracks, not unique.
- `s.TraceReadFile()` makes an `Event` per row (evtID 1, 2, ... in file order;
  the keys go to the log), writes the digest of the loaded records with
  `digest_fname` (MKFITTRACE lines, the format of CMSSW's `mkFitTraceDigest`, so
  the two compare with `diff`), gives each `Event` its tracks and truth
  (`trace_file_set_event()`), and runs `RunBasicSeedCandCheck()`,
  `RunSimTrackEfficiency()` and the two stage-2 checks. With truth, the
  `Event`'s `layerHits_` (one `Hit` per index of a layer, no position, its
  `mcHitID` pointing at its truth), `simHitsInfo_`, `simTracks_`, `seedTracks_`
  (the cleaned seeds) and one iteration record (`Event::iterations_`, index 0:
  the cleaned seeds, the output tracks as its final tracks, each with its seed
  by `seed_idx` or by label) are set, the records get their truth through
  `apply_trace_truth()` of `CmsJuice/Trace`, and `build_trace_maps_etc()` runs,
  as after `Shell::ProcessEventStd()`; `digest_truth_fname` gets the digest
  after that. Without truth only the index maps and the seed maps
  (`trSeeds_`, `trSeedIdxByMeta_`, `trMetaBySeed_`) are built and the records
  stay as loaded. Metas loaded with `iteration` -1 (files from before the
  field) get 0. In cmsRun a layer's hit index is the cluster's index
  in its whole cluster collection, so the layers of the one PU200 event hold
  5.15 million `Hit`s in all for 344 thousand hits (about 250 MB).
- Build: the records are read through `libMkFitRootDataFormats`'s
  dictionaries, so the build must have the writer's record layout. The CMSSW
  trace build has neither `MKFIT_TRACE_KALMAN_DEBUG` nor
  `MKFIT_TRACE_PROP_COMPARE`: read its files with a build that has neither.
- Run without a sample, the geometry is enough:

      ./mkFit --geom CMS-phase2 --shell --shell-command 'gROOT->SetBatch(kTRUE)' \
        --shell-command 's.TraceReadFile("trace.root", "digest.txt", "an-trace")'

- What the records of a file from cmsRun lack: sim truth (`mc_match` false,
  `sim` -1, `mc_track_id` -2), `TrCandMeta::event` (-1; the key fields have it)
  and `TrCandState::search_id` (set by `build_trace_maps_etc()` in the
  standalone, after the event); the truth tables give them back. A file written
  before the tracks and the truth existed lacks the seed tracks, hits and sim
  tracks as well. `AnRun` checks what the events carry (`AnRun::Content_e`: seed
  tracks, sim truth), skips what needs a missing part and says so in the log;
  the rest runs. `SetContentMask(0)` makes it treat events of the standalone the
  same way.

| analysis | needs | without seed tracks and sim truth |
|---|---|---|
| `RunBasicSeedCandCheck()` | seed tracks (seed pT, eta, hits), truth (good-hit fractions) | canvas `seeds` not made |
| `RunSimTrackEfficiency()` | truth | skipped (canvas `simeff`) |
| `Run_Stage2_RootState_QualityCheck()` | records; truth and seeds for the seed plots | `has_nan`, `s2_layer`, `s2_r`, `s2_z`, `s2_rz` and the summaries |
| `Run_Stage2_RootState_Covariance_Check()` | records; truth and seeds for the `_vs_gf`, `_vs_eta`, `_vs_pt` plots | the six `h_log10_cov_*_all` and the summary |
| `RunMetaVsSeedDuplicateCheck()` | seed tracks | skipped |
| `Run_T5_vs_pT5_AsSeeds_DuplicateCount()`, `Run_T5s_into_Pix()` | truth and seed tracks | skipped |
| `RunOldVecBased()` (one `Event`) | truth for `SeedIntoLay3`, `SeedIntoLay2`, `good_frac_by_meta` | those three skipped |

## Traps

- Ids can be -1, and the `tr_*()` accessors do not check. Test before indexing.
- `search_id` is per event: key a map on `(event, search_id)`.
- `TrHitMatch::layer` is the layer searched; the `TrCandState` it points to sits
  on the previous layer.
- `trCandStates_` holds all stages: filter on the stage.
- Iterations share the per-event vectors; `TrCandMeta::iteration` and
  `TrCandStage::iteration_idx` name the record (`meta_iter` in the dataframe).
- Seeds: `TrCandMeta::seed` indexes its record's seeds.
  `Event::build_trace_maps_etc()` concatenates the records' seeds into
  `trSeeds_` and gives each meta's index into it in `trSeedIdxByMeta_`; gather
  seed columns by that index. Seed truth per meta is in `trSIFHforSeedByMeta_`,
  the truth of the meta's track in `trSIFHforCandByMeta_`.
  `TrCandMeta::global_seed` holds the seed's label, not an index: it equals the
  index in `seedTracks_` only after `relabelSeedTracksSequentially()`, and the
  per-iteration copy keeps no other link to `seedTracks_`.
- `fail` is 0 on every backward-fit record, because `getS` has no bracket. It
  does not mean the fit did not fail.

Not to be confused with `RntDumper/`, the older TTree dumper for V2's hit
selection.
