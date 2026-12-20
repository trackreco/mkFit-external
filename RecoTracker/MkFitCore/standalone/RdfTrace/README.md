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

The event file of CmsJuice (`CmsJuice/README.md` says what it holds, `CmsJuice/MkFit/interface/JuiceWriter.h` its
layout field by field) is read in two parts. `../EventFile/EventFile.{h,cc}`, in every build with ROOT, reads
everything but the trace's records: the events (`Events`, or `Inputs` in a file without a trace), `Seeds` and `Tracks`,
the truth by source, the hits and inputs, the input seeds, the output tracks (`OutputTracks`), the module settings
(`ModuleConfig`), the geometry and the hit origin. `TraceFile.{h,cc}`, in trace builds, reads the records and writes
the layout from the standalone, apart from the tables named below. A change of JuiceWriter's layout must be made in
the two parts too. `event_file_truth_sources()` lists a file's truth sources and `event_file_load()` reads one by
name (default "tp"); `s.TraceReadFile()`, `s.TraceHitOriginReport()` and `s.TraceCompareFile()` take the source as an
argument of an overload. `s.TraceTruthCompare()` compares a source with the truth of a sample's event of the same
physics event (`TraceTruthCompare.{h,cc}`). `s.EventFileRead(fname, truth_source, module, allow_other_geometry)`, in
every build with ROOT, loads each event of a file (of one module, or of all) into an `Event`, without the records, and
prints one line per event. `event_file_load()` refuses an event whose `Inputs` name another geometry than the job's,
unless told to allow it; the trace tools allow it, and `s.TraceReadFile()` prints whether the geometries are the same.

Every reading call first checks the file's `Format` entry and refuses a file without it, or with another version or
hit-index convention. A hit index in the file is the hit's position in the `Hits` row of its layer, event and module,
so a loaded `Event` has one hit vector per layer in the order of `Hits`, as a standalone sample has it. `Hits.idx`
keeps the hit's index in CMSSW, the index of its cluster in its cluster collection. `TraceCompare`, `TraceTruthCompare`
and `TraceHitOrigin` take a file hit's CMSSW index from there as its key when they match it to a sample's hit.

- `event_file_events()` reads `Events`; `trace_file_load()` fills one
  `TraceStore` per row with that event's records and checks every record's key
  and the counts. `event_file_load()` reads the tracks and the truth.
  `TraceFileWriter` writes the same layout from the standalone
  (`trace_file_extras_of()` gives a standalone `Event`'s tracks and truth),
  with one more column in `Tracks`, `seed_idx`, each track's seed: the
  standalone's seed labels are sim tracks, not unique. It does not write
  `InputSeeds`, `OutputTracks`, `ModuleConfig`, a named truth source, or the
  `Inputs` fields `eoh_label`, `bs_label`, `bsp_label` and `bsp_*`.
- `s.TraceReadFile()` makes an `Event` per row (evtID 1, 2, ... in file order;
  the keys go to the log), writes the digest of the loaded records with
  `digest_fname` (MKFITTRACE lines, the format of CmsJuice's
  `mkFitTraceDigest`, so the two compare with `diff`), gives each `Event` its
  tracks and truth (`event_file_set_event()`), and runs
  `RunBasicSeedCandCheck()`, `RunSimTrackEfficiency()` and the two stage-2
  checks. The `Event` gets `seedTracks_` (the cleaned seeds) and one iteration
  record (`Event::iterations_`, index 0: the cleaned seeds, the output tracks as
  its final tracks, each with its seed by `seed_idx` or by label) from `Seeds`
  and `Tracks`, the beam spot from `Inputs`, and `layerHits_` (the hits of
  `Hits`, each layer's in the order of its row) and `simHitsInfo_` from `Hits`.
  With truth, each `mcHitID` points at the hit's truth, `simTracks_` are set,
  the records get their truth through `apply_trace_truth()` of `CmsJuice/Trace`,
  and `build_trace_maps_etc()` runs, as after `Shell::ProcessEventStd()`;
  `digest_truth_fname` gets the digest after that. Without truth only the index
  maps and the seed maps (`trSeeds_`, `trSeedIdxByMeta_`, `trMetaBySeed_`) are
  built and the records stay as loaded. Metas loaded with `iteration` -1 get 0.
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
  standalone, after the event); with truth, `event_file_set_event()` gives them
  back (`apply_trace_truth()`, `build_trace_maps_etc()`). A file
  without the truth lacks the sim tracks as well. `AnRun` checks what the events carry (`AnRun::Content_e`: seed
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
