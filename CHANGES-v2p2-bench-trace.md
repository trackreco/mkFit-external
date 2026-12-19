# Changes on the branches `v2p2-bench-trace`

The branches `v2p2-bench-trace` of trackreco/cmssw and trackreco/mkFit-external go together: always update both. The
[README](README.md#the-branches-v2p2-bench-trace) has the build recipe and the timing scans.

## History

- **10 December.** Started from trackreco/cmssw#208 and trackreco/mkFit-external#16 (v2p2 with curvilinear track
  errors).
  - The duplicate cleaners compare tracks of the same simulated particle. In the standalone they never did, so it
    reported more duplicates than CMSSW.
  - quality-val matches each track to its own seed. Before, it used another track's seed for most tracks.
  - `make` downloads the geometry file this code reads.
- **13 December.** Added the timing tools: `mkFit --benchmark-output` and `Bench/`. Fixed v2p2's thread scaling in
  standalone builds: debugging counters that all threads shared capped it at about 6 times on 64 threads; it is 17
  times now. v2p2 thread numbers from earlier standalone builds are not valid.
- **14 December.** Three calculations in MkFitCore were done in double precision by mistake; they are float now,
  with the same results. The build recipe is simpler: no `git cms-merge-topic`, and updates with `git pull`.
- **16 December.** Added the pixel pitch to the module shapes, and a geometry file format, 6, that stores it; format 5
  is still read. `make` downloads a new D121 dump, `CMS-phase2.bin-v9-Run4D121`, in format 6 and with the material of
  CMSSW_20_1_0_pre6; a build directory from before switches to it at the next `make`. The material moved the results:
  on 100 events, with the MTV rule, the pT resolution was about 20 % better than with the old dump, v8, at about the
  same efficiency. The timings in `Bench/RESULTS-2026-12.md` are with v8. Pixel hits carry their cluster charge
  per cm of sensor thickness, in the hit's 8-bit charge slot, for the seeder's merged-cluster tag; it changes no
  track.
- **17 December.** A build with `MPT_SIZE=1` compiles without editing `Makefile.config`. The probes and the trace
  analyses read the tracks after the duplicate cleaner; most of them read the tracks before it since 10 December. The
  efficiency of the trace analyses and of `probe_eff` counts only charged sim tracks, as MTV does, and the trace
  analyses take an event's seeds from the trace, not from the shell's worker slot.
- **18 December.** The shell keeps a record of each iteration it runs: the seeds given to mkFit; the tracks after the
  forward search, the backward fit and the backward search, one per seed; the decisions of the filters, of the
  backward-search gate and of the duplicate cleaner, one entry per seed; and the final tracks with each one's seed.
  quality-val in the shell, the probes and the trace analyses read the final tracks from it. The shell's quality-val
  therefore no longer counts the duplicates the cleaner removes, and its numbers are lower than before. `mkFit`
  without `--shell` is unchanged, and its quality-val still counts the tracks before the duplicate cleaner. The trace's
  efficiency takes each track's own seed; before, it took the first seed with the track's label, which a particle's
  seeds share. In CMSSW nothing changes: the duplicate cleaners are registered with their marking step, and the
  filters can report their decision per seed.

  The trace's records, their store and the trace digest moved to `CmsJuice/Trace`, a header-only package of the CMSSW
  subsystem `CmsJuice/`, which is now part of this repository; CmsJuice also holds the cmsRun writer of the event and
  trace files and a looper that re-runs an event with edited mkFit configuration. The standalone takes `CmsJuice/Trace`
  from this checkout. A CMSSW build with the trace links CmsJuice's packages into its src (`CmsJuice/README.md`).
  MkFitCore writes the trace through a `TraceStore`; in CMSSW, `MkFitProducer` hands each event's trace to a trace sink
  when one is registered. A CMSSW build without the trace does not need CmsJuice, and nothing in it changes.

## Commits

trackreco/cmssw, on top of #208 (4bd6e69):
- ab6e33a duplicate cleaners compare tracks whatever their labels
- 6356fe7 v2p2's counters go into the per-event trace record (needs mkFit-external aa46d97)
- 1e77003 three float expressions computed in float
- 7c6da99 module shapes carry the pixel pitch
- 4cba34d geometry file format 6, with the pitch
- 590c299 pixel hits carry their cluster charge; the strip charge accessors are named for strips
- c8742c6 each duplicate cleaner is registered with its marking step
- c2913fd the filters report their decision per seed; the best candidates' repack after the backward search in a pass
  of its own; the export of the best candidates into one slot per seed
- 918c3384454 the v2p2 trace is written through a `TraceStore`, with its records from `CmsJuice/Trace` (needs
  mkFit-external 7b20ce4 and 6a08efa)
- 6bd3878db25 `MkFitProducer` hands each event's trace to a trace sink, when one is registered

trackreco/mkFit-external, on top of #16 (038cfed):
- cb988ac quality-val finds each track's seed through a link recorded at the export
- e480dd2 `make` fetches the format-5 phase-2 geometry
- 4915991 README section on these branches
- 89fc791 `mkFit --benchmark-output`
- b12aee7 `Bench/`: `bench-scan.sh`, `bench-summary.py`
- aa46d97 the counters as a per-event trace record (needs cmssw 6356fe7)
- 6b91d72 `bench-plots.py`
- 1291942 events in flight over 1000 events, repeated runs
- 7f8830c plot styles, `--bench-root`, `--bench-html`
- 606bc8e the phase in a run's file names
- 30a8a63 runs with other seeds per task kept apart
- 409e253 README: simpler recipe, a change log, the results of December 2026
- 0324d02 README: the change log as a dated history
- d204314 `make` fetches the format-6 phase-2 geometry, v9
- e9895ed the layer dump prints a hit's pixel or strip charge
- 354f6c5 no `-Werror=array-bounds` at `MPT_SIZE=1`
- a80941e the probes and the trace analyses read the tracks after the duplicate cleaner
- 62ad1fc the trace analyses' seeds from the trace, the stage-2 index guarded, charged sim tracks in the efficiency
- bf37628 the shell records each iteration: seeds, the tracks of each stage, the decisions, the final tracks (needs
  cmssw c8742c6 and c2913fd)
- 30780ae quality-val in the shell, the probes and the trace analyses read the iteration records
- bcfa6d8 the trace's efficiency takes each track's own seed
- 7b20ce4 `CmsJuice/`: the trace's records and digest, the cmsRun writer of the event and trace files, the looper; from
  osschar/CmsJuice 9bbc691
- 6a08efa `Event` derives from `TraceStore`; the trace's records and digest from `CmsJuice/Trace` (needs cmssw
  918c3384454)
- f24b0e8 the trace records in a header of their own, `CmsJuice/Trace/interface/TraceRecords.h`
