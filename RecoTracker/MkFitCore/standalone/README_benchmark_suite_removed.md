# The removed benchmark and validation suite

Until December 2026 the standalone had a suite of shell, ROOT and Python scripts that built mkFit, ran it on a set of
machines, plotted its time and physics performance, and published the plots on a CERN web area. It lived in four
directories of `RecoTracker/MkFitCore/standalone/`, about 7,100 lines.

It was removed because mkFit, and the way it is studied, have changed a lot since it was written. Studies of the
standalone now use the trace with its RDF analyses ([`RdfTrace/README.md`](RdfTrace/README.md)) and the probes of the
shell ([`RecoTracker/MkFitCMS/standalone/Probe/README.md`](../../MkFitCMS/standalone/Probe/README.md)), much of it with
AI assistance, and the physics performance is measured with MTV in CMSSW. The suite's physics part ran
TTreeValidation, which was removed as well. The suite also ran on machines and samples that are no longer available:
the phi1 (SNB), phi2 (KNL) and phi3 (SKL-SP) machines of the time, two Cornell hosts (lnx7188 as LNX-G, lnx4108 as
LNX-S), and phase-1 ttbar samples under `/data2`.

Its scaling measurements (threads, multiple events in flight, vector width) are still needed. This file records what
the suite was, so that a new one can start from it.

## Where to find it

- On GitHub, as it was last on `main`:
  https://github.com/trackreco/mkFit-external/tree/2ddc054af6b4058e25ed22724f582f49fd4a6792/RecoTracker/MkFitCore/standalone
  (the directories `xeon_scripts/`, `web/`, `plotting/`, `val_scripts/`).
- In a clone of this repository:
  ```
  # the commit that removed it
  C=$(git log -1 --format=%H --diff-filter=D -- RecoTracker/MkFitCore/standalone/xeon_scripts/runBenchmark.sh)
  # one file
  git show ${C}^:RecoTracker/MkFitCore/standalone/xeon_scripts/runBenchmark.sh
  # a whole directory, back into the working tree
  git checkout ${C}^ -- RecoTracker/MkFitCore/standalone/xeon_scripts
  # the README of that time: Section 5 described how to run the suite and read its plots,
  # Section 10.ii.b the SSH setup between the machines
  git show ${C}^:RecoTracker/MkFitCore/standalone/README.md
  ```

## What the four directories held

`xeon_scripts/`: running the suite.
- `runBenchmark.sh`: the main driver. It checked the machine settings, sent the code to the remote machines and ran the
  benchmarks there and locally at the same time, then made the plots. Before TTreeValidation was removed, it ran the
  validation as well.
- `common-variables.sh`: the suites (`full`, `forPR`, `forConf`), the builds of each suite, machine names and paths,
  and helper functions.
- `benchmark-cmssw-ttbar-fulldet-build.sh`: the timing runs on one machine: the thread (TH) and vector-width (VU)
  scans, the multiple-events-in-flight (MEIF) runs, and the text dumps for comparison plots.
- `benchmark-cmssw-ttbar-fulldet-build-remote.sh`, `tarAndSendToRemote.sh`: a copy of the code on a remote machine,
  built and run there, the logs sent back, the copy removed.
- `trashSKL-SP.sh`: the cleanup after the benchmarks.
- `stress-test-main.sh`, `stress-test-common.sh`: the stress test.
- `throughput-test-main.sh`, `throughput-test-common.sh`: the throughput test.
- `data-dir-location.sh`, `generateToyMCsamples.sh`: the locations and generation of toy Monte Carlo samples.
- `benchmarkMIC-build.sh`, `debug-test.sh`, `check.sh`: older single-purpose runs (the Xeon Phi era), a run with the
  debug printouts on, and a printout of the compiler environment.
- `init-env.sh`: the environment for building the standalone (ROOT and TBB from cvmfs). It was kept, and moved to
  `RecoTracker/MkFitCore/standalone/init-env.sh`.

`plotting/`: the plots, ROOT macros (compiled with ACLiC) and Python.
- `PlotBenchmarks`, `makeBenchmarkPlots.{C,py}`, `benchmarkPlots.sh`: time and speedup against threads and vector
  width.
- `PlotMEIFBenchmarks`, `makeMEIFBenchmarkPlots.{C,py}`: the same for multiple events in flight.
- `PlotsFromDump`, `makePlotsFromDump.{C,py}`, `textDumpPlots.sh`: comparisons between builds from the
  `--dump-for-plots` text dumps.
- `plotStress.C`, `makeStressPlot.sh`, `plotThroughput.py`, `makeThroughputPlots.sh`: the stress and throughput
  results.
- `PlotValidation`, `runValidation.C`, `StackValidation`, `makeValidation.C`, `compareTotals.py`: physics plots from
  the TTreeValidation trees (efficiency, fake and duplicate rates, resolutions, and comparisons between outputs).
- `Common.hh`: the styles and the definitions of machines, suites and builds shared by the macros.

`val_scripts/`: the validation runs: mkFit with TTreeValidation per build and sample (ttbar, 10-muon gun, toy Monte
Carlo, the multi-iteration variant), the outputs merged and plotted with `plotting/`.

`web/`: publishing.
- `collectBenchmarks*.sh`, `move-benchmarks.sh`, `move-cmsswval-*.sh`, `move-toymcval.sh`: the plots and logs gathered
  into a directory tree.
- `tarAndSendToLXPLUS.sh`, `copyphp.sh`, `index.php`, `makereadable.sh`: that tree copied to a web area on AFS or EOS
  through LXPLUS, with a PHP index in every directory.
- `README_WEBPLOTS.md`: how to set up such a web area.

## What the suite measured

- TH (threads): the time of the building section against the number of threads, with full vectorization.
- VU (vector units): one thread. The vector width was emulated by compiling with the Matriplex width set to nVU, plus
  one point at the full width with intrinsics.
- Times: 20 events. The per-event build time was taken from the `Matriplex fit ... Build` lines of the log, without
  the first event, and averaged.
- Speedup: the first point divided by each point, against the ideal line (N times the resources, N times the speed).
  Frequency scaling was not taken into account.
- The parallel (or vectorized) fraction p from a speedup S at R times the resources, by Amdahl's law:
  p = (1 - 1/S) / (1 - 1/R).
- MEIF (`--num-thr-ev`): the full event-loop time, I/O and seed cleaning included, divided by the number of events.
- Stress test: combinations of threads, events in flight and instruction sets. Each ran for a minimum duration, with a
  pause between tests. The result was the time per event per physical core.
- Throughput test: N independent mkFit jobs at once, each on its own events, their times summed.

## The machine settings it relied on

- A quiet machine: the tests use all of it, and other users' jobs skew the results.
- Turbo boost off and the frequency governor at `performance`. The scripts set and checked
  `/sys/devices/system/cpu/intel_pstate/no_turbo` and `/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor`, and,
  with `assert_settings` on, refused to run otherwise.
- A clean environment, with nothing sourced but `init-env.sh`.
- The logs read when a point is missing: it is usually a test that crashed.
