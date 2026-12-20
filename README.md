# mkFit-external

External header-only packages required for standalone build of mkFit from
CMSSW packages RecoTracker/MkFitCore and RecoTracker/MkFitCMS.

1. nlohman/json

2. Extract of SMatrix package from ROOT

## The branches `v2p2-bench-trace`

Branch `v2p2-bench-trace` of this repository goes with branch `v2p2-bench-trace` of trackreco/cmssw. They started on
2026-12-10 from trackreco/mkFit-external#16 (038cfed) and trackreco/cmssw#208 (4bd6e69) and may take later changes of
those PRs. [CHANGES-v2p2-bench-trace.md](CHANGES-v2p2-bench-trace.md) lists every commit added on top. In short:
- cmssw: the duplicate cleaners compare two tracks also when their labels are equal. In the standalone a seed's label
  is the index of its sim track, so the cleaners never compared the tracks of one particle.
- mkFit-external: quality-val finds each track's seed through links recorded at the export, the seed as imported after
  cleaning and merging. Before, it took the seed at the track's position in the event's seeds. `make` fetches the
  phase-2 geometry in the format this code reads.
- both: `mkFit --benchmark-output` and the timing scans in `Bench/`, below. The counters of the v2p2 search moved into
  the trace. Before, a standalone build counted into atomics shared by all threads, which capped v2p2's thread
  scaling: on phi3 the forward search was 6.6 times faster on 64 threads than on one with them, 16.8 times without.
  v2p2 thread scaling measured with a standalone build from before these two commits is therefore too low; V2 and
  CMSSW were not affected.
- both: the shell records each iteration it runs, and its quality-val, the probes and the trace analyses read the
  final tracks from that record, after the duplicate cleaner; see
  [Probes, knobs and tracing](#probes-knobs-and-tracing).

Build, on a UCSD uaf (el9), tested 2026-12-14:
```
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc14
cmsrel CMSSW_20_1_0_pre6
cd CMSSW_20_1_0_pre6/src
cmsenv
git cms-init
git cms-addpkg RecoTracker/MkFit RecoTracker/MkFitCore RecoTracker/MkFitCMS RecoTracker/IterativeTracking FWCore/Utilities
git remote add trackreco git@github.com:trackreco/cmssw.git
git fetch trackreco v2p2-bench-trace
git checkout -b v2p2-bench-trace trackreco/v2p2-bench-trace
# Leave out the branch's standalone trees, which this repository replaces and configure refuses; unlike rm -rf,
# this keeps git status clean, so git pull works.
printf '%s\n' '!/RecoTracker/MkFitCore/standalone/' '!/RecoTracker/MkFitCMS/standalone/' >> .git/info/sparse-checkout
git read-tree -mu HEAD
cd ../..
git clone -b v2p2-bench-trace git@github.com:trackreco/mkFit-external.git
mkdir standalone
cd standalone
../mkFit-external/configure $CMSSW_BASE/src
make WITH_ROOT=1 -j 16
```

`make` downloads the D121 geometry dump `CMS-phase2.bin-v9-Run4D121` (format 6, md5 366b213c...) and links
`CMS-phase2.bin` to it; a build directory made before 16 December switches to it at the next `make`. The
samples are in `/ceph/cms/store/user/matevz/mkfit/D121-2026-09/`: `ttbar-PU200-D121-C22-100ev.bin`,
`ttbar-noPU-D121-C22-100ev.bin`, and `ttbar-PU200-D121-C22-100ev-rt.bin` with the CMSSW tracks for
`--read-cmssw-tracks`. The geometry files in that directory are older formats, which this code rejects, and the
samples in `phantoms-20261002/` go with an older geometry.

Run:
```
export LD_LIBRARY_PATH=.:${LD_LIBRARY_PATH}
./mkFit --geom CMS-phase2 --seed-input cmssw --num-iters-cmssw 1 \
  --input-file /ceph/cms/store/user/matevz/mkfit/D121-2026-09/ttbar-PU200-D121-C22-100ev.bin \
  --build-mimi --build-mimi-v2p2 --backward-fit --remove-dup --quality-val --num-events 20 --num-thr 1
```
The last lines, with the release's gcc 14.4.1:
```
found tracks=49732  in pT 10%=48917  in pT 20%=49634     no_mc_assoc=91120
  nH >= 80% =45046  in pT 10%=44485  in pT 20%=44987
```
A build with gcc 16.2 gives 49736 and 45047: 3 of the 20 events differ by 1 or 2 tracks. With the older dump, v8,
the numbers were 47320 and 41957: v9 carries the material of CMSSW_20_1_0_pre6
([change log](CHANGES-v2p2-bench-trace.md), 16 December).

The branch's base is in CMSSW_20_1_0_pre6, and these five packages are the same in both, so the checkout is the
release plus the branch. To update, pull both checkouts together, since two of the commits need each other, then
build:
```
cd $CMSSW_BASE/src && git pull
cd $CMSSW_BASE/../mkFit-external && git pull
cd $CMSSW_BASE/../standalone && make WITH_ROOT=1 -j 16
```
A setup made with the earlier recipe (`git cms-merge-topic trackreco:v2p2-bench-trace`) updates by running that
command again.

Timing: `Bench/bench-scan.sh` makes its own builds, without ROOT and without the trace, and runs the scans of vector
width, threads and events in flight; [Bench/README.md](RecoTracker/MkFitCMS/standalone/Bench/README.md) has the
details. The build above has no trace either (`WITH_ROOT=1` alone does not turn it on); a trace build
(`EVENT_RDF_TRACE := 1` in `Makefile.config`) runs the loops of an event serially, so its times say nothing about
threads. After `cmsenv`:
```
cd $CMSSW_BASE/..
B=mkFit-external/RecoTracker/MkFitCMS/standalone/Bench
$B/bench-scan.sh -s $CMSSW_BASE/src -i /ceph/cms/store/user/matevz/mkfit/D121-2026-09/ttbar-PU200-D121-C22-100ev.bin \
  -o bench-$(hostname -s)
$B/bench-summary.py bench-$(hostname -s)/json
$B/bench-plots.py -o bench-$(hostname -s)/plots --bench-html bench-$(hostname -s)/plots/bench.html \
  bench-$(hostname -s)/json
```

## Setting up standalone build

`main` goes with the CMSSW code of trackreco/cmssw#197 (MkFinderV2p2, branch `mkfinder-v2p2-final-2`) and trackreco/cmssw#196 (the standalone trees removed from CMSSW), both on cms-sw master, until they are merged into cms-sw. For CMSSW from before cms-sw#52259 use the tag `pre-v2p2`.

The sources of `RecoTracker/MkFitCore`, `RecoTracker/MkFitCMS` and `FWCore/Utilities` come from a CMSSW src directory. Everything else comes from this repository: the standalone trees `RecoTracker/MkFitCore/standalone` and `RecoTracker/MkFitCMS/standalone`, at the same paths as they had in CMSSW, the external headers, the geometry plugins, and `CmsJuice/`, a CMSSW subsystem whose header-only package `CmsJuice/Trace` holds the trace's records and digest, which MkFitCore's `interface/Trace.h` includes. A CMSSW build with the trace links CmsJuice's packages into its src: see [CmsJuice/README.md](CmsJuice/README.md). Some data files (geometry binary dumps) are automatically retrived from the web (from `phi1.t2.ucsd.edu`).

Run `configure` from a build directory outside this checkout. It writes the top-level `Makefile`, creates the `objs-*` directories and copies the build options, `Makefile.config`, into the build directory; edit that copy. With an existing CMSSW environment:
```
git clone git@github.com:trackreco/mkFit-external.git
# the build also needs FWCore/Utilities in the src directory:
(cd $CMSSW_BASE/src && git cms-addpkg FWCore/Utilities)
mkdir standalone
cd standalone
../mkFit-external/configure $CMSSW_BASE/src
export -n INTEL_LICENSE_FILE
make -j 32
# or, for build with ROOT enabled
make WITH_ROOT=1 -j 32
```

`configure` refuses a CMSSW src directory that still has its own `RecoTracker/MkFitCore/standalone`, i.e. one from before the standalone trees moved here. Such a tree builds with its own `RecoTracker/MkFitCore/standalone/configure`.

Without CMSSW environment you still need to run `configure` as above for initial setup. `tbb` can be taken from the system ... but will likely require some sym-link magick as CMSSW includes pick it up from `oneapi/tbb` directory which is not the standard tbb deployment on GNU/Linux.

Notes on running standalone:
```
export LD_LIBRARY_PATH=.
# or
export LD_LIBRARY_PATH=.:${LD_LIBRARY_PATH}

# phase1 multi-iteration test
./mkFit --cmssw-n2seeds --input-file /data2/slava77/samples/2021/11834.0_TTbar_14TeV+2021/AVE_50_BX01_25ns/memoryFile.fv6.default.211008-c6b7c67.bin --read-cmssw-tracks --build-mimi --num-iters-cmssw 9 --backward-fit --num-events 100 --quality-val --num-thr 32 --num-thr-ev 8

# phase2 initialStep test
./mkFit --input-file /data2/slava77/analysis/CMSSW_12_4_0-mkFit/work/18f4388/39634.0_TTbar_14TeV+2026D88PU/memoryFile.fv7.clean.writeAll.recT.allSeeds.220712-703c46d.bin  --geom CMS-phase2 --seed-input cmssw --build-mimi --num-iters-cmssw 1 --num-events 100 --quality-val

# binary file maker
 ./writeMemoryFile  --input ~/mnt/phi3-slash/ceph/cms/store/user/slava77/CMSSW_11_2_0_mkFit/work/24feee2/2021/10muPt0p2to1HS/trackingNtuple.root --output 10mu-lowpT-1000.bin  --maxevt 1000 --write-rec-tracks

# JSON default dumper
./mkFit --json-save-iterations mkfit-phase1-%s.json --geom CMS-phase1 --num-events 0
./mkFit --json-save-iterations mkfit-phase2-%s.json --geom CMS-phase2 --num-events 0
```
Up to date samples for running standalone are listed below (tracking ntuples and step1/step2 files can be found in the same folder):

```      
/ceph/cms/store/user/legianni/generate-phase2/10mu-newgeom/ntuple_pt0p1to1_*.bin  
/ceph/cms/store/user/legianni/generate-phase2/10mu-newgeom/ntuple_pt1to1000_*.bin  
/ceph/cms/store/user/legianni/generate-phase2/ttbar-newgeom/ntuple_ttbar.bin
/ceph/cms/store/user/legianni/generate-phase2/ttbar-newgeom/ntuple_ttbar_PU.bin

/ceph/cms/store/user/legianni/generate-phase1/10mu-phase1-newgeom/ntuple_pt0p1to1_*.bin   
/ceph/cms/store/user/legianni/generate-phase1/10mu-phase1-newgeom/ntuple_pt1to1000_*.bin
/ceph/cms/store/user/legianni/generate-phase1/ttbar-phase1-newgeom/ntuple_ttbar_PU.bin
```

## Benchmarks

The benchmark and validation suite of the standalone (`xeon_scripts/`, `web/`, `plotting/`, `val_scripts/`) was
removed. mkFit has changed a lot since it was written: studies now use the trace with its RDF analyses and the probes
of the shell, below, much of it with AI assistance, and the physics performance is measured with MTV in CMSSW. The
suite also ran on machines and samples that are no longer available. Its scaling measurements (threads, multiple
events in flight, vector width) are made by the scripts in
[RecoTracker/MkFitCMS/standalone/Bench/](RecoTracker/MkFitCMS/standalone/Bench/README.md), from the JSON summaries of
`mkFit --benchmark-output`.
[RecoTracker/MkFitCore/standalone/README_benchmark_suite_removed.md](RecoTracker/MkFitCore/standalone/README_benchmark_suite_removed.md)
lists what it held, what it measured, and how to get it from the history.

## Probes, knobs and tracing

Two READMEs map the tools for measuring the v2p2 finder from the standalone shell
(builds with `WITH_ROOT`):
- [RecoTracker/MkFitCMS/standalone/Probe/README.md](RecoTracker/MkFitCMS/standalone/Probe/README.md):
  the probes, which read after the event and change nothing, the knobs and the
  taps, which are `Shell` methods, and the driver scripts;
- [RecoTracker/MkFitCore/standalone/RdfTrace/README.md](RecoTracker/MkFitCore/standalone/RdfTrace/README.md):
  the trace of the v2p2 search (`EVENT_RDF_TRACE`) and its RDataFrame analysis.

[CmsJuice/README.md](CmsJuice/README.md) is the one place for CmsJuice: the event file written from CMSSW (mkFit's
inputs, the truth and, in a trace build, the trace), how to write and read it, and the looper.

The shell keeps a record of each iteration it runs, `Event::iterations_` (`IterationRecord` in
[RecoTracker/MkFitCore/standalone/Event.h](RecoTracker/MkFitCore/standalone/Event.h)): the seeds given to mkFit, after
cleaning and selection; the tracks after the forward search, the backward fit and the backward search, one slot per
seed (`CombCandidate::seed_origin_index()`); a mask per seed for the filter before the fit, the backward-search gate,
the filter after the fit and the duplicate cleaner; the states at the point of closest approach with `--include-pca`;
and the final tracks with each one's seed. quality-val in the shell, the probes and the trace analyses read the final
tracks, after the duplicate cleaner. `mkFit` without `--shell` keeps `Event::candidateTracks_` and `fitTracks_`, and
its quality-val counts the tracks before the duplicate cleaner.

## RntDumpers -- ROOT NTuple Dumpers

This is the latest attempt to have a somewhat standard way of dumping tunbing / debugging information directly into ROOT RNTuples or TTrees. Before we had dumpers via ROOT text tree files (slurped into ROOT via `TTree::ReadFile()`) -- this was slow and produced HUGE intermediate files. This resides in `MkFitCore/standalone/RntDumpers`.

So far there is a single implementation of such dumper, implemented in `MkFinder_selectHitIndices.icc` with call-out scattered through `Mkfinder.cc` as if-defed pieces of code, `#ifdef RNT_DUMP_MkF_SelHitIdcs`. To enable it, build WITH_ROOT and uncomment `CPPFLAGS += -DRNT_DUMP_MkF_SelHitIdcs` in `Makefile.config`, around line 98.

This will dump one tree entry per layer loop in `MkBuilder::find_tracks_in_layers()`. It contains a `std::vector<CandInfo> ci` structs -- detailed inforamtion about each candidate processed in this loop, including the search windows and propagation dcetails as well as detailes about considered hits. All the structrues used in dumping are defined in `RntStruct.h` and "standard" conversions from mkFit types to them are in `RntConversions.h`. Further, each `CandInfo` object contains a `std::vector<HitMatchInfo> hmi` -- this contains information about how each hit was matched in `selectHitIndicesV2()` and also about how it was scored (if it passed all the intermediate checks) in `findCandidatesCloneEngine()`.

Notes:
1. A lot of score information is missing because the hit chi2 is too large or because it is not passing the compatibility tests. One might need to rework score dumping logick to proceed anyway (or loosen the cuts).
2. Invalid hits that are added to canidadets are clearly not dumped.
3. One might need enlarge bin-search window scale-up factors in `selectHitIndicesV2()` for some very specific cases ... they are already plenty large for most use-cases (i.e., they work OK for pixelLess iteration).
