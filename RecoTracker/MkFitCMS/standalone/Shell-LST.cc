#include "RecoTracker/MkFitCMS/standalone/Shell.h"

#include "RecoTracker/MkFitCore/src/Debug.h"

#include "RecoTracker/MkFitCMS/interface/runFunctions.h"

#include "RecoTracker/MkFitCore/interface/HitStructures.h"
#include "RecoTracker/MkFitCore/interface/MkBuilder.h"
#include "RecoTracker/MkFitCore/src/MkFitter.h"
#include "RecoTracker/MkFitCMS/interface/MkStdSeqs.h"
#include "RecoTracker/MkFitCMS/standalone/MkStandaloneSeqs.h"

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/IterationConfig.h"
#include "RecoTracker/MkFitCore/standalone/ConfigStandalone.h"

#include "RecoTracker/MkFitCore/standalone/Event.h"

#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"

#include "RecoTracker/MkFitCore/standalone/EventFile/EventFile.h"

#ifdef MKFIT_TRACE
#include "RecoTracker/MkFitCore/standalone/RdfTrace/AnRun.h"
#include "CmsJuice/Trace/interface/TraceDigest.h"
#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceFile.h"
#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceCompare.h"
#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceHitOrigin.h"
#include "RecoTracker/MkFitCore/standalone/RdfTrace/TraceTruthCompare.h"
#endif

#include "TROOT.h"

#include "oneapi/tbb/blocked_range.h"
#include "oneapi/tbb/parallel_for.h"
#include "oneapi/tbb/task_arena.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <memory>
#include <mutex>
#include <set>

namespace mkfit {

  // Runtime selectors for the HLT-seed driver; see Shell.h.
  Shell::HltSeedKind_e Shell::s_hlt_seed_kind = Shell::HSK_T5;
  bool                 Shell::s_hlt_chop_pixels = false;
  std::map<int, std::vector<HitOnTrack>> Shell::s_chopped_hits;

  namespace {
    // Track scorer "phase2:LstIntoPix", for LST T5 tracks extended into the pixels:
    // a found hit is worth more than the largest chi2 (30), and tail holes cost as
    // much as inside holes. Select it with s.SetTrackScorer("phase2:LstIntoPix").
    float trackScoreLstIntoPixels(const TrackScoreInput &in) {
      const int ntailholes = in.penalize_tail_holes ? in.n_tail_holes : 0;
      float bonus = 30;
      float penalty = Config::missingHitPenalty_;
      float tailPenalty = Config::missingHitPenalty_;
      float score = bonus * in.n_found_hits - penalty * in.n_inside_holes - tailPenalty * ntailholes - in.chi2;
      return score;
    }

    struct register_lst_track_scorer {
      register_lst_track_scorer() {
        IterationConfig::register_track_scorer("phase2:LstIntoPix", trackScoreLstIntoPixels);
      }
    } rlts_instance;
  }  // namespace


  //===========================================================================
  #pragma region Event Loops
  //===========================================================================

  void Shell::LoopNEvents(int N_events) {
    N_events = std::min(N_events, m_evs_in_file);
    for (int ev = 1; ev <= N_events; ++ev) {

      printf("\n##### BEG Event %d #####\n\n", ev);

      GoToEvent(ev);

      // find max pT5 index (seeds are: pT5, T5, p)
      int min_seed = 0; // for now always 0
      int max_seed = 0;
      auto const &seeds = m_ctx.ev->seedTracks_;
      int ns = seeds.size();
      for (int si = 0; si < ns; ++si) {
        auto const &s = seeds[si];
        auto hot = s.getHitOnTrack(0);
        auto &li = tracker_info()->layer(hot.layer);
        if ( ! li.is_pixel() || s.algoint() != 4) {
          max_seed = si - 1;
          break;
        }
      }
      int num_seeds = max_seed - min_seed + 1;
      printf("Selected %d LST pT5 seeds [%d, %d].\n", num_seeds, min_seed, max_seed);

      if (num_seeds > 0) {
        RunLSTintoPix(m_ctx, mkfit::Shell::SS_IndexPreCleaning, min_seed, num_seeds);
      }

      printf("\n##### END Event %d #####\n", ev);
    }
  }

  //===========================================================================
  // HLT seed pre-selection: which seeds are the pT5s / T5s / pixel-only ones
  //===========================================================================

  const char* Shell::hlt_seed_kind_name(HltSeedKind_e k) {
    switch (k) {
      case HSK_pT5: return "LST pT5s";
      case HSK_T5:  return "LST T5s";
      case HSK_pix: return "pixel tracks";
    }
    return "<unknown>";
  }

  Shell::HltSeedBlocks Shell::hlt_seed_preselect(const Event &ev, const TrackerInfo &ti,
                                                 int algo, HltSeedKind_e want)
  {
    HltSeedBlocks r;
    const auto &seeds = ev.seedTracks_;
    const int ns = (int) seeds.size();

    bool in_algo = false;
    int last_match = -2;   // index of the previous seed of the wanted kind

    for (int si = 0; si < ns; ++si) {
      const Track &s = seeds[si];

      if (s.algoint() != algo) {
        if (in_algo) break;   // seeds are grouped by algo, we are past our block
        continue;
      }
      in_algo = true;

      const bool f_is_pix  =   ti.layer(s.getHitOnTrack(0).layer).is_pixel();
      const bool l_is_strp = ! ti.layer(s.getLastHitLyr()).is_pixel();

      HltSeedKind_e k;
      if      ( f_is_pix &&  l_is_strp) k = HSK_pT5;
      else if (!f_is_pix &&  l_is_strp) k = HSK_T5;
      else if ( f_is_pix && !l_is_strp) k = HSK_pix;
      else continue;   // starts in strips and ends in pixels -- not one of ours

      switch (k) {
        case HSK_pT5: ++r.n_pT5; break;
        case HSK_T5:  ++r.n_T5;  break;
        case HSK_pix: ++r.n_pix; break;
      }

      if (k == want) {
        if (r.first < 0)
          r.first = si;
        else if (si != last_match + 1)
          r.contiguous = false;   // a gap: the one-solid-block assumption broke
        ++r.count;
        last_match = si;
      }
    }
    return r;
  }

  // Per-event HLT/LST processing: seed classification by hit pattern, then
  // RunLSTintoPix() on the selected block, quality validation and the bad-seed
  // report. Drivers below own the event loop and the quality accumulator.
  void Shell::ProcessEventHlt(EvCtx &ctx, const int wanted_algo) {
    printf("\n##### BEG Event %d ##### HLT seeds\n\n", ctx.ev->evtID());

    ctx.ev->filterOutMislabeledHitsInSimTracks();
    ctx.ev->relabelSeedTracksSequentially();

    // Which kind of HLT seeds to run over, and whether to chop a pT5's pixel
    // hits off before searching. Runtime now, so the pT5-chopped control can be
    // run against plain T5 in one binary: a pT5's pixel hits were FOUND by the
    // upstream reconstruction, so chopping them gives a denominator of hits
    // known to be findable -- unlike a plain T5, where they were not found.
    const HltSeedKind_e wanted_kind = s_hlt_seed_kind;

    const HltSeedBlocks blk =
        hlt_seed_preselect(*ctx.ev, *tracker_info(), wanted_algo, wanted_kind);
    const int min_seed = blk.first;
    const int num_seeds = blk.count;

    printf("HLT seed kinds for algo %d: pT5 = %d, T5 = %d, pix = %d\n",
           wanted_algo, blk.n_pT5, blk.n_T5, blk.n_pix);
    if ( ! blk.contiguous)
      printf("*** WARNING *** %s do not form one contiguous block -- everything below\n"
             "                takes [first, first+count), so the selection is wrong.\n",
             hlt_seed_kind_name(wanted_kind));

  #ifdef MKFIT_TRACE
    ctx.ev->seedVecInsp_.n_pTNs = blk.n_pT5;
    ctx.ev->seedVecInsp_.n_TNs  = blk.n_T5;
    ctx.ev->seedVecInsp_.n_ps   = blk.n_pix;
  #endif

    printf("Selected %d %s as seeds [%d, %d].\n", num_seeds, hlt_seed_kind_name(wanted_kind), min_seed, min_seed + num_seeds);

    const bool print_seed_summary = false;
    const bool print_seed_details = false;
    if (print_seed_summary) {
      for (int si = min_seed; si < min_seed + num_seeds; ++si) {
        const Track &t = ctx.ev->seedTracks_[si];
        auto sifh = ctx.ev->simInfoForTrack(t);
        if (sifh.is_set()) {
          printf("  si=%d n_hits=%d n_match=%d n_pix=%d n_pix_match=%d frac=%f lab=%d\n",
                si, sifh.n_hits, sifh.n_match, sifh.n_pix, sifh.n_pix_match, sifh.good_frac(), sifh.label);
        } else {
          printf("  si=%d no label\n", si);
        }
        if (print_seed_details) {
          mkfit::print("  SEED", si, t, *ctx.ev);
        }
      }
    }

    // HACK -- seed validation -- comment out the RunLSTintoPix() call below.
    // ctx.tracks = ctx.ev->seedTracks_;

    if (num_seeds > 0) {
      RunLSTintoPix(ctx, mkfit::Shell::SS_IndexPreCleaning, min_seed, num_seeds);
    }

    {
      // quality_val() ends in add_to_quality_sum(), which writes the static
      // Quality::s_quality_sum -- guard it so several events can be in flight.
      // Also keeps each event's quality printout in one piece.
      static std::mutex s_qual_mutex;
      std::lock_guard<std::mutex> qlock(s_qual_mutex);
      StdSeq::Quality qval;
      qval.quality_val(ctx.ev);
    }

    // "BAD" seeds -- leading to tracks with certain badness, see selection below.
    // Currently: |eta| < 1, no pixel hits added
    const bool print_bad_reco_seed_vector = true;
    std::vector<int> bad_seeds;

    int NT = ctx.tracks.size();
    for (int i = 0; i < NT; ++i) {
      const Track &t = ctx.tracks[i];
      auto sifh = ctx.ev->simInfoForTrack(t);
      if (!sifh.is_set()) // only take tracks with sim match
        continue;

      if (print_bad_reco_seed_vector) {
        if (sifh.n_pix_match == 0 && std::abs(t.momEta()) < 1.0f) { // catching cases where we add no pixel hits
          printf("bad cand %3d, seed %3d  pt=%6.3f, eta=% 5.3f, phi=% 5.3f -- ", i, t.label(), t.pT(), t.momEta(), t.momPhi());
          print("", sifh);
          bad_seeds.push_back(t.label());
        }
      }

    }

    if (print_bad_reco_seed_vector) {
      printf("s.SetSeedsFromIdcs({ ");
      int nbs = bad_seeds.size();
      if (nbs > 0) printf("%d", bad_seeds[0]);
      for (int bsi = 1; bsi < nbs; ++bsi)
        printf(", %d", bad_seeds[bsi]);
      printf(" })\n");
      printf("// NOTE: these are labels, sequntial ids before cleaning (as seeds are relabeled at the start).\n");
    }

#ifdef MKFIT_TRACE
    // The trace maps: the seeds of the iteration records and their truth, and the
    // truth of their tracks. Without a search there are no seeds.
    if (ctx.ev->currentSeedTracks_)
      ctx.ev->build_trace_maps_etc();
#endif

    printf("\n##### END Event %d ##### HLT seeds\n", ctx.ev->evtID());
  }

  void Shell::LoopNEventsHlt(int N_events, const int wanted_algo) {
    StdSeq::Quality::s_quality_sum.quality_reset();

    int ev_first, ev_last;
    resolve_event_range(N_events, ev_first, ev_last);
    printf("Shell::LoopNEventsHlt over events [%d, %d], algo %d\n", ev_first, ev_last, wanted_algo);

    for (int ev = ev_first; ev <= ev_last; ++ev) {
      GoToEvent(ev);
      ProcessEventHlt(m_ctx, wanted_algo);
    }

    StdSeq::Quality::s_quality_sum.quality_print();
  }

  #pragma endregion Event Loops

  //===========================================================================
  #pragma region RunLSTintoPix
  //===========================================================================

  void Shell::RunLSTintoPix(EvCtx &ctx, SeedSelect_e seed_select, int selected_seed, int count) {
    const IterationConfig &itconf = Config::ItrInfo[m_it_index];
    IterationMaskIfc mask_ifc;
    ctx.ev->fill_hitmask_bool_vectors(itconf.m_track_algorithm, mask_ifc.m_mask_vector);

    const TrackerInfo &trackerInfo = Config::TrkInfo;

    ctx.tracks.clear();

    select_seeds(*ctx.ev, itconf.m_track_algorithm, seed_select, selected_seed, count, ctx.seeds);

    printf("Shell::RunLSTintoPix running over %d seeds\n", (int) ctx.seeds.size());

    // The track scorer decides the final pick of each seed, the score after the
    // backward fit and the duplicate cleaner's ranking. For this search it is
    // whatever the iteration config names; none of them was made for it.
    static std::once_flag s_scorer_warning;
    std::call_once(s_scorer_warning, [&]() {
      const SteeringParams &sp = itconf.m_steering_params[0];
      const std::string &name =
          sp.m_track_scorer_name.empty() ? itconf.m_default_track_scorer_name : sp.m_track_scorer_name;
      printf("WARNING Shell::RunLSTintoPix: track scorer '%s' -- the track score for the LST-into-pixels "
             "search needs work.\n",
             name.c_str());
    });

    for (int is = 0; auto &s : ctx.seeds) {
      // Chomp off pixels, pretending we have T5s
      // s.sortHitsByLayer();

      // Spring 2026, trouble with pickup of T5s (and especially T4 - 1 hit).
      // This was both in barrel and transition region. Also needed some for FWD (PIX only).
      // Eventually the following helps:
      // - increas inward plan pickup layer range (see CMS-phase2.cc)
      // - enable sorting of hits by layer below (to handle "swapped PS layers")
      // Some things are expected to improve.
      // - dropping of some hits from TXs (Slava is on to it)
      // - eventually finder-v2p2 will handle this better (or at least more flexibly).
      s.sortHitsByLayer();

      // print("seed-post-sort", is, s, *ctx.ev);

      // TODO (running pT5 + T5 together): this is the "chomp off the pixels,
      // pretend we have a T5" switch from the comment at the top of the loop,
      // and it is most likely how pT5s would be fed in alongside real T5s --
      // strip a pT5's pixel hits and let the backward search find them again.
      // Currently a dead const bool.
      //
      // It can stay one global switch: a T5 starts in the strips and so has no
      // pixel hits to chop, making this a no-op for them. What actually blocks
      // the combined run is elsewhere -- hlt_seed_preselect() returns a single
      // kind and everything downstream takes [first, first+count).
      //
      // Note it interacts with the hit sorting above; those comments are about
      // exactly this pickup being fragile in barrel and transition.
      const bool clear_out_pixel_hits = s_hlt_chop_pixels;
      if (clear_out_pixel_hits) {
        std::vector<HitOnTrack> ohits;
        s.swapOutAndResetHits(ohits);
        auto &rec = s_chopped_hits[s.label()];
        for (auto &oh : ohits) {
          if (trackerInfo[oh.layer].is_pixel()) {
            if (oh.index >= 0) rec.push_back(oh);
            continue;
          }
          s.addHitIdx(oh, 0.0f);
        }
      }

      // QQQQ test hacking seed charge if it is zero
      if (s.charge() == 0) {
        auto sifh = ctx.ev->simInfoForTrack(s);
        if (sifh.is_set()) {
          int chg = ctx.ev->simTracks_[sifh.label].charge();
          printf("ZERO-CHG: setting charge to %d for seed %d\n", chg, is);
          s.setCharge(chg);
        } else {
          printf("ZERO-CHG: failed getting label from hits for seed %d\n", is);
        }
      }
      // print("seed-post-pix-removal", is, s, *ctx.ev);

      ++is;
    }

    {
      const EventOfHits &eoh = *ctx.eoh;
      const IterationMaskIfcBase &it_mask_ifc = mask_ifc;
      MkBuilder &builder = *ctx.bld;
      TrackVec &seeds = ctx.seeds;
      TrackVec &out_tracks = ctx.tracks;

      MkJob job({trackerInfo, itconf, eoh, eoh.refBeamSpot(), &it_mask_ifc});

      builder.begin_event(&job, ctx.ev, __func__);

      // Check nans in seeds.
      builder.seed_post_cleaning(seeds);

      // The iteration's record, with the seeds as given to mkFit, which become the event's current seeds. This path
      // fills only the seeds and the final tracks.
      IterationRecord &rec = ctx.ev->begin_iteration(m_it_index, itconf.m_track_algorithm, seeds);

      builder.find_tracks_load_seeds(rec.seeds, false); // false - seeds not sorted

// ********** NOTE: FORWARD SEARCH COMMENTED OUT **********
      // builder.findTracksStandardv2p2();

      job.switch_to_backward();

      builder.compactifyHitStorageForBestCand(false, 99); // do not remove anything
      builder.backwardFit(); // prop_to_plane depends on Config::usePropToPlane

      builder.beginBkwSearch();

      // QQQQQ [ April 2026 - this is mostly obsolete now, to be traced down for V2p2 ]
      // On a barrel track, index 1, pt 9.8
      // - selectHitIndicesV1 & V2
      //   . no scale misses the hit on layer 3 (as overlap)
      //   . scale 10 gets it right
      //   . scale 100 picks up an extra hit in layer 3
      // - selectHitIndicesV2
      //   . no scale misses the hit on layer 3 (as overlap)
      //   . scale 10 gets it right
      //   . scale 100 picks up an extra hit in layer 3
      // On a track going through 3 pixel disks both fail, index 0, pt 0.8
      // builder.ref_eocc_nc().scaleErrors(100.0f);

      // print("post-bkfit-n-scale state", builder.ref_eocc()[0][0].state());

      // builder.findTracksCloneEngine(SteeringParams::IT_BkwSearch);
      builder.findTracksStandardv2p2(SteeringParams::IT_BkwSearch);

      // April 2026: For tracing we really want to keep the final track.
      // Problem: it might not be the same one as the selected one.
    #ifndef MKFIT_TRACE
      filter_candidates_func post_filter;
      post_filter = StdSeq::qfilter_nan_n_silly<TrackCand>;
      // post_filter is always at least doing nan_n_silly filter.
      builder.filter_comb_cands(post_filter, true);
    #else
      for (int i = 0; i < builder.ref_eocc_nc().size(); ++i) {
        if (builder.ref_eocc_nc().cands_in_backward_rep())
          builder.ref_eocc_nc()[i].repackCandPostBkwSearch(0);
      }
    #endif

      builder.endBkwSearch();

      // The propagation to the PCA, after the backward search.
      // propagateToPCA() returns at once without --include-pca (PropagationConfig::propagate_to_pca).
      builder.propagateToPCA();

      builder.export_best_comb_cands(out_tracks, false /*true*/); // do not remove missing hits

      // Final fit. It keeps the tracks and their order: each one's seed is that of its exported track.
      builder.import_tracks(out_tracks);
      builder.fittracks();
      builder.export_tracks(rec.finalTracks);
      for (int i = 0; i < builder.ref_eocc().size(); ++i)
        if (!builder.ref_eocc()[i].empty())
          rec.finalSeedIdx.push_back(builder.ref_eocc()[i].seed_origin_index());

    #ifndef MKFIT_TRACE
      ctx.ev->resetCurrentSeedTracks();
    #endif

      builder.end_event();
    }

    // print("END LST into Pix", ctx.tracks, *ctx.ev);
  }

  #pragma endregion RunLSTintoPix

  //===========================================================================
  #pragma region Tests etc
  //===========================================================================

#ifdef MKFIT_TRACE
  namespace {
    void export_AnRun(AnRun *ar) {
      char buf[256];
      sprintf(buf, "AnRun &ar = * (AnRun*) %p;", ar);
      gROOT->ProcessLine(buf);
      printf("AnRun &ar variable is set: ");
      gROOT->ProcessLine("ar");

      gROOT->ProcessLine("#define EV ar.CTX.ev");
      gROOT->ProcessLine("#define TI ar.CTX.trk_info");
      printf("EV and TI macros are set.\n");
    }
  }
#endif

  void Shell::Test(int Nevents) {
    printf("Shell::Test running basic test via LoopNEventsHlt(), algo 4\n");
    LoopNEventsHlt(Nevents, 4);
  }

#ifdef MKFIT_TRACE
  void Shell::TraceVectorSource() {

    LoopNEventsHlt(1, 4);
    event()->build_trace_maps_etc();

    AnRun *ar = new AnRun(event(), *tracker_info());
    ar->RunOldVecBased();
    export_AnRun(ar);
  }
#endif

  //===========================================================================
  // collect_events_hlt -- find tracks over an event range, hand the Events out
  //===========================================================================

  void Shell::collect_events_hlt(int ev_first, int ev_last, int n_thr, int wanted_algo,
                                 std::vector<const Event *> &out)
  {
    // The taps are correct only with one event in flight, see Shell::update_tap_mode().
    if (m_tap_mode && n_thr > 1) {
      printf("Shell::collect_events_hlt: tap mode is on, running one event in flight instead of %d.\n", n_thr);
      n_thr = 1;
    }

    const int n_ev = ev_last - ev_first + 1;
    out.assign(n_ev, nullptr);

    StdSeq::Quality::s_quality_sum.quality_reset();

    if (n_thr <= 1) {
      for (int i = 0; i < n_ev; ++i) {
        GoToEvent(ev_first + i);
        ProcessEventHlt(m_ctx, wanted_algo);
        m_ctx.ev->printMemUsage();
        out[i] = RelinquishEvent();
      }
      StdSeq::Quality::s_quality_sum.quality_print();
      return;
    }

    // Several events in flight. Per slot: Event, EventOfHits, MkBuilder and its
    // own read handle. Shared and already thread-safe: the g_exe_ctx finder
    // pools (Pool::makeOrGet() creates on demand, so it cannot starve) and the
    // DataFile event cursor (advancePosToNextEvent() is mutex-guarded).
    //
    // NOTE: tbb::parallel_for, not TBB_PARALLEL_FOR -- the macro degrades to a
    // serial loop under TBB_DEBUG, which EVENT_RDF_TRACE turns on. That is what
    // we want *inside* an event (vectorization only), not for this loop.
    tbb::task_arena arena(n_thr);
    const int n_slots = arena.max_concurrency();

    std::vector<EvCtx> ctxs(n_slots);
    for (auto &c : ctxs) {
      c.ev  = new Event(0, Config::TrkInfo.n_layers());
      c.eoh = new EventOfHits(Config::TrkInfo);
      c.bld = new MkBuilder(Config::silent);
      c.fp  = fopen(m_in_file.c_str(), "r");
      if (c.fp == nullptr)
        throw std::runtime_error("collect_events_hlt: could not open input file for a worker slot");
    }

    // Park the shared cursor on the first wanted event; workers then claim
    // events off it one at a time, each reading through its own handle.
    m_data_file->rewind();
    if (ev_first > 1)
      m_data_file->skipNEvents(ev_first - 1);

    printf("\nShell::collect_events_hlt: %d events over %d slots (--num-thr-ev %d)\n\n",
           n_ev, n_slots, Config::numThreadsEvents);

    std::mutex read_mutex;
    int claimed = 0;
    std::atomic<double> t_in_read{0.0};   // seconds spent holding read_mutex
    const auto t_coll_beg = std::chrono::steady_clock::now();

    arena.execute([&]() {
      tbb::parallel_for(tbb::blocked_range<int>(0, n_ev, 1),
        [&](const tbb::blocked_range<int> &br) {
          const int slot = tbb::this_task_arena::current_thread_index();
          if (slot < 0 || slot >= n_slots)
            throw std::runtime_error("collect_events_hlt: task arena slot index out of range");
          EvCtx &ctx = ctxs[slot];

          for (int k = br.begin(); k != br.end(); ++k) {
            int idx;
            {
              // Claim an event and read it under one lock, so that the id we
              // assign really is the event we got. The body read is cheap
              // next to the finding, which stays fully parallel.
              const auto tb = std::chrono::steady_clock::now();
              std::lock_guard<std::mutex> rlock(read_mutex);
              idx = claimed++;
              ctx.ev->reset(ev_first + idx);
              ctx.ev->read_in(*m_data_file, ctx.fp);
              const double dt = std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - tb).count();
              for (double e = t_in_read.load(); !t_in_read.compare_exchange_weak(e, e + dt); ) {}
            }

            StdSeq::loadHitsAndBeamSpot(*ctx.ev, *ctx.eoh);
            if (Config::useDeadModules)
              StdSeq::loadDeads(*ctx.eoh, m_deadvectors);

            ProcessEventHlt(ctx, wanted_algo);

            // Hand the Event over and take a fresh one for the next round.
            out[idx] = ctx.ev;
            ctx.ev = new Event(0, Config::TrkInfo.n_layers());
          }
        });
    });

    for (auto &c : ctxs) {
      delete c.ev;
      delete c.bld;
      delete c.eoh;
      if (c.fp) fclose(c.fp);
    }

    // Events are claimed in file order and stored by claim index, so `out` is
    // already ordered. Sort anyway: it is cheap and keeps the guarantee local.
    std::sort(out.begin(), out.end(),
              [](const Event *a, const Event *b) { return a->evtID() < b->evtID(); });

    const double t_coll = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_coll_beg).count();
    printf("\nShell::collect_events_hlt: %d events in %.2f s over %d slots; "
           "%.2f s cumulative inside the read lock (%.0f%% of one slot's share)\n\n",
           n_ev, t_coll, n_slots, t_in_read.load(), 100.0 * t_in_read.load() / (t_coll * n_slots));

    StdSeq::Quality::s_quality_sum.quality_print();
  }

#ifdef MKFIT_TRACE
  void Shell::TraceEventSource(int Nevents, const char *prefix, int n_thr) {
    std::vector<const Event*> ev_vec;

    int ev_first, ev_last;
    resolve_event_range(Nevents, ev_first, ev_last);
    if (n_thr < 0)
      n_thr = Config::numThreadsEvents; // --num-thr-ev
    printf("\n######### Shell::TraceEventSource() -- running over events [%d, %d], n_thr = %d.\n\n",
           ev_first, ev_last, n_thr);

    // Track finding, optionally several events in flight. The RDF analysis
    // below runs afterwards and is deliberately left SINGLE THREADED.
    //
    // ROOT implicit MT works now (it used to deadlock -- the data sources were
    // not chaining to RDataSource::SetNSlots(), so RSlotStack got zero slots and
    // spun forever), and Shell::EnableRdfMT() turns it on. It is simply not
    // worth it here: one RDF entry = one Event, so the loop is ~1 s over ~100
    // entries, and IMT made it slower (1.02 s -> 1.56 s at 8 threads). The run
    // is dominated by fixed cost instead -- ~11 s ROOT/geometry startup plus
    // ~16 s of cling JIT for the string Defines/Filters.
    //
    // Revisit when the analysis gets heavier or interactive: in a live session
    // the fixed cost is paid once and the event loop is what repeats. Then also
    // consider handing back finer entry ranges than slots, since EventSource
    // currently returns exactly nSlots ranges and TBB has nothing to steal if
    // some events are much more expensive than others.
    collect_events_hlt(ev_first, ev_last, n_thr, 4, ev_vec);

    AnRun *ar = new AnRun(*tracker_info());
    ar->SetPrefix(prefix); // output goes to <prefix>.root and <prefix>.txt
    ar->SetupRdfEvent(ev_vec); // ev_vec is swapped, AnRun assumes ownership

    // Figuring out a good structure for basic columns, derived rdfs, etc.

    ar->RunBasicSeedCandCheck();
    // ar->RunMetaVsSeedDuplicateCheck();
    // ar->Run_T5_vs_pT5_AsSeeds_DuplicateCount();
    // ar->Run_T5s_into_Pix();
    ar->Run_Stage2_RootState_QualityCheck();
    ar->Run_Stage2_RootState_Covariance_Check();

    ar->DrawCanvasGroups();
    ar->WriteCanvasGroupsToFile();

    export_AnRun(ar);
  }
#endif

  #pragma endregion Tests etc

  //===========================================================================
  #pragma region Standard forward search, traced
  //===========================================================================

  // Per-event processing for the ordinary OUTWARD forward search, as opposed to
  // the inward T5-into-pixels search the *Hlt functions above drive.
  //
  // ProcessEvent() already does all of it and already traces -- on the v2p2
  // path findTracksStandardv2p2() creates the TrCandMeta / TrCandStage /
  // TrCandState nodes -- so this is just the per-event wrapper the collector
  // needs, mirroring ProcessEventHlt().
  //
  // Deliberately a parallel implementation rather than a refactor of the Hlt
  // path. The differences that are real, not incidental:
  //  - no seed-kind classification: we want every seed of the iteration, so
  //    SS_UseAll, not a contiguous [first, count) block picked by index;
  //  - hence no relabelSeedTracksSequentially() -- nothing indexes seeds here;
  //  - seed cleaning, backward fit and backward search follow the
  //    IterationConfig as in a real job, instead of the Hlt path's hand-picked
  //    selection.
  //===========================================================================
  // Sim-seeded forward search: start at layer 0 and go OUTWARD through the
  // pixels.
  //
  // Why this exists: the normal forward search is seeded in the pixels, so it
  // never scans the pixel barrel -- yet that is exactly where the inward search
  // shows the q covariance 22x too small. Without an outward pass through the
  // same layers there is no like-for-like comparison. Seeding from the sim
  // tracks gives one: the state is true by construction, so anything the
  // covariance does wrong afterwards is the code's, not the seed's.
  //
  // The seeds are "completely fake, well, completely true": state copied from
  // the sim track, hits taken as that track's innermost n_seed_hits.
  //===========================================================================

  int Shell::MakeSimSeeds(EvCtx &ctx, int n_seed_hits, float pt_min) {
    ctx.seeds.clear();
    for (int is = 0; is < (int) ctx.ev->simTracks_.size(); ++is) {
      const Track &st = ctx.ev->simTracks_[is];
      if (st.pT() < pt_min) continue;
      // innermost hits, by layer number -- the sim hit list is not guaranteed
      // ordered, and for an outward search the seed must sit at the INSIDE.
      std::vector<HitOnTrack> hots;
      for (int i = 0; i < st.nTotalHits(); ++i) {
        const HitOnTrack hot = st.getHitOnTrack(i);
        if (hot.index >= 0 && hot.layer >= 0) hots.push_back(hot);
      }
      if ((int) hots.size() < n_seed_hits) continue;
      std::sort(hots.begin(), hots.end(),
                [](const HitOnTrack &a, const HitOnTrack &b) { return a.layer < b.layer; });
      // require the seed to actually start in the innermost pixel layer, or the
      // outward pass does not cover what it is meant to cover
      if (hots[0].layer != 0) continue;
      Track seed(st.state(), 0.0f, is, 0, nullptr);
      // The sim track's own covariance is a PLACEHOLDER -- err(i,i) = value^2,
      // i.e. a 100 % relative error, and singular at the origin.
      // Left as is it gives sigma_q ~ 4.5 cm at layer 1 and the first two
      // layers measure nothing but the placeholder washing out. Replace it with
      // a small, non-degenerate, deliberately TIGHT covariance: the state is
      // true, so the only honest prior is a narrow one, and the filter forgets
      // a prior within 3-4 hits anyway (measured: the bkfit error-scale scan is
      // flat over 1 .. 1e4).
      {
        SMatrixSym66 e;   // CCS; mkFit's tracks hold curvilinear errors
        for (int a = 0; a < 6; ++a) for (int b = 0; b <= a; ++b) e(a,b) = 0.0f;
        const float sp = 1.0e-3f;             // 10 um on each position
        const float sa = 1.0e-4f;             // 0.1 mrad on each angle
        e(0,0) = e(1,1) = e(2,2) = sp*sp;
        e(3,3) = 1.0e-4f * st.invpT() * st.invpT();   // 1 % on 1/pT
        e(4,4) = e(5,5) = sa*sa;
        seed.state_nc().setErrorsFromCCS(e);
      }
      for (int i = 0; i < n_seed_hits; ++i) seed.addHitIdx(hots[i], 0.0f);
      seed.setLabel(is);
      ctx.seeds.push_back(seed);
    }
    printf("Shell::MakeSimSeeds: %d sim-seeded tracks (pt > %.2f, starting at layer 0, "
           "%d seed hits)\n", (int) ctx.seeds.size(), pt_min, n_seed_hits);
    return (int) ctx.seeds.size();
  }

  void Shell::ProcessEventSimSeeded(EvCtx &ctx, int n_seed_hits, float pt_min) {
    if (MakeSimSeeds(ctx, n_seed_hits, pt_min) == 0) return;
    // The forward pickup is a FIXED plan index (make_iterator does
    // `m_cur_index = m_fwd_search_pickup`), NOT something derived from the
    // seed's last hit. The barrel default is 2, so a seed ending at layer 0
    // would have the search begin at layer 2 and silently skip layer 1. Move
    // the pickup to just past the seed's last layer.
    // A candidate is picked up at the plan entry matching its seed's LAST hit
    // layer, and the pickup entry is itself search-free (is_pickup_only() is
    // `m_cur_index == m_fwd_search_pickup`). Our seeds end at layer 0, so the
    // pickup must be plan index 0 -- with anything else nothing ever matches
    // and the search produces literally zero layer-searches.
    // Every region's plan starts with fill_plan(0, ...), so index 0 is layer 0
    // in all of them; set it everywhere, not just the barrel, since a sim seed
    // can land in any region.
    IterationConfig &ic = Config::ItrInfo[m_it_index];
    int saved[TrackerInfo::Reg_Count];
    for (int r = 0; r < TrackerInfo::Reg_Count; ++r) {
      saved[r] = ic.m_steering_params[r].m_fwd_search_pickup;
      ic.m_steering_params[r].m_fwd_search_pickup = n_seed_hits - 1;
    }
    ctx.tracks.clear();
    ProcessEvent(ctx, SS_PreSet);
    for (int r = 0; r < TrackerInfo::Reg_Count; ++r)
      ic.m_steering_params[r].m_fwd_search_pickup = saved[r];
  }

  void Shell::ProcessEventStd(EvCtx &ctx, SeedSelect_e seed_select) {
    printf("\n##### BEG Event %d ##### standard forward search\n\n", ctx.ev->evtID());

    // Sim-truth cleanup, as in the Hlt path. The trace's mc_match comes off
    // these labels, so it matters for any pull or efficiency study.
    ctx.ev->filterOutMislabeledHitsInSimTracks();

    // ProcessEvent() records the iteration in the event (Event::iterations_), for quality_val(), the probes and the
    // tracing; ctx.tracks holds the tracks after the cleaner.
#ifdef MKFIT_TRACE
    ctx.ev->tr_truth_masked = m_trace_truth_mode != 0;
#endif

    ProcessEvent(ctx, seed_select);

#ifdef MKFIT_TRACE
    // The truth after the search (SetTraceTruthMode(2)), while the current seeds
    // are still this event's.
    ctx.ev->tr_truth_masked = false;
    if (m_trace_truth_mode == 2 && ctx.ev->currentSeedTracks_)
      apply_trace_truth(*ctx.ev, *ctx.ev);
#endif

    {
      // quality_val() ends in add_to_quality_sum(), which writes the static
      // Quality::s_quality_sum -- guard it so several events can be in flight.
      // Also keeps each event's quality printout in one piece.
      static std::mutex s_qual_mutex;
      std::lock_guard<std::mutex> qlock(s_qual_mutex);
      StdSeq::Quality qval;
      qval.quality_val(ctx.ev);
    }

#ifdef MKFIT_TRACE
    // The trace maps: the seeds of the iteration records and their truth, and the
    // truth of their tracks. Without a search there are no seeds.
    if (ctx.ev->currentSeedTracks_)
      ctx.ev->build_trace_maps_etc();
#endif

    printf("\n##### END Event %d ##### standard forward search\n\n", ctx.ev->evtID());
  }

  // Near-copy of collect_events_hlt() with ProcessEventStd() in place of
  // ProcessEventHlt(). See the comments there for why tbb::parallel_for and not
  // TBB_PARALLEL_FOR, and for what is and is not shared between slots.
  void Shell::collect_events_std(int ev_first, int ev_last, int n_thr,
                                 std::vector<const Event *> &out)
  {
    // The taps are correct only with one event in flight, see Shell::update_tap_mode().
    if (m_tap_mode && n_thr > 1) {
      printf("Shell::collect_events_std: tap mode is on, running one event in flight instead of %d.\n", n_thr);
      n_thr = 1;
    }

    const int n_ev = ev_last - ev_first + 1;
    out.assign(n_ev, nullptr);

    StdSeq::Quality::s_quality_sum.quality_reset();

    if (n_thr <= 1) {
      for (int i = 0; i < n_ev; ++i) {
        GoToEvent(ev_first + i);
        ProcessEventStd(m_ctx);
        out[i] = RelinquishEvent();
      }
      StdSeq::Quality::s_quality_sum.quality_print();
      return;
    }

    tbb::task_arena arena(n_thr);
    const int n_slots = arena.max_concurrency();

    std::vector<EvCtx> ctxs(n_slots);
    for (auto &c : ctxs) {
      c.ev  = new Event(0, Config::TrkInfo.n_layers());
      c.eoh = new EventOfHits(Config::TrkInfo);
      c.bld = new MkBuilder(Config::silent);
      c.fp  = fopen(m_in_file.c_str(), "r");
      if (c.fp == nullptr)
        throw std::runtime_error("collect_events_std: could not open input file for a worker slot");
    }

    m_data_file->rewind();
    if (ev_first > 1)
      m_data_file->skipNEvents(ev_first - 1);

    printf("\nShell::collect_events_std: %d events over %d slots (--num-thr-ev %d)\n\n",
           n_ev, n_slots, Config::numThreadsEvents);

    std::mutex read_mutex;
    int claimed = 0;
    const auto t_coll_beg = std::chrono::steady_clock::now();

    arena.execute([&]() {
      tbb::parallel_for(tbb::blocked_range<int>(0, n_ev, 1),
        [&](const tbb::blocked_range<int> &br) {
          const int slot = tbb::this_task_arena::current_thread_index();
          if (slot < 0 || slot >= n_slots)
            throw std::runtime_error("collect_events_std: task arena slot index out of range");
          EvCtx &ctx = ctxs[slot];

          for (int k = br.begin(); k != br.end(); ++k) {
            int idx;
            {
              std::lock_guard<std::mutex> rlock(read_mutex);
              idx = claimed++;
              ctx.ev->reset(ev_first + idx);
              ctx.ev->read_in(*m_data_file, ctx.fp);
            }

            StdSeq::loadHitsAndBeamSpot(*ctx.ev, *ctx.eoh);
            if (Config::useDeadModules)
              StdSeq::loadDeads(*ctx.eoh, m_deadvectors);

            ProcessEventStd(ctx);

            out[idx] = ctx.ev;
            ctx.ev = new Event(0, Config::TrkInfo.n_layers());
          }
        });
    });

    for (auto &c : ctxs) {
      delete c.ev;
      delete c.bld;
      delete c.eoh;
      if (c.fp) fclose(c.fp);
    }

    std::sort(out.begin(), out.end(),
              [](const Event *a, const Event *b) { return a->evtID() < b->evtID(); });

    const double t_coll = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_coll_beg).count();
    printf("\nShell::collect_events_std: %d events in %.2f s over %d slots\n\n",
           n_ev, t_coll, n_slots);

    StdSeq::Quality::s_quality_sum.quality_print();
  }

  // Driver: traced forward search over the configured event range, Events then
  // handed to AnRun.
  //
  // Intended for a sample with ordinary CMSSW iteration seeds, e.g.
  //   ./mkFit --input-file .../ntuple_ttbar_PU-p2.bin --geom CMS-phase2
  //     --seed-input cmssw --build-mimi --build-mimi-v2p2
  //     --num-iters-cmssw 1 --num-events 10 --shell
  //     --shell-command "gROOT->SetBatch(kTRUE)"
  //     --shell-command 's.TraceFwdSearch(10, "fwd", 4)'
  // (one line in the shell; the breaks above are only for readability)
  //
  // The canned AnRun analyses used by the Hlt driver are mostly about the
  // backward-search stage (stage 2) and are not run here. For the forward-search
  // pull work the Events are reachable from the interpreter as ar.m_ev_vec,
  // which is what the exploratory macros use.
#ifdef MKFIT_TRACE
  void Shell::TraceFwdSearch(int Nevents, const char *prefix, int n_thr) {
    std::vector<const Event*> ev_vec;

    int ev_first, ev_last;
    resolve_event_range(Nevents, ev_first, ev_last);
    if (n_thr < 0)
      n_thr = Config::numThreadsEvents;
    printf("\n######### Shell::TraceFwdSearch() -- events [%d, %d], n_thr = %d.\n\n",
           ev_first, ev_last, n_thr);

    collect_events_std(ev_first, ev_last, n_thr, ev_vec);

    AnRun *ar = new AnRun(*tracker_info());
    ar->SetPrefix(prefix);
    ar->SetupRdfEvent(ev_vec);

    ar->RunBasicSeedCandCheck();
    ar->RunSimTrackEfficiency();

    ar->DrawCanvasGroups();
    ar->WriteCanvasGroupsToFile();

    export_AnRun(ar);
  }

  // The trace of each event of the range, as TraceFwdSearch() runs it, reduced
  // to a digest (CmsJuice/Trace/interface/TraceDigest.h): one line per record vector with its
  // size and a hash of its contents, written to fname. Two builds trace the same
  // events identically when their files are equal. With a prefix, the events
  // then go through TraceFwdSearch()'s AnRun analysis, which writes <prefix>.root
  // and <prefix>.txt; without one they are deleted.
  void Shell::TraceDigest(int Nevents, const char *fname, const char *prefix, int n_thr) {
    std::vector<const Event*> ev_vec;

    int ev_first, ev_last;
    resolve_event_range(Nevents, ev_first, ev_last);
    if (n_thr < 0)
      n_thr = Config::numThreadsEvents;
    printf("\n######### Shell::TraceDigest() -- events [%d, %d], n_thr = %d, digest to %s.\n\n",
           ev_first, ev_last, n_thr, fname);

    collect_events_std(ev_first, ev_last, n_thr, ev_vec);

    FILE *f = fopen(fname, "w");
    if (f == nullptr)
      throw std::runtime_error(std::string("Shell::TraceDigest: can not open ") + fname);
    trace_digest::print_header(f);
    for (const Event *ev : ev_vec)
      trace_digest::print(f, *ev, ev->evtID());
    fclose(f);

    if (prefix == nullptr) {
      for (const Event *ev : ev_vec)
        delete ev;
      return;
    }

    AnRun *ar = new AnRun(*tracker_info());
    ar->SetPrefix(prefix);
    ar->SetupRdfEvent(ev_vec);

    ar->RunBasicSeedCandCheck();
    ar->RunSimTrackEfficiency();

    ar->DrawCanvasGroups();
    ar->WriteCanvasGroupsToFile();

    export_AnRun(ar);
  }

  void Shell::SetTraceTruthMode(int mode) {
    if (mode < 0 || mode > 2)
      throw std::runtime_error("Shell::SetTraceTruthMode: mode must be 0, 1 or 2");
    m_trace_truth_mode = mode;
    printf("Shell::SetTraceTruthMode: %d (%s)\n", mode,
           mode == 0 ? "truth from the Event at record time" :
           mode == 1 ? "no truth, as a plain TraceStore" : "no truth at record time, apply_trace_truth() after");
  }

  //===========================================================================
  // Trace files (RdfTrace/TraceFile.h): the layout of CmsJuice's MkFit package.
  //===========================================================================

  namespace {
    // The analyses of TraceReadFile() and TraceWriteFile(): the event-based ones
    // with parts that read the trace records alone.
    void run_trace_file_analyses(AnRun *ar) {
      ar->RunBasicSeedCandCheck();
      ar->RunSimTrackEfficiency();
      ar->Run_Stage2_RootState_QualityCheck();
      ar->Run_Stage2_RootState_Covariance_Check();

      ar->DrawCanvasGroups();
      ar->WriteCanvasGroupsToFile();
    }
  }

  void Shell::TraceReadFile(const char *fname, const char *digest_fname, const char *prefix,
                            const char *digest_truth_fname) {
    TraceReadFile(fname, digest_fname, prefix, digest_truth_fname, "tp");
  }

  void Shell::TraceReadFile(const char *fname, const char *digest_fname, const char *prefix,
                            const char *digest_truth_fname, const char *truth_source) {
    printf("\n######### Shell::TraceReadFile() -- %s\n\n", fname);

    const std::vector<EventFileEvent> fevs = event_file_events(fname);
    std::vector<Event *> evs;
    for (int i = 0; i < (int) fevs.size(); ++i)
      evs.push_back(new Event(i + 1, Config::TrkInfo.n_layers()));
    TraceFileLoadInfo li;
    try {
      li = trace_file_load(fname, fevs, [&](int i) -> TraceStore * { return evs[i]; });
    } catch (...) {
      for (Event *ev : evs)
        delete ev;
      throw;
    }
    printf("Shell::TraceReadFile: %d events, %lld records in %.2f s; %lld records not at the index of their id\n",
           (int) fevs.size(), li.n_records, li.seconds, li.n_id_misplaced);

    if (digest_fname) {
      FILE *f = fopen(digest_fname, "w");
      if (f == nullptr)
        throw std::runtime_error(std::string("Shell::TraceReadFile: can not open ") + digest_fname);
      fprintf(f, "# %s: %d traced events, loaded\n", fname, (int) fevs.size());
      for (int i = 0; i < (int) evs.size(); ++i)
        trace_digest::print_mkfittrace(f, *evs[i], fevs[i].key_string().c_str());
      fclose(f);
    }

    if (evs.empty()) {
      printf("Shell::TraceReadFile: no traced events in %s, nothing to analyse.\n", fname);
      return;
    }

    // The seeds, the tracks and the truth, as far as the file has them. With truth the records get it
    // (apply_trace_truth()) and the Event is left as ProcessEventStd() leaves it; without, the records stay as loaded.
    std::vector<EventFileExtras> extras;
    // Another geometry than this run's loads: the geometry lines below say so.
    const EventFileLoadInfo xi = event_file_load(fname, fevs, extras, truth_source ? truth_source : "tp", "", true);
    if (truth_source && std::string(truth_source) != "tp")
      printf("Shell::TraceReadFile: truth source '%s'\n", truth_source);
    printf("Shell::TraceReadFile: tracks %s (%d events), truth %s (%d events), inputs %s (%d events with hits, %d with "
           "inputs); %lld entries without an event; in %.2f s\n",
           xi.file_has_tracks ? "in the file" : "not in the file", xi.n_with_tracks,
           xi.file_has_truth ? "in the file" : "not in the file", xi.n_with_truth,
           xi.file_has_inputs ? "in the file" : "not in the file", xi.n_with_hits, xi.n_with_inputs, xi.n_orphans,
           xi.seconds);
    // The geometries the file carries, against the one of this run.
    const EventFileGeometry geom_here = event_file_geometry_of_config();
    {
      const std::vector<EventFileGeometry> geoms = event_file_geometries(fname);
      if (geoms.empty())
        printf("Shell::TraceReadFile: no geometry in the file; this run's: md5 %s, stamp '%s'\n", geom_here.md5.c_str(),
               geom_here.version.c_str());
      for (int g = 0; g < (int) geoms.size(); ++g)
        printf("Shell::TraceReadFile: geometry %d: md5 %s (of its bytes: %s), stamp '%s', %zu bytes; this run's: md5 %s, "
               "stamp '%s': %s\n",
               g, geoms[g].md5.c_str(), event_file_md5(geoms[g].bin).c_str(), geoms[g].version.c_str(),
               geoms[g].bin.size(), geom_here.md5.c_str(), geom_here.version.c_str(),
               geoms[g].md5 == geom_here.md5 ? "the same" : "DIFFERENT");
    }
    const int n_layers = Config::TrkInfo.n_layers();
    std::vector<std::string> ev_lines, in_lines;
    for (int i = 0; i < (int) evs.size(); ++i) {
      Event &ev = *evs[i];
      EventFileExtras &x = extras[i];
      event_file_set_event(ev, x, n_layers);
      printf("TRACEFILE hits %s %s\n", fevs[i].key_string().c_str(), event_file_hits_digest(ev).c_str());
      char buf[1024];
      if (x.has_inputs) {
        long long n_hits = 0;
        int n_lay = 0;
        for (const auto &l : x.inputs.layers) {
          n_hits += l.idx.size();
          n_lay += !l.idx.empty();
        }
        const BeamSpot &b = x.inputs.beam_spot;
        snprintf(buf, sizeof(buf),
                 "inputs: hits %lld in %d layers (index spaces: pixel %d, outer %d); beam spot x %.9g y %.9g z %.9g "
                 "sigma_z %.9g width_x %.9g width_y %.9g dxdz %.9g dydz %.9g; dead bins %zu; geometry md5 %s ('%s', %s)",
                 n_hits, n_lay, x.inputs.n_hits_pixel, x.inputs.n_hits_outer, b.x, b.y, b.z, b.sigmaZ, b.beamWidthX,
                 b.beamWidthY, b.dxdz, b.dydz, x.inputs.dead_layer.size(), x.inputs.geom_md5.c_str(),
                 x.inputs.geom_version.c_str(), x.inputs.geom_md5 == geom_here.md5 ? "this run's" : "NOT this run's");
      } else {
        snprintf(buf, sizeof(buf), "inputs: none%s", x.has_hits ? " (hits only)" : "");
      }
      in_lines.push_back(buf);
      if (!x.has_truth) {
        snprintf(buf, sizeof(buf), "seeds %s, no truth", x.has_seeds ? "loaded" : "absent");
        ev_lines.push_back(buf);
        continue;
      }
      long long n_hits = 0, n_hits_sim = 0;
      for (const auto &l : x.truth.layers) {
        n_hits += l.n_hits;
        n_hits_sim += l.hit.size();
      }
      int n_sims_hits = 0;
      for (const Track &t : ev.simTracks_)
        n_sims_hits += t.nFoundHits() > 0;
      // The seeds' sim tracks: from their hits, as the trace's truth uses them (Event::simInfoForCurrentSeed()),
      // against the writer's association (TruthSeeds, by the seed's label = its input index in cmsRun).
      std::map<int, const EventFileTruth::SeedSim *> by_seed;
      bool assoc = false;
      for (const auto &t : x.truth.seeds) {
        by_seed[t.seed] = &t;
        assoc = assoc || t.best_sim >= 0;
      }
      int n_lab = 0, n_sim = 0, n_best = 0, n_eq_sim = 0, n_eq_best = 0;
      for (int k = 0; k < (int) ev.seedTracks_.size(); ++k) {
        const int lab = ev.simInfoForCurrentSeed(k).label;
        n_lab += lab >= 0;
        auto it = by_seed.find(ev.seedTracks_[k].label());
        if (!assoc || it == by_seed.end())
          continue;
        n_sim += it->second->sim >= 0;
        n_best += it->second->best_sim >= 0;
        n_eq_sim += lab >= 0 && lab == it->second->sim;
        n_eq_best += lab >= 0 && lab == it->second->best_sim;
      }
      int n_meta_cand = 0, n_hm_match = 0, n_bk_sim = 0;
      for (const TrCandMeta &m : ev.trCandMetas_)
        n_meta_cand += m.sim >= 0;
      for (const TrHitMatch &m : ev.trHitMatches_)
        n_hm_match += m.mc_match;
      for (const TrBkFitUpdate &u : ev.trBkFitUpdates_)
        n_bk_sim += u.mc_track_id >= 0;
      snprintf(buf, sizeof(buf),
               "truth: hits %lld (index space), %lld with a sim track; sim tracks %d, %d with hits; "
               "seeds %d, %d with a sim label from their hits; association (TruthSeeds): %s sim %d (equal %d), best %d "
               "(equal %d); metas with a sim %d of %d; hit matches mc_match %d of %d; bkfit updates with a sim %d of %d",
               n_hits, n_hits_sim, (int) ev.simTracks_.size(), n_sims_hits, (int) ev.seedTracks_.size(), n_lab,
               assoc ? "" : "none,", n_sim, n_eq_sim, n_best, n_eq_best, n_meta_cand, (int) ev.trCandMetas_.size(),
               n_hm_match, (int) ev.trHitMatches_.size(), n_bk_sim, (int) ev.trBkFitUpdates_.size());
      ev_lines.push_back(buf);
    }

    if (digest_truth_fname) {
      FILE *f = fopen(digest_truth_fname, "w");
      if (f == nullptr)
        throw std::runtime_error(std::string("Shell::TraceReadFile: can not open ") + digest_truth_fname);
      fprintf(f, "# %s: %d traced events, loaded, with the file's truth applied\n", fname, (int) fevs.size());
      for (int i = 0; i < (int) evs.size(); ++i)
        trace_digest::print_mkfittrace(f, *evs[i], fevs[i].key_string().c_str());
      fclose(f);
    }

    AnRun *ar = new AnRun(*tracker_info());
    ar->SetPrefix(prefix);
    an_printf("### trace file %s, %d traced events, loaded in %.2f s\n", fname, (int) fevs.size(), li.seconds);
    for (int i = 0; i < (int) fevs.size(); ++i) {
      long long n = 0;
      for (int k = 0; k < 7; ++k)
        n += fevs[i].n_rec[k];
      an_printf("### trace file event %d: %s seeds_in=%d seeds=%d tracks=%d records=%lld\n", i + 1,
                fevs[i].key_string().c_str(), fevs[i].n_seeds_in, fevs[i].n_seeds, fevs[i].n_tracks, n);
      an_printf("### trace file event %d: %s\n", i + 1, ev_lines[i].c_str());
      an_printf("### trace file event %d: %s\n", i + 1, in_lines[i].c_str());
    }
    std::vector<const Event *> ev_vec(evs.begin(), evs.end());
    ar->SetupRdfEvent(ev_vec);

    run_trace_file_analyses(ar);

    export_AnRun(ar);
  }

  void Shell::TraceHitOriginReport(const char *fname, const char *out_fname, int rule, int file_event,
                                   bool with_sample, const char *prefix) {
    TraceHitOriginReport(fname, out_fname, rule, file_event, with_sample, prefix, "tp");
  }

  void Shell::TraceHitOriginReport(const char *fname, const char *out_fname, int rule, int file_event,
                                   bool with_sample, const char *prefix, const char *truth_source) {
    printf("\n######### Shell::TraceHitOriginReport() -- %s, rule %d, event %d\n\n", fname, rule, file_event);

    const std::vector<EventFileEvent> fevs = event_file_events(fname);
    if (file_event < 0 || file_event >= (int) fevs.size())
      throw std::runtime_error("Shell::TraceHitOriginReport: no traced event " + std::to_string(file_event) + " in " +
                               fname);
    std::vector<Event *> evs;
    for (int i = 0; i < (int) fevs.size(); ++i)
      evs.push_back(new Event(i + 1, Config::TrkInfo.n_layers()));
    TraceFileLoadInfo li;
    std::vector<EventFileExtras> extras;
    try {
      li = trace_file_load(fname, fevs, [&](int i) -> TraceStore * { return evs[i]; });
      event_file_load(fname, fevs, extras, truth_source ? truth_source : "tp", "", true);
      if (!extras[file_event].has_hit_origin || !extras[file_event].has_truth)
        throw std::runtime_error(std::string("Shell::TraceHitOriginReport: no hit origin or no truth for ") +
                                 fevs[file_event].key_string());
    } catch (...) {
      for (Event *ev : evs)
        delete ev;
      throw;
    }
    printf("Shell::TraceHitOriginReport: %d events, %lld records in %.2f s\n", (int) fevs.size(), li.n_records,
           li.seconds);

    const int n_layers = Config::TrkInfo.n_layers();
    std::vector<EventFileTruth> truth_w1(evs.size());
    for (int i = 0; i < (int) evs.size(); ++i) {
      truth_w1[i] = extras[i].truth;
      const long long n = extras[i].has_hit_origin ? event_file_apply_hit_origin_rule(extras[i], rule) : 0;
      printf("Shell::TraceHitOriginReport: %s: rule %d took the sim track of %lld hits\n",
             fevs[i].key_string().c_str(), rule, n);
      event_file_set_event(*evs[i], extras[i], n_layers);
    }

    const Event *sample = nullptr;
    if (with_sample) {
      int ev_first, ev_last;
      resolve_event_range(1, ev_first, ev_last);
      GoToEvent(ev_first);
      sample = m_ctx.ev;
      printf("Shell::TraceHitOriginReport: the sample's event %d as the same physics event\n", ev_first);
    }

    FILE *f = fopen(out_fname, "w");
    if (f == nullptr)
      throw std::runtime_error(std::string("Shell::TraceHitOriginReport: can not open ") + out_fname);
    fprintf(f, "# %s, traced event %d: %s\n", fname, file_event, fevs[file_event].key_string().c_str());
    if (sample)
      fprintf(f, "# sample: event %d of the Shell's data file\n", sample->evtID());
    trace_hit_origin_report(f, *evs[file_event], extras[file_event], truth_w1[file_event], rule, sample);
    fclose(f);
    printf("Shell::TraceHitOriginReport: report in %s\n", out_fname);

    if (!prefix) {
      for (Event *ev : evs)
        delete ev;
      return;
    }
    AnRun *ar = new AnRun(*tracker_info());
    ar->SetPrefix(prefix);
    an_printf("### trace file %s, %d traced events, hit-origin rule %d\n", fname, (int) fevs.size(), rule);
    std::vector<const Event *> ev_vec(evs.begin(), evs.end());
    ar->SetupRdfEvent(ev_vec);
    run_trace_file_analyses(ar);
    export_AnRun(ar);
  }

  void Shell::TraceWriteFile(int Nevents, const char *fname, const char *digest_fname, const char *prefix,
                             int content_mask, int n_thr) {
    std::vector<const Event *> ev_vec;

    int ev_first, ev_last;
    resolve_event_range(Nevents, ev_first, ev_last);
    if (n_thr < 0)
      n_thr = Config::numThreadsEvents;
    printf("\n######### Shell::TraceWriteFile() -- events [%d, %d], n_thr = %d, trace file %s.\n\n",
           ev_first, ev_last, n_thr, fname ? fname : "(none)");

    collect_events_std(ev_first, ev_last, n_thr, ev_vec);

    FILE *df = nullptr;
    if (digest_fname) {
      df = fopen(digest_fname, "w");
      if (df == nullptr)
        throw std::runtime_error(std::string("Shell::TraceWriteFile: can not open ") + digest_fname);
      fprintf(df, "# %d traced events, in memory\n", (int) ev_vec.size());
    }
    {
      std::unique_ptr<TraceFileWriter> w;
      EventFileGeometry geom;
      if (fname) {
        w = std::make_unique<TraceFileWriter>(fname);
        geom = event_file_geometry_of_config();
      }
      const auto t0 = std::chrono::steady_clock::now();
      long long n_rec = 0;
      for (const Event *ev : ev_vec) {
        EventFileEvent fe;
        fe.run = 1;
        fe.lumi = 1;
        fe.event = ev->evtID();
        fe.module = "mkFit";
        fe.n_seeds_in = ev->seedTracks_.size();
        fe.n_seeds = ev->trSeeds_.size();
        const TrackVec out_tracks = ev->allFinalTracks();
        fe.n_tracks = out_tracks.size();
        for (const Track &t : out_tracks)
          fe.out_labels.push_back(t.label());
        if (w) {
          const EventFileExtras x = trace_file_extras_of(*ev);
          fe.pass = w->write(*ev, fe, &x);
          w->write_geometry(fe, geom);
        }
        printf("TRACEFILE hits %s %s\n", fe.key_string().c_str(), event_file_hits_digest(*ev).c_str());
        if (df)
          trace_digest::print_mkfittrace(df, *ev, fe.key_string().c_str());
        n_rec += ev->trCandMetas_.size() + ev->trCandStages_.size() + ev->trCandStates_.size() +
                 ev->trLayerSearches_.size() + ev->trHitMatches_.size() + ev->trKalmanUpdates_.size() +
                 ev->trBkFitUpdates_.size();
      }
      if (w)
        w->close();
      printf("Shell::TraceWriteFile: %d events, %lld records%s%s in %.2f s\n", (int) ev_vec.size(), n_rec,
             fname ? " written into " : "", fname ? fname : "",
             std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    if (df)
      fclose(df);

    if (prefix == nullptr) {
      for (const Event *ev : ev_vec)
        delete ev;
      return;
    }

    AnRun *ar = new AnRun(*tracker_info());
    ar->SetContentMask(content_mask);
    ar->SetPrefix(prefix);
    ar->SetupRdfEvent(ev_vec);

    run_trace_file_analyses(ar);

    export_AnRun(ar);
  }

  void Shell::TraceCompareFile(const char *fname, int file_event, const char *prefix, int n_detail, int seed_mode) {
    TraceCompareFile(fname, file_event, prefix, n_detail, seed_mode, "tp", nullptr);
  }

  void Shell::TraceCompareFile(const char *fname, int file_event, const char *prefix, int n_detail, int seed_mode,
                               const char *truth_source, const char *an_prefix) {
    int ev_first, ev_last;
    resolve_event_range(1, ev_first, ev_last);
    printf("\n######### Shell::TraceCompareFile() -- event %d of the sample against traced event %d of %s, seed mode %d\n\n",
           ev_first, file_event, fname, seed_mode);

    // A: the traced event of the file, as TraceReadFile() leaves it.
    const std::vector<EventFileEvent> fevs = event_file_events(fname);
    if (file_event < 0 || file_event >= (int) fevs.size())
      throw std::runtime_error("Shell::TraceCompareFile: no traced event " + std::to_string(file_event) + " in " + fname);
    std::vector<std::unique_ptr<Event>> evs;
    for (int i = 0; i < (int) fevs.size(); ++i)
      evs.push_back(std::make_unique<Event>(i + 1, Config::TrkInfo.n_layers()));
    const TraceFileLoadInfo li = trace_file_load(fname, fevs, [&](int i) -> TraceStore * { return evs[i].get(); });
    std::vector<EventFileExtras> extras;
    event_file_load(fname, fevs, extras, truth_source ? truth_source : "tp", "", true);
    printf("Shell::TraceCompareFile: %d traced events, %lld records loaded in %.2f s; comparing %s\n",
           (int) fevs.size(), li.n_records, li.seconds, fevs[file_event].key_string().c_str());
    for (int i = 0; i < (int) evs.size(); ++i)
      if (i != file_event)
        evs[i]->clear_trace();
    Event &A = *evs[file_event];
    event_file_set_event(A, extras[file_event], Config::TrkInfo.n_layers());

    // B: this Shell's event, traced as TraceWriteFile() traces it, its current seeds its own.
    Event *B = nullptr;
    if (seed_mode == 1) {
      GoToEvent(ev_first);
      const int n_bad =
          trace_compare_map_tracks_to_b(extras[file_event].seeds, *m_ctx.ev, m_ctx.seeds, &extras[file_event]);
      printf("Shell::TraceCompareFile: %d seeds from the file, %d with a hit this event lacks\n",
             (int) m_ctx.seeds.size(), n_bad);
      if (n_bad > 0)
        throw std::runtime_error("Shell::TraceCompareFile: the file's seeds do not map onto this event's hits");
      m_preset_seeds_cleaned = true;
      ProcessEventStd(m_ctx, SS_PreSet);
      m_preset_seeds_cleaned = false;
      B = RelinquishEvent();
    } else if (seed_mode == 2) {
      // The sample's seeds, labelled by their index as cmsRun labels its seeds (MkFitSeedConverter), instead of
      // by their sim track (writeMemoryFile).
      GoToEvent(ev_first);
      m_ctx.ev->relabelSeedTracksSequentially();
      ProcessEventStd(m_ctx);
      B = RelinquishEvent();
    } else {
      std::vector<const Event *> ev_vec;
      collect_events_std(ev_first, ev_first, 1, ev_vec);
      B = const_cast<Event *>(ev_vec.at(0));
    }
    B->setCurrentSeedTracks(B->trSeeds_);

    TraceCompareOptions opt;
    opt.prefix = prefix;
    opt.a_name = "traced event " + fevs[file_event].key_string() + " of " + fname;
    opt.b_name = "event " + std::to_string(ev_first) + " of " + m_in_file + ", traced here with " +
                 (seed_mode == 1   ? "the file's cleaned seeds"
                  : seed_mode == 2 ? "the sample's seeds, labelled by their index"
                                   : "the sample's seeds");
    opt.n_detail = n_detail;
    trace_compare_same_event(A, extras[file_event], *B, opt);

    if (an_prefix) {
      AnRun *ar = new AnRun(*tracker_info());
      ar->SetPrefix(an_prefix);
      an_printf("### %s, traced here with seed mode %d, with the sample's truth\n", opt.b_name.c_str(), seed_mode);
      std::vector<const Event *> ev_vec{B};
      ar->SetupRdfEvent(ev_vec);
      run_trace_file_analyses(ar);
      export_AnRun(ar);
      return;  // B belongs to the AnRun's events now
    }
    delete B;
  }

  void Shell::TraceTruthCompare(const char *fname, const char *truth_source, const char *prefix, int file_event) {
    int ev_first, ev_last;
    resolve_event_range(1, ev_first, ev_last);
    printf("\n######### Shell::TraceTruthCompare() -- truth '%s' of traced event %d of %s against event %d of the "
           "sample\n\n",
           truth_source, file_event, fname, ev_first);

    // A: the traced event of the file with the chosen truth.
    const std::vector<EventFileEvent> fevs = event_file_events(fname);
    if (file_event < 0 || file_event >= (int) fevs.size())
      throw std::runtime_error("Shell::TraceTruthCompare: no traced event " + std::to_string(file_event) + " in " +
                               fname);
    std::vector<std::unique_ptr<Event>> evs;
    for (int i = 0; i < (int) fevs.size(); ++i)
      evs.push_back(std::make_unique<Event>(i + 1, Config::TrkInfo.n_layers()));
    trace_file_load(fname, fevs, [&](int i) -> TraceStore * { return evs[i].get(); });
    std::vector<EventFileExtras> extras;
    const EventFileLoadInfo xi = event_file_load(fname, fevs, extras, truth_source, "", true);
    for (int i = 0; i < (int) evs.size(); ++i)
      if (i != file_event)
        evs[i]->clear_trace();
    EventFileExtras &xa = extras[file_event];
    if (!xa.has_truth)
      throw std::runtime_error("Shell::TraceTruthCompare: no truth '" + std::string(truth_source) + "' for " +
                               fevs[file_event].key_string());
    std::string srcs;
    for (const auto &s : event_file_truth_sources(fname))
      srcs += " " + s;
    printf("Shell::TraceTruthCompare: the file's truth sources:%s; read '%s'\n", srcs.c_str(), xi.truth_source.c_str());
    Event &A = *evs[file_event];
    // The truth tables as the file has them, before event_file_set_event() filters the sim tracks' hits.
    const EventFileExtras xa_raw = xa;
    event_file_set_event(A, xa, Config::TrkInfo.n_layers());

    // B: the sample's event as read, then traced with the file's cleaned seeds.
    GoToEvent(ev_first);
    TraceTruthCompareOptions topt;
    topt.prefix = prefix;
    topt.a_name = "traced event " + fevs[file_event].key_string() + " of " + fname;
    topt.b_name = "event " + std::to_string(ev_first) + " of " + m_in_file;
    trace_truth_compare_sample(xa_raw, *m_ctx.ev, topt);
    printf("Shell::TraceTruthCompare: the truth comparison in %s-truth.txt\n", prefix);

    const int n_bad = trace_compare_map_tracks_to_b(xa.seeds, *m_ctx.ev, m_ctx.seeds, &xa);
    if (n_bad > 0)
      throw std::runtime_error("Shell::TraceTruthCompare: the file's seeds do not map onto this event's hits");
    m_preset_seeds_cleaned = true;
    ProcessEventStd(m_ctx, SS_PreSet);
    m_preset_seeds_cleaned = false;
    std::unique_ptr<Event> B(RelinquishEvent());
    B->setCurrentSeedTracks(B->trSeeds_);

    const std::string ename = std::string(prefix) + "-eff.txt";
    FILE *f = fopen(ename.c_str(), "w");
    if (f == nullptr)
      throw std::runtime_error("Shell::TraceTruthCompare: can not open " + ename);
    fprintf(f, "# output tracks and sim tracks: A %s with truth '%s'; B %s traced with A's cleaned seeds, with the "
            "sample's truth\n",
            topt.a_name.c_str(), xi.truth_source.c_str(), topt.b_name.c_str());
    for (int mtv = 0; mtv < 2; ++mtv) {
      for (int side = 0; side < 2; ++side) {
        const Event &E = side == 0 ? A : *B;
        const TraceTrackSimSummary u = trace_track_sim_summary(E, mtv);
        char line[640];
        snprintf(line, sizeof(line),
                 "%s %s: output tracks %lld, fake %lld (%.2f%%); with pT > 0.9, |eta| < 2.5: %lld, fake %lld (%.2f%%); "
                 "sim tracks %zu, selected %lld, found %lld (%.2f%%), with more than one track %lld\n",
                 mtv ? "MTV-like rule" : "default rule", side == 0 ? "A" : "B", u.n_trk, u.n_fake,
                 u.n_trk ? 100. * u.n_fake / u.n_trk : 0., u.n_sel, u.n_sel_fake,
                 u.n_sel ? 100. * u.n_sel_fake / u.n_sel : 0., E.simTracks_.size(), u.s_sel, u.s_found,
                 u.s_sel ? 100. * u.s_found / u.s_sel : 0., u.s_dup);
        fputs(line, f);
        printf("TRUTHCOMPARE %s", line);
      }
    }
    // The selected sim tracks of each side, found or not, by index, which pairs the same particles only when the
    // file's truth source numbers the TrackingParticles as the sample's tracking ntuple does ("sim" numbers SimTracks).
    const TraceTrackSimSummary ua = trace_track_sim_summary(A, false), ub = trace_track_sim_summary(*B, false);
    long long n_sel_both = 0, n_sel_a = 0, n_sel_b = 0, n_found_both = 0, n_found_a = 0, n_found_b = 0;
    const int ns = std::min(A.simTracks_.size(), B->simTracks_.size());
    fprintf(f, "# default rule, sim tracks selected by one side or found by one side: SIM idx sel_A sel_B found_A "
            "found_B pT eta prod\n");
    for (int s = 0; s < ns; ++s) {
      const bool sa = trace_sim_track_selected(A, s), sb = trace_sim_track_selected(*B, s);
      const bool fa = sa && ua.n_assoc[s] > 0, fb = sb && ub.n_assoc[s] > 0;
      n_sel_both += sa && sb;
      n_sel_a += sa && !sb;
      n_sel_b += sb && !sa;
      n_found_both += fa && fb;
      n_found_a += fa && !fb;
      n_found_b += fb && !fa;
      if (sa != sb || fa != fb)
        fprintf(f, "SIM %d %d %d %d %d %.4f %.4f %d\n", s, sa, sb, fa, fb, B->simTracks_[s].pT(),
                B->simTracks_[s].momEta(), (int)B->simTracks_[s].prodType());
    }
    char line[512];
    snprintf(line, sizeof(line),
             "default rule, sim tracks by index: selected by both %lld, A only %lld, B only %lld; found by both %lld, "
             "A only %lld, B only %lld\n",
             n_sel_both, n_sel_a, n_sel_b, n_found_both, n_found_a, n_found_b);
    fputs(line, f);
    printf("TRUTHCOMPARE %s", line);
    fclose(f);
  }

  bool Shell::TraceFileWriteGeometry(const char *fname, const char *out_bin, int i) {
    const std::vector<EventFileGeometry> geoms = event_file_geometries(fname);
    if (i < 0 || i >= (int) geoms.size()) {
      printf("Shell::TraceFileWriteGeometry: %s has %zu geometries, no number %d\n", fname, geoms.size(), i);
      return false;
    }
    const EventFileGeometry &g = geoms[i];
    FILE *f = fopen(out_bin, "wb");
    if (f == nullptr)
      throw std::runtime_error(std::string("Shell::TraceFileWriteGeometry: can not open ") + out_bin);
    const bool ok = fwrite(g.bin.data(), 1, g.bin.size(), f) == g.bin.size();
    fclose(f);
    if (!ok)
      throw std::runtime_error(std::string("Shell::TraceFileWriteGeometry: can not write ") + out_bin);
    const EventFileGeometry here = event_file_geometry_of_config();
    printf("Shell::TraceFileWriteGeometry: %s: geometry %d of %zu, stamp '%s', %zu bytes, md5 %s (of its bytes: %s), "
           "written to %s; this run's geometry: md5 %s, stamp '%s': %s\n",
           fname, i, geoms.size(), g.version.c_str(), g.bin.size(), g.md5.c_str(), event_file_md5(g.bin).c_str(),
           out_bin, here.md5.c_str(), here.version.c_str(), g.md5 == here.md5 ? "the same" : "different");
    return true;
  }
#endif

  //===========================================================================
  // Event files (EventFile/EventFile.h), in every build with ROOT.
  //===========================================================================

  namespace {
    // FNV-1a over each track's label, state (parameters, the 15 covariance terms, charge), chi2, score and hits, for
    // comparing two loads of the same tracks.
    unsigned long long event_file_tracks_hash(const TrackVec &tv) {
      unsigned long long h = 0xcbf29ce484222325ull;
      auto add = [&](const void *p, std::size_t n) {
        const unsigned char *c = static_cast<const unsigned char *>(p);
        for (std::size_t i = 0; i < n; ++i) {
          h ^= c[i];
          h *= 0x100000001b3ull;
        }
      };
      for (const Track &t : tv) {
        const int label = t.label(), n_hits = t.nTotalHits();
        const short charge = t.state().charge;
        const float cs[2] = {t.chi2(), t.score()};
        add(&label, sizeof(label));
        add(t.state().parArray(), 6 * sizeof(float));
        add(t.state().errArray(), 15 * sizeof(float));
        add(&charge, sizeof(charge));
        add(cs, sizeof(cs));
        add(&n_hits, sizeof(n_hits));
        for (int k = 0; k < n_hits; ++k) {
          const int lh[2] = {t.getHitLyr(k), t.getHitIdx(k)};
          add(lh, sizeof(lh));
        }
      }
      return h;
    }
  }  // namespace

  void Shell::EventFileRead(const char *fname, const char *truth_source, const char *module,
                            bool allow_other_geometry) {
    const std::string mod = module ? module : "";
    printf("\n######### Shell::EventFileRead() -- %s, module '%s'\n\n", fname, mod.c_str());

    const std::vector<EventFileEvent> fevs = event_file_events(fname, mod);
    std::vector<EventFileExtras> extras;
    const EventFileLoadInfo xi =
        event_file_load(fname, fevs, extras, truth_source ? truth_source : "tp", mod, allow_other_geometry);
    printf("Shell::EventFileRead: %d events (from %s); tracks %s, truth '%s' %s (%d events), inputs %s (%d with "
           "hits, %d with inputs), input seeds %s (%d events), output tracks %s (%d events), module config %s (%d "
           "events), hit origin %s (%d events); %lld entries without an event; in %.2f s\n",
           (int) fevs.size(), fevs.empty() ? "none listed" : fevs.front().has_trace ? "Events" : "Inputs",
           xi.file_has_tracks ? "in the file" : "not in the file", truth_source ? truth_source : "tp",
           xi.file_has_truth ? "in the file" : "not in the file", xi.n_with_truth,
           xi.file_has_inputs ? "in the file" : "not in the file", xi.n_with_hits, xi.n_with_inputs,
           xi.file_has_input_seeds ? "in the file" : "not in the file", xi.n_with_input_seeds,
           xi.file_has_output_tracks ? "in the file" : "not in the file", xi.n_with_output_tracks,
           xi.file_has_module_config ? "in the file" : "not in the file", xi.n_with_module_config,
           xi.file_has_hit_origin ? "in the file" : "not in the file", xi.n_with_hit_origin, xi.n_orphans,
           xi.seconds);
    const EventFileGeometry geom_here = event_file_geometry_of_config();
    {
      const std::vector<EventFileGeometry> geoms = event_file_geometries(fname);
      if (geoms.empty())
        printf("Shell::EventFileRead: no geometry in the file; this run's: md5 %s, stamp '%s'\n", geom_here.md5.c_str(),
               geom_here.version.c_str());
      for (int g = 0; g < (int) geoms.size(); ++g)
        printf("Shell::EventFileRead: geometry %d: md5 %s (of its bytes: %s), stamp '%s', %zu bytes; this run's: md5 "
               "%s, stamp '%s': %s\n",
               g, geoms[g].md5.c_str(), event_file_md5(geoms[g].bin).c_str(), geoms[g].version.c_str(),
               geoms[g].bin.size(), geom_here.md5.c_str(), geom_here.version.c_str(),
               geoms[g].md5 == geom_here.md5 ? "the same" : "DIFFERENT");
    }

    // The settings of each module, once, in the order of the modules' first events.
    {
      std::set<std::string> done;
      for (int i = 0; i < (int) fevs.size(); ++i) {
        if (!done.insert(fevs[i].module).second)
          continue;
        const EventFileModuleConfig &c = extras[i].module_config;
        if (extras[i].has_module_config)
          printf("EVENTFILE-CONFIG %s: json_path '%s' json_md5 %s building_routine '%s' seed_cleaning %d "
                 "remove_duplicates %d backward_fit_in_cmssw %d\n",
                 fevs[i].module.c_str(), c.json_path.c_str(), c.json_md5.c_str(), c.building_routine.c_str(),
                 c.seed_cleaning, c.remove_duplicates, c.backward_fit_in_cmssw);
        else
          printf("EVENTFILE-CONFIG %s: none in the file\n", fevs[i].module.c_str());
      }
    }

    const int n_layers = Config::TrkInfo.n_layers();
    for (int i = 0; i < (int) fevs.size(); ++i) {
      // One Event at a time.
      Event ev(i + 1, n_layers);
      EventFileExtras &x = extras[i];
      event_file_set_event(ev, x, n_layers);
      long long n_pix = 0, n_out = 0;
      for (const auto &l : x.inputs.layers) {
        const bool pix = l.layer >= 0 && l.layer < n_layers && Config::TrkInfo[l.layer].is_pixel();
        (pix ? n_pix : n_out) += l.idx.size();
      }
      const BeamSpot &b = ev.beamSpot_;
      printf("EVENTFILE %s %s: hits pixel %lld outer %lld (index spaces %d, %d)%s; beam spot x %.9g y %.9g z %.9g "
             "sigma_z %.9g; input seeds %s%zu (n_seeds_in %d, hash %016llx); output tracks %s%zu (hash %016llx); "
             "seeds in the Event %zu (hash %016llx); sim tracks %zu%s (hash %016llx); %s\n",
             fevs[i].key_string().c_str(), x.has_trace ? "trace" : "no-trace", n_pix, n_out, x.inputs.n_hits_pixel,
             x.inputs.n_hits_outer, x.has_hits ? "" : " (no Hits)", b.x, b.y, b.z, b.sigmaZ,
             x.has_input_seeds ? "" : "none, ", x.input_seeds.size(), fevs[i].n_seeds_in,
             event_file_tracks_hash(x.input_seeds), x.has_output_tracks ? "" : "none, ", x.output_tracks.size(),
             event_file_tracks_hash(x.output_tracks), ev.seedTracks_.size(), event_file_tracks_hash(ev.seedTracks_),
             ev.simTracks_.size(), x.has_truth ? "" : " (no truth)", event_file_tracks_hash(ev.simTracks_),
             event_file_hits_digest(ev).c_str());
      // The positions of the tracks' hits through the file's indices, as CmsJuice's writer prints them through
      // CMSSW's (MKFITJUICE hitpos).
      const std::pair<const char *, const TrackVec *> tables[4] = {
          {"InputSeeds", x.has_input_seeds ? &x.input_seeds : nullptr},
          {"OutputTracks", x.has_output_tracks ? &x.output_tracks : nullptr},
          {"Seeds", x.has_seeds ? &x.seeds : nullptr},
          {"Tracks", x.has_tracks ? &x.tracks : nullptr}};
      for (const auto &[table, tv] : tables) {
        if (!tv)
          continue;
        const EventFileHitPositions p = event_file_hit_positions(*tv, ev);
        printf("EVENTFILE hitpos %u:%u:%llu %s %s pass=%d tracks=%lld hits=%lld hash=%016llx\n", fevs[i].run,
               fevs[i].lumi, (unsigned long long) fevs[i].event, fevs[i].module.c_str(), table, fevs[i].pass,
               p.n_tracks, p.n_hits, (unsigned long long) p.hash);
      }
      // The Event has copied what it needs; free this event's extras before the next one.
      x = EventFileExtras();
    }
  }

  #pragma endregion Standard forward search, traced

} // end namespace mkfit
