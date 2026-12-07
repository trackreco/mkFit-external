#ifndef RecoTracker_MkFitCMS_standalone_MkStandaloneSeqs_h
#define RecoTracker_MkFitCMS_standalone_MkStandaloneSeqs_h

#include <vector>
#include <map>

namespace mkfit {

  class EventOfHits;
  class Track;
  typedef std::vector<Track> TrackVec;

  class Event;

  namespace StdSeq {

    void loadHitsAndBeamSpot(Event &ev, EventOfHits &eoh);

    void dump_simtracks(Event *event);
    void track_print(Event *event, const Track &t, const char *pref);

    // Validation quality & ROOT
    //--------------------------

    struct Quality {
      int m_cnt = 0, m_cnt1 = 0, m_cnt2 = 0, m_cnt_8 = 0, m_cnt1_8 = 0, m_cnt2_8 = 0, m_cnt_nomc = 0;

      void quality_val(Event *event);
      void quality_reset();
      void quality_process(Event *event, Track &tkcand, const int itrack, std::map<int, int> &cmsswLabelToPos);
      void quality_print();

      static Quality s_quality_sum;
      static void add_to_quality_sum(const Quality &q);
    };

    void prep_simtracks(Event *event);

  }  // namespace StdSeq

}  // namespace mkfit

#endif
