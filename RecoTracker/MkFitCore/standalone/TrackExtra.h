#ifndef RecoTracker_MkFitCore_standalone_TrackExtra_h
#define RecoTracker_MkFitCore_standalone_TrackExtra_h

#include "RecoTracker/MkFitCore/interface/Track.h"

#include <map>
#include <unordered_set>

namespace mkfit {

  typedef std::map<int, std::map<int, std::vector<int>>> LayIdxIDVecMapMap;
  typedef std::map<int, std::unordered_set<int>> TrkIDLaySetMap;

  //==============================================================================
  // TrackExtra
  //==============================================================================

  class TrackExtra;
  typedef std::vector<TrackExtra> TrackExtraVec;

  class TrackExtra {
  public:
    TrackExtra() : seedID_(std::numeric_limits<int>::max()) {}
    TrackExtra(int seedID) : seedID_(seedID) {}

    int modifyRefTrackID(const int foundHits,
                         const int minHits,
                         const TrackVec& reftracks,
                         const int trueID,
                         const int duplicate,
                         int refTrackID);
    void setMCTrackIDInfo(const Track& trk,
                          const std::vector<HitVec>& layerHits,
                          const MCHitInfoVec& globalHitInfo,
                          const TrackVec& simtracks,
                          const bool isSeed,
                          const bool isPure);
    int mcTrackID() const { return mcTrackID_; }
    int nHitsMatched() const { return nHitsMatched_; }
    float fracHitsMatched() const { return fracHitsMatched_; }
    int seedID() const { return seedID_; }
    void findMatchingSeedHits(const Track& reco_trk, const Track& seed_trk, const std::vector<HitVec>& layerHits);
    bool isSeedHit(const int lyr, const int idx) const;
    int nMatchedSeedHits() const { return matchedSeedHits_.size(); }

  private:
    friend class Track;

    int mcTrackID_;
    int nHitsMatched_;
    float fracHitsMatched_;
    int seedID_;
    HoTVec matchedSeedHits_;
  };

  typedef std::vector<TrackState> TSVec;

}  // namespace mkfit

#endif
