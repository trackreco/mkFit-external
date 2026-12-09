#include "RecoTracker/MkFitCore/standalone/TrackExtra.h"
#include "RecoTracker/MkFitCore/standalone/ConfigStandalone.h"

//#define DEBUG
#include "RecoTracker/MkFitCore/src/Debug.h"

namespace mkfit {

  //==============================================================================
  // TrackExtra
  //==============================================================================

  void TrackExtra::findMatchingSeedHits(const Track& reco_trk,
                                        const Track& seed_trk,
                                        const std::vector<HitVec>& layerHits) {
    // outer loop over reco hits
    for (int reco_ihit = 0; reco_ihit < reco_trk.nTotalHits(); ++reco_ihit) {
      const int reco_lyr = reco_trk.getHitLyr(reco_ihit);
      const int reco_idx = reco_trk.getHitIdx(reco_ihit);

      // ensure layer exists
      if (reco_lyr < 0)
        continue;

      // make sure it is a real hit
      if ((reco_idx < 0) || (static_cast<size_t>(reco_idx) >= layerHits[reco_lyr].size()))
        continue;

      // inner loop over seed hits
      for (int seed_ihit = 0; seed_ihit < seed_trk.nTotalHits(); ++seed_ihit) {
        const int seed_lyr = seed_trk.getHitLyr(seed_ihit);
        const int seed_idx = seed_trk.getHitIdx(seed_ihit);

        // ensure layer exists
        if (seed_lyr < 0)
          continue;

        // check that lyrs are the same
        if (reco_lyr != seed_lyr)
          continue;

        // make sure it is a real hit
        if ((seed_idx < 0) || (static_cast<size_t>(seed_idx) >= layerHits[seed_lyr].size()))
          continue;

        // finally, emplace if idx is the same
        if (reco_idx == seed_idx)
          matchedSeedHits_.emplace_back(seed_idx, seed_lyr);
      }
    }
  }

  bool TrackExtra::isSeedHit(const int lyr, const int idx) const {
    return (std::find_if(matchedSeedHits_.begin(), matchedSeedHits_.end(), [=](const auto& matchedSeedHit) {
              return ((matchedSeedHit.layer == lyr) && (matchedSeedHit.index == idx));
            }) != matchedSeedHits_.end());
  }

  int TrackExtra::modifyRefTrackID(const int foundHits,
                                   const int minHits,
                                   const TrackVec& reftracks,
                                   const int trueID,
                                   const int duplicate,
                                   int refTrackID) {
    // Modify refTrackID based on nMinHits and findability
    if (duplicate) {
      refTrackID = -10;
    } else {
      if (refTrackID >= 0) {
        if (reftracks[refTrackID].isFindable()) {
          if (foundHits < minHits)
            refTrackID = -2;
          //else                     refTrackID = refTrackID;
        } else  // ref track is not findable
        {
          if (foundHits < minHits)
            refTrackID = -3;
          else
            refTrackID = -4;
        }
      } else if (refTrackID == -1) {
        if (trueID >= 0) {
          if (reftracks[trueID].isFindable()) {
            if (foundHits < minHits)
              refTrackID = -5;
            //else                     refTrackID = refTrackID;
          } else  // sim track is not findable
          {
            if (foundHits < minHits)
              refTrackID = -6;
            else
              refTrackID = -7;
          }
        } else {
          if (foundHits < minHits)
            refTrackID = -8;
          else
            refTrackID = -9;
        }
      }
    }
    return refTrackID;
  }

  // Generic 50% reco to sim matching after seed
  void TrackExtra::setMCTrackIDInfo(const Track& trk,
                                    const std::vector<HitVec>& layerHits,
                                    const MCHitInfoVec& globalHitInfo,
                                    const TrackVec& simtracks,
                                    const bool isSeed,
                                    const bool isPure) {
    dprintf("TrackExtra::setMCTrackIDInfo for track with label %d, total hits %d, found hits %d\n",
            trk.label(),
            trk.nTotalHits(),
            trk.nFoundHits());

    std::vector<int> mcTrackIDs;         // vector of found mcTrackIDs on reco track
    int nSeedHits = nMatchedSeedHits();  // count seed hits

    // loop over all hits stored in reco track, storing valid mcTrackIDs
    for (int ihit = 0; ihit < trk.nTotalHits(); ++ihit) {
      const int lyr = trk.getHitLyr(ihit);
      const int idx = trk.getHitIdx(ihit);

      // ensure layer exists
      if (lyr < 0)
        continue;

      // skip seed layers (unless, of course, we are validating the seed tracks themselves)
      if (!Config::mtvLikeValidation && !isSeed && isSeedHit(lyr, idx))
        continue;

      // make sure it is a real hit
      if ((idx >= 0) && (static_cast<size_t>(idx) < layerHits[lyr].size())) {
        // get mchitid and then get mcTrackID
        const int mchitid = layerHits[lyr][idx].mcHitID();
        mcTrackIDs.push_back(globalHitInfo[mchitid].mcTrackID());

        dprintf("  ihit=%3d   trk.hit_idx=%4d  trk.hit_lyr=%2d   mchitid=%4d  mctrkid=%3d\n",
                ihit,
                idx,
                lyr,
                mchitid,
                globalHitInfo[mchitid].mcTrackID());
      } else {
        dprintf("  ihit=%3d   trk.hit_idx=%4d  trk.hit_lyr=%2d\n", ihit, idx, lyr);
      }
    }

    int mccount = 0;          // count up the mcTrackID with the largest count
    int mcTrackID = -1;       // initialize mcTrackID
    if (!mcTrackIDs.empty())  // protection against tracks which do not make it past the seed
    {
      // sorted list ensures that mcTrackIDs are counted properly
      std::sort(mcTrackIDs.begin(), mcTrackIDs.end());

      // don't count bad mcTrackIDs (id < 0)
      mcTrackIDs.erase(std::remove_if(mcTrackIDs.begin(), mcTrackIDs.end(), [](const int id) { return id < 0; }),
                       mcTrackIDs.end());

      int n_ids = mcTrackIDs.size();
      int i = 0;
      while (i < n_ids) {
        int j = i + 1;
        while (j < n_ids && mcTrackIDs[j] == mcTrackIDs[i])
          ++j;

        int n = j - i;
        if (mcTrackIDs[i] >= 0 && n > mccount) {
          mcTrackID = mcTrackIDs[i];
          mccount = n;
        }
        i = j;
      }

      // total found hits in hit index array, excluding seed if necessary
      const int nCandHits = ((Config::mtvLikeValidation || isSeed) ? trk.nFoundHits() : trk.nFoundHits() - nSeedHits);

      // 75% or 50% matching criterion
      if ((Config::mtvLikeValidation ? (4 * mccount > 3 * nCandHits) : (2 * mccount >= nCandHits))) {
        // require that most matched is the mcTrackID!
        if (isPure) {
          if (mcTrackID == seedID_)
            mcTrackID_ = mcTrackID;
          else
            mcTrackID_ = -1;  // somehow, this guy followed another simtrack!
        } else {
          mcTrackID_ = mcTrackID;
        }
      } else  // failed 50% matching criteria
      {
        mcTrackID_ = -1;
      }

      // recount matched hits for pure sim tracks if reco track is unmatched
      if (isPure && mcTrackID == -1) {
        mccount = 0;
        for (auto id : mcTrackIDs) {
          if (id == seedID_)
            mccount++;
        }
      }

      // store matched hit info
      nHitsMatched_ = mccount;
      fracHitsMatched_ = float(nHitsMatched_) / float(nCandHits);
    } else {
      mcTrackID_ = mcTrackID;  // defaults from -1!
      nHitsMatched_ = -99;
      fracHitsMatched_ = -99.f;
    }

    // Modify mcTrackID based on length of track (excluding seed tracks, of course) and findability
    if (!isSeed) {
      mcTrackID_ = modifyRefTrackID(trk.nFoundHits() - nSeedHits,
                                    Config::nMinFoundHits - nSeedHits,
                                    simtracks,
                                    (isPure ? seedID_ : -1),
                                    trk.getDuplicateValue(),
                                    mcTrackID_);
    }

    dprint("Track " << trk.label() << " best mc track " << mcTrackID_ << " count " << mccount << "/"
                    << trk.nFoundHits());
  }

}  // namespace mkfit
