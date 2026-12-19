#ifndef RecoTracker_MkFitCore_standalone_DataFormats_RntStructs_h
#define RecoTracker_MkFitCore_standalone_DataFormats_RntStructs_h

#include "RecoTracker/MkFitCore/interface/IdxChi2List.h"
#include "RecoTracker/MkFitCore/interface/TrackState.h"

// The basic kine structs (EVec3, EBiVec3, PropInfo), the trace records
// (TrCandMeta ... TrKalmanUpdate) and the store the trace hooks write them into
// are in CmsJuice/Trace, which MkFitCore's interface/Trace.h includes.
#include "RecoTracker/MkFitCore/interface/Trace.h"

#include "ROOT/REveVector.hxx"

/*
#include "Math/Point3D.h"
#include "Math/Vector3D.h"
#include "Math/SMatrix.h"

typedef ROOT::Math::SMatrix<float, 6, 6, ROOT::Math::MatRepSym<float, 6> > SMatrixSym66;

// From CMSSW data formats
/// point in space with cartesian internal representation
typedef ROOT::Math::PositionVector3D<ROOT::Math::Cartesian3D<float> > XYZPointF;
/// spatial vector with cartesian internal representation
typedef ROOT::Math::DisplacementVector3D<ROOT::Math::Cartesian3D<float> > XYZVectorF;
/// spatial vector with cylindrical internal representation using pseudorapidity
typedef ROOT::Math::DisplacementVector3D<ROOT::Math::CylindricalEta3D<float> > RhoEtaPhiVectorF;
/// spatial vector with polar internal representation
/// WARNING: ROOT dictionary not provided for the type below
// typedef ROOT::Math::DisplacementVector3D<ROOT::Math::Polar3D<float> > RThetaPhiVectorF;
*/

//==============================================================
// Oldish RntDumper into TTree / RNTuple, from selectHitIndices
//==============================================================

struct HeaderLayer {
  int event, iter_idx, iter_algo, eta_region, layer;
  float qb_min, qb_max;  // qbar layer limits, r for barrel, z for endcap
  bool is_barrel, is_pix, is_stereo;
};

struct SimSeedInfo {
  EBiVec3 s_sim;
  EBiVec3 s_seed;
  int sim_lbl, seed_lbl, seed_idx;
  int n_hits, n_match;
  bool has_sim = false;

  float good_frac() const { return (float)n_match / n_hits; }
};

struct BinSearch {
  float phi, dphi, q, dq;
  short unsigned int p1, p2, q1, q2;
  short int wsr;
  bool wsr_in_gap;
  bool has_nans = false;

  bool nan_check();
};

struct HitInfo {
  EVec3 hit_pos;
  float hit_q, hit_qhalflen, hit_qbar, hit_phi;
  int hit_lbl;
};

struct HitMatchInfo : public HitInfo {
  EVec3 trk_pos, trk_mom;
  float ddq, ddphi;
  float chi2_true;
  int hit_index;
  bool match;
  bool presel;
  bool prop_ok;
  bool has_ic2list{false};
  mkfit::IdxChi2List ic2list;

  bool accept() const { return presel && prop_ok; }
};

struct CandInfo {
  SimSeedInfo ssi;
  EBiVec3 s_ctr;
  PropInfo ps_min, ps_max;
  BinSearch bso;
  BinSearch bsn;
  std::vector<HitMatchInfo> hmi;
  int n_all_hits = 0, n_hits_pass = 0, n_hits_match = 0, n_hits_pass_match = 0;
  int ord_first_match = -1;
  float dphi_first_match = -9999.0f, dq_first_match = -9999.0f;
  bool has_nans = false;

  CandInfo() = default;

  CandInfo(const SimSeedInfo& s, const EBiVec3& c) : ssi(s), s_ctr(c) {}

  void nan_check();
  void reset_hits_match() {
    n_all_hits = n_hits_pass = n_hits_match = n_hits_pass_match = 0;
    ord_first_match = -1;
    dphi_first_match = dq_first_match = -9999.0f;
  }

  bool assignIdxChi2List(const mkfit::IdxChi2List& ic2l) {
    for (auto& hm : hmi) {
      if (hm.hit_index == ic2l.hitIdx) {
        hm.has_ic2list = true;
        hm.ic2list = ic2l;
        return true;
      }
    }
    return false;
  }
};

struct FailedPropInfo {
  SimSeedInfo ssi;
  EBiVec3 s_prev;
  EBiVec3 s_final;
  bool has_nans = false;

  FailedPropInfo() = default;

  FailedPropInfo(const SimSeedInfo& s, const EBiVec3& p, const EBiVec3& f) : ssi(s), s_prev(p), s_final(f) {}

  void nan_check();
};

// Another struct for missed layer, for some reason?

// Inspection structs

struct SeedVecInsp {
  int n_pTNs;
  int n_TNs;
  int n_ps;
  int n_total() const { return n_pTNs + n_TNs + n_ps; }
};



#endif
