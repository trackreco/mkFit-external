#!/usr/bin/perl

# Generates the matrix products of MkFitCore, the .ah files in RecoTracker/MkFitCore/src of CMSSW, with GenMul.
#
#   GenMPlexOps.pl [output directory, default .]
#
# Each sub below writes one product, or the two halves of a similarity. The main part at the end calls the subs
# whose files CMSSW includes; the other calls are commented out, uncomment one to make its file. The committed
# files have CMSSW's clang-format layout.

use FindBin;
use lib $FindBin::Bin;

use GenMul;
use strict;
use warnings;

my $OUT = @ARGV ? $ARGV[0] : '.';

sub out { return "$OUT/$_[0]"; }

#------------------------------------------------------------------------------
### simple general 3x3 matrix times 3 vector multiplication for CF MPlex

sub cf_matrix33_vector3
{
  my $A = new GenMul::Matrix('name'=>'a', 'M'=>3, 'N'=>3);

  my $B = new GenMul::Matrix('name'=>'b', 'M'=>3, 'N'=>1);

  my $C = new GenMul::Matrix('name'=>'c', 'M'=>3, 'N'=>1);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("CFMatrix33Vector3.ah"),
                                      $A, $B, $C);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- propagated errors in CCS coordinates
# propErr_ccs = jac_ccs * propErr * jac_ccsT

sub ccs_err
{
  my $jac_ccs = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>6);
  $jac_ccs->set_pattern(<<"FNORD");
1 0 0 0 0 0
0 1 0 0 0 0
0 0 1 0 0 0
0 0 0 x x 0
0 0 0 x x 0
0 0 0 x x x
FNORD

  my $propErr = new GenMul::MatrixSym('name'=>'b', 'M'=>6, 'N'=>6);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>6);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("CCSErr.ah"),
                                      $jac_ccs, $propErr, $temp);

  my $jac_ccsT = new GenMul::MatrixTranspose($jac_ccs);
  my $propErr_ccs = new GenMul::MatrixSym('name'=>'c', 'M'=>6, 'N'=>6);
  $temp  ->{name} = 'b';

  $m->dump_multiply_std_and_intrinsic(out("CCSErrTransp.ah"),
                                      $temp, $jac_ccsT, $propErr_ccs);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- updated errors in cartesian coordinates
# outErr = jac_back_ccs * outErr_ccs * jac_back_ccsT

sub cartesian_err
{
  my $jac_back_ccs = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>6);
  $jac_back_ccs->set_pattern(<<"FNORD");
1 0 0 0 0 0
0 1 0 0 0 0
0 0 1 0 0 0
0 0 0 x x 0
0 0 0 x x 0
0 0 0 x 0 x
FNORD

  my $outErr_ccs = new GenMul::MatrixSym('name'=>'b', 'M'=>6, 'N'=>6);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>6);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("CartesianErr.ah"),
                                      $jac_back_ccs, $outErr_ccs, $temp);

  my $jac_back_ccsT = new GenMul::MatrixTranspose($jac_back_ccs);
  my $outErr = new GenMul::MatrixSym('name'=>'c', 'M'=>6, 'N'=>6);
  $temp  ->{name} = 'b';

  $m->dump_multiply_std_and_intrinsic(out("CartesianErrTransp.ah"),
                                      $temp, $jac_back_ccsT, $outErr);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- first term to get kalman gain (H^T*G)
# temp = rot * resErr_loc

sub kalman_htg
{
  my $rot = new GenMul::Matrix('name'=>'a', 'M'=>3, 'N'=>3);
  $rot->set_pattern(<<"FNORD");
x 0 x
x 0 x
0 1 0
FNORD

  my $resErr_loc = new GenMul::MatrixSym('name'=>'b', 'M'=>3, 'N'=>3);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>3, 'N'=>3);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("KalmanHTG.ah"),
                                      $rot, $resErr_loc, $temp);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- kalman gain
# K = propErr_ccs * resErrTmpLH

sub kalman_gain
{
  my $propErr_ccs = new GenMul::MatrixSym('name'=>'a', 'M'=>6, 'N'=>6);

  my $resErrTmpLH  = new GenMul::Matrix('name'=>'b', 'M'=>6, 'N'=>3);
  $resErrTmpLH->set_pattern(<<"FNORD");
x x 0
x x 0
x x 0
0 0 0
0 0 0
0 0 0
FNORD

  my $K   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>3);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("KalmanGain.ah"),
                                      $propErr_ccs, $resErrTmpLH, $K);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- kalman gain
# K = propErr * resErr2x2

sub kalman_gain_62
{
  my $propErr = new GenMul::MatrixSym('name'=>'a', 'M'=>6, 'N'=>6);

  my $resErr2x2  = new GenMul::MatrixSym('name'=>'b', 'M'=>2, 'N'=>2);

  my $K   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>2);

  my $m_kg = new GenMul::Multiply('no_size_check' => 1);

  $m_kg->dump_multiply_std_and_intrinsic(out("KalmanGain62.ah"),
                                         $propErr, $resErr2x2, $K);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- KH
# KH = K * H

sub kh
{
  my $K   = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>3);
  $K->set_pattern(<<"FNORD");
x x 0
x x 0
x x 0
x x 0
x x 0
x x 0
FNORD

  my $H   = new GenMul::Matrix('name'=>'b', 'M'=>3, 'N'=>6);
  $H->set_pattern(<<"FNORD");
x x 0 0 0 0
0 0 1 0 0 0
x x 0 0 0 0
FNORD

  my $KH   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>6);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("KH.ah"),
                                      $K, $H, $KH);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- KH * C
# temp = KH * propErr_ccs

sub khc
{
  my $KH   = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>6);
  $KH->set_pattern(<<"FNORD");
x x x 0 0 0
x x x 0 0 0
x x x 0 0 0
x x x 0 0 0
x x x 0 0 0
x x x 0 0 0
FNORD

  my $propErr_ccs = new GenMul::MatrixSym('name'=>'b', 'M'=>6, 'N'=>6);

  my $temp   = new GenMul::MatrixSym('name'=>'c', 'M'=>6, 'N'=>6);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("KHC.ah"),
                                      $KH, $propErr_ccs, $temp);
}

#------------------------------------------------------------------------------
###updateParametersMPlex -- KH * C with KH=K dim 6x2
# temp = KH * propErr

sub k62hc
{
  my $KH   = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>2);
  $KH->set_pattern(<<"FNORD");
x x
x x
x x
x x
x x
x x
FNORD

  my $propErr = new GenMul::MatrixSym('name'=>'b', 'M'=>6, 'N'=>6);

  my $temp   = new GenMul::MatrixSym('name'=>'c', 'M'=>6, 'N'=>6);

  my $m_kg = new GenMul::Multiply('no_size_check' => 1);

  $m_kg->dump_multiply_std_and_intrinsic(out("K62HC.ah"),
                                         $KH, $propErr, $temp);
}

#------------------------------------------------------------------------------
### computeChi2MPlex -- similarity to rotate errors, two ops.
# resErr_loc = rotT * resErr_glo * rotTT

sub project_res_err
{
  my $rotT = new GenMul::Matrix('name'=>'a', 'M'=>3, 'N'=>3);
  $rotT->set_pattern(<<"FNORD");
x x 0
0 0 1
x x 0
FNORD

  my $resErr_glo = new GenMul::MatrixSym('name'=>'b', 'M'=>3, 'N'=>3);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>3, 'N'=>3);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("ProjectResErr.ah"),
                                      $rotT, $resErr_glo, $temp);

  my $roTT = new GenMul::MatrixTranspose($rotT);
  my $resErr_loc = new GenMul::MatrixSym('name'=>'c', 'M'=>3, 'N'=>3);
  $temp  ->{name} = 'b';

  $m->dump_multiply_std_and_intrinsic(out("ProjectResErrTransp.ah"),
                                      $temp, $roTT, $resErr_loc);
}

#------------------------------------------------------------------------------
### Propagate Helix To R -- final similarity, two ops.
# outErr = errProp * outErr * errPropT
#   outErr is symmetric

sub helix_prop
{
  my $DIM = 6;

  my $errProp = new GenMul::Matrix('name'=>'a', 'M'=>$DIM, 'N'=>$DIM);
  $errProp->set_pattern(<<"FNORD");
x x 0 x x 0
x x 0 x x 0
x x 1 x x x
x x 0 x x 0
x x 0 x x 0
0 0 0 0 0 1
FNORD
  #switch to the one below when moving to CCS coordinates only
  #x x 0 x x 0
  #x x 0 x x 0
  #x x 1 x x x
  #0 0 0 1 0 0
  #x x 0 x x 0
  #0 0 0 0 0 1
  #FNORD

  my $outErr = new GenMul::MatrixSym('name'=>'b', 'M'=>$DIM, 'N'=>$DIM);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>$DIM, 'N'=>$DIM);

  my $errPropT = new GenMul::MatrixTranspose($errProp);
  $errPropT->print_info();
  $errPropT->print_pattern();

  my $m = new GenMul::Multiply;

  # outErr and c are just templates ...

  $m->dump_multiply_std_and_intrinsic(out("MultHelixProp.ah"),
                                      $errProp, $outErr, $temp);

  $temp  ->{name} = 'b';
  $outErr->{name} = 'c';

  ### XXX fix this ... in accordance with what is in Propagation.cc
  $m->dump_multiply_std_and_intrinsic(out("MultHelixPropTransp.ah"),
                                      $temp, $errPropT, $outErr);
}

#------------------------------------------------------------------------------
### Propagate Helix To Z (endcap) -- final similarity, two ops.

sub helix_prop_endcap
{
  my $DIM = 6;

  my $errProp = new GenMul::Matrix('name'=>'a', 'M'=>$DIM, 'N'=>$DIM);
  $errProp->set_pattern(<<"FNORD");
1 0 x x x x
0 1 x x x x
0 0 0 0 0 0
0 0 0 1 0 0
0 0 x x 1 x
0 0 0 0 0 1
FNORD

  my $outErr = new GenMul::MatrixSym('name'=>'b', 'M'=>$DIM, 'N'=>$DIM);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>$DIM, 'N'=>$DIM);

  my $errPropT = new GenMul::MatrixTranspose($errProp);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("MultHelixPropEndcap.ah"),
                                      $errProp, $outErr, $temp);

  $temp  ->{name} = 'b';
  $outErr->{name} = 'c';

  ### XXX fix this ... in accordance with what is in Propagation.cc
  $m->dump_multiply_std_and_intrinsic(out("MultHelixPropTranspEndcap.ah"),
                                      $temp, $errPropT, $outErr);
}

#------------------------------------------------------------------------------
### updateParameters

sub up_param
{
  #declared first on its own because propErr sees many uses
  my $propErr_M = 6;
  my $propErr = new GenMul::MatrixSym('name' => 'a',
                                      'M'    => $propErr_M); #will have to remember to re'name' it based on location in function

  my $propErrT_M = 6;
  my $propErrT = new GenMul::MatrixTranspose($propErr); #will have to remember to re'name' it based on location in function

  my $m = new GenMul::Multiply;

  ### kalmanGain =  = propErr * (projMatrixT * resErrInv)
  my $resErrInv = new GenMul::MatrixSym('name'=>'b', 'M'=>3, 'N'=>3);

  my $kalmanGain = new GenMul::Matrix('name'=>'c', 'M' => 6, 'N' => 3);

  {
    my $m_kg = new GenMul::Multiply('no_size_check' => 1);

    $m_kg->dump_multiply_std_and_intrinsic(out("upParam_MultKalmanGain.ah"),
                                           $propErr, $resErrInv, $kalmanGain);
  }

  ### updatedErrs = propErr - propErr^T * simil * propErr
  # Going to skip the subtraction for now
  my $simil_M = 6;
  my $simil = new GenMul::MatrixSym('name'=>'a', 'M'=>$simil_M);
  $simil->set_pattern(<<"FNORD");
x
x x
x x x
0 0 0 0
0 0 0 0 0
0 0 0 0 0 0
FNORD

  $propErr->{name} = 'b';

  my $temp_simil_x_propErr_M = 6;
  my $temp_simil_x_propErr_N = 6;
  my $temp_simil_x_propErr = new GenMul::Matrix('name'=>'c',
                                                'M'=>$temp_simil_x_propErr_M,
                                                'N'=>$temp_simil_x_propErr_N);

  $m->dump_multiply_std_and_intrinsic(out("upParam_simil_x_propErr.ah"),
                                      $simil, $propErr, $temp_simil_x_propErr);

  $temp_simil_x_propErr->{name} = 'b';
  $temp_simil_x_propErr->set_pattern(<<"FNORD");
x x x x x x
x x x x x x
x x x x x x
0 0 0 0 0 0
0 0 0 0 0 0
0 0 0 0 0 0
FNORD

  #? This one is symmetric but the output can't handle it... need to fix
  #$temp_propErrT_x_simil_propErr = new GenMul::MatrixSym('name'=>'c', 'M'=>$propErrT_M, 'N'=>$temp_simil_x_propErr_N);

  my $temp_propErrT_x_simil_propErr = new GenMul::MatrixSym('name'=>'c', 'M'=>$propErrT_M);

  $m->dump_multiply_std_and_intrinsic(out("upParam_propErrT_x_simil_propErr.ah"),
                                      $propErrT, $temp_simil_x_propErr, $temp_propErrT_x_simil_propErr);

  {
    my $temp = new GenMul::MatrixSym('name' => 'c', 'M' => 6);

    my $m_kg = new GenMul::Multiply('no_size_check' => 1);

    $kalmanGain->{name} = 'a';

    $m_kg->dump_multiply_std_and_intrinsic(out("upParam_kalmanGain_x_propErr.ah"),
                                           $kalmanGain, $propErr, $temp);
  }
}

########################
## KalmanOps on Plane ##
########################

##################### JacCCS2Loc #####################
# jacCCS2Loc[56] = jacCurv2Loc[55] * jacCCS2Curv[56]

sub jac_ccs2loc
{
  my $jac_cu2l = new GenMul::Matrix('name'=>'a', 'M'=>5, 'N'=>5);
  $jac_cu2l->set_pattern(<<"FNORD");
1 0 0 0 0
0 x x x x
0 x x x x
0 0 0 x x
0 0 0 x x
FNORD

  my $jac_c2cu = new GenMul::Matrix('name'=>'b', 'M'=>5, 'N'=>6);
  $jac_c2cu->set_pattern(<<"FNORD");
0 0 0 x 0 x
0 0 0 0 0 x
0 0 0 0 1 0
x x 0 0 0 0
x x x 0 0 0
FNORD

  my $jac_c2l = new GenMul::Matrix('name'=>'c', 'M'=>5, 'N'=>6);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("JacCCS2Loc.ah"),
                                      $jac_cu2l, $jac_c2cu, $jac_c2l);
}

##################### PsErrLoc #####################
# temp56 = jacCCS2Loc[56] * psErr[66]

sub ps_err_loc
{
  my $jac_c2l = new GenMul::Matrix('name'=>'a', 'M'=>5, 'N'=>6);
  $jac_c2l->set_pattern(<<"FNORD");
0 0 0 x 0 x
x x x 0 x x
x x x 0 x x
x x x 0 0 0
x x x 0 0 0
FNORD

  my $psErr = new GenMul::MatrixSym('name'=>'b', 'M'=>6, 'N'=>6);

  my $temp56   = new GenMul::Matrix('name'=>'c', 'M'=>5, 'N'=>6);

  my $jac_c2lT = new GenMul::MatrixTranspose($jac_c2l);
  $jac_c2lT->print_info();
  $jac_c2lT->print_pattern();

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("PsErrLoc.ah"),
                                      $jac_c2l, $psErr, $temp56);

  my $locErr = new GenMul::MatrixSym('name'=>'c', 'M'=>5, 'N'=>5);

  $temp56->{name} = 'b';

  $m->dump_multiply_std_and_intrinsic(out("PsErrLocTransp.ah"),
                                      $temp56, $jac_c2lT, $locErr);
}

##################### psErrLoc_upd #####################
# psErrLoc_upd[5S] = ImKH[55] * psErrLoc[5S]

sub ps_err_loc_upd
{
  my $imkh = new GenMul::Matrix('name'=>'a', 'M'=>5, 'N'=>5);
  $imkh->set_pattern(<<"FNORD");
1 0 0 x x
0 1 0 x x
0 0 1 x x
0 0 0 x x
0 0 0 x x
FNORD

  my $pserrloc = new GenMul::MatrixSym('name'=>'b', 'M'=>5, 'N'=>5);

  my $pserrlocupd = new GenMul::MatrixSym('name'=>'c', 'M'=>5, 'N'=>5);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("PsErrLocUpd.ah"),
                                      $imkh, $pserrloc, $pserrlocupd);
}

##################### jacLoc2CCS #####################
# jacLoc2CCS[65] = jacCurv2CCS[65] * jacLoc2Curv[55]

sub jac_loc2ccs
{
  my $jc2ccs = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>5);
  $jc2ccs->set_pattern(<<"FNORD");
0 0 0 x x
0 0 0 x x
0 0 0 0 x
x x 0 0 0
0 0 1 0 0
0 x 0 0 0
FNORD

  my $jl2c = new GenMul::Matrix('name'=>'b', 'M'=>5, 'N'=>5);
  $jl2c->set_pattern(<<"FNORD");
1 0 0 0 0
0 x x 0 0
0 x x x x
0 0 0 x x
0 0 0 x x
FNORD

  my $jl2ccs = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>5);

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("JacLoc2CCS.ah"),
                                      $jc2ccs, $jl2c, $jl2ccs);
}

##################### OutErrCCS #####################
# temp65 = jacLoc2CCS[65] * psErrLoc_upd[55]

sub out_err_ccs
{
  my $jacl2ccs = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>5);
  $jacl2ccs->set_pattern(<<"FNORD");
0 0 0 x x
0 0 0 x x
0 0 0 x x
x x x 0 0
0 x x x x
0 x x 0 0
FNORD

  my $psErrLU = new GenMul::MatrixSym('name'=>'b', 'M'=>5, 'N'=>5);

  my $temp65   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>5);

  my $jacl2ccsT = new GenMul::MatrixTranspose($jacl2ccs);
  $jacl2ccsT->print_info();
  $jacl2ccsT->print_pattern();

  my $m = new GenMul::Multiply;

  $m->dump_multiply_std_and_intrinsic(out("OutErrCCS.ah"),
                                      $jacl2ccs, $psErrLU, $temp65);

  my $outErr = new GenMul::MatrixSym('name'=>'c', 'M'=>6, 'N'=>6);

  $temp65->{name} = 'b';

  $m->dump_multiply_std_and_intrinsic(out("OutErrCCSTransp.ah"),
                                      $temp65, $jacl2ccsT, $outErr);
}

#------------------------------------------------------------------------------
### Propagate To Plane -- final similarity, two ops.
# outErr = errProp * outErr * errPropT
#   outErr is symmetric

sub helix_plane_prop
{
  my $DIM = 6;

  my $errProp = new GenMul::Matrix('name'=>'a', 'M'=>$DIM, 'N'=>$DIM);
  $errProp->set_pattern(<<"FNORD");
x x x x x x
x x x x x x
x x x x x x
0 0 0 1 x x
x x x x x x
0 0 0 0 x x
FNORD

  my $outErr = new GenMul::MatrixSym('name'=>'b', 'M'=>$DIM, 'N'=>$DIM);

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>$DIM, 'N'=>$DIM);

  my $errPropT = new GenMul::MatrixTranspose($errProp);
  $errPropT->print_info();
  $errPropT->print_pattern();

  my $m = new GenMul::Multiply;

  # outErr and c are just templates ...

  $m->dump_multiply_std_and_intrinsic(out("MultHelixPlaneProp.ah"),
                                      $errProp, $outErr, $temp);

  $temp  ->{name} = 'b';
  $outErr->{name} = 'c';

  $m->dump_multiply_std_and_intrinsic(out("MultHelixPlanePropTransp.ah"),
                                      $temp, $errPropT, $outErr);
}

#------------------------------------------------------------------------------
# need to compute errorProp = jacCurv2CCS*errorPropCurv*jacCCS2Curv
# jacCurv2CCS is 65, errorPropCurv is 55, tmp is 65, jacCCS2Curv is 56

sub jac_err_prop_curv
{
  my $jacCurv2CCS = new GenMul::Matrix('name'=>'a', 'M'=>6, 'N'=>5);
  $jacCurv2CCS->set_pattern(<<"FNORD");
0 0 0 x x
0 0 0 x x
0 0 0 0 x
x x 0 0 0
0 0 1 0 0
0 x 0 0 0
FNORD

  my $errorPropCurv = new GenMul::Matrix('name'=>'b', 'M'=>5, 'N'=>5);
  $errorPropCurv->set_pattern(<<"FNORD");
1 0 0 0 0
0 x x 0 0
x x x x x
x x x x x
x x x x x
FNORD

  my $temp   = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>5);

  my $m = new GenMul::Multiply;

  # outErr and c are just templates ...

  $m->dump_multiply_std_and_intrinsic(out("JacErrPropCurv1.ah"),
                                      $jacCurv2CCS, $errorPropCurv, $temp);

  $temp  ->{name} = 'a';

  my $jacCCS2Curv = new GenMul::Matrix('name'=>'b', 'M'=>5, 'N'=>6);
  $jacCCS2Curv->set_pattern(<<"FNORD");
0 0 0 x 0 x
0 0 0 0 0 x
0 0 0 0 1 0
x x 0 0 0 0
x x x 0 0 0
FNORD

  my $outErrProp = new GenMul::Matrix('name'=>'c', 'M'=>6, 'N'=>6);

  $m->dump_multiply_std_and_intrinsic(out("JacErrPropCurv2.ah"),
                                      $temp, $jacCCS2Curv, $outErrProp);
}

################################################################################
# Main
################################################################################

# Included in CMSSW.
kalman_gain_62();
khc();
k62hc();
helix_prop();
helix_prop_endcap();
ps_err_loc_upd();

# Not used since the removal of CCS track errors.
# jac_ccs2loc();
# ps_err_loc();
# jac_loc2ccs();
# out_err_ccs();
# helix_plane_prop();
# jac_err_prop_curv();

# Not included anywhere.
# cf_matrix33_vector3();
# ccs_err();
# cartesian_err();
# kalman_htg();
# kalman_gain();
# kh();
# project_res_err();
# up_param();
