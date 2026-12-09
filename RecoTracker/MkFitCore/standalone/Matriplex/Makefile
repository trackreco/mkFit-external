# Regenerates the matrix products of MkFitCore in a CMSSW tree:
#
#   make -f <mkFit-external>/RecoTracker/MkFitCore/standalone/Matriplex/Makefile \
#        CORE=<CMSSW src>/RecoTracker/MkFitCore/src
#
# GenMPlexOps.pl writes the products its main part calls into CORE, gen_mul.pl the symmetric-matrix products into
# CORE/Matriplex. The committed files have CMSSW's clang-format layout: format them after regenerating.

GEN := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))

ifndef CORE
$(error Set CORE to the RecoTracker/MkFitCore/src directory of a CMSSW tree)
endif

.PHONY: all ops sym

all: ops sym

ops:
	${GEN}GenMPlexOps.pl ${CORE}

sym:
	${GEN}gen_mul.pl "mult_sym(3);" > ${CORE}/Matriplex/std_sym_3x3.ah
	${GEN}gen_mul.pl "mult_sym(6);" > ${CORE}/Matriplex/std_sym_6x6.ah
	${GEN}gen_mul.pl "mult_sym_fma_intrinsic(3);" > ${CORE}/Matriplex/intr_sym_3x3.ah
	${GEN}gen_mul.pl "mult_sym_fma_intrinsic(6);" > ${CORE}/Matriplex/intr_sym_6x6.ah
