include ${BLDDIR}/Makefile.config

CPPFLAGS := -I${SRCDIR} -I${EXTDIR} ${CPPFLAGS}

.PHONY: all clean distclean echo

SRCS := ${EXTDIR}/mkfit-geom-cms-phase1/CMS-phase1.cc ${EXTDIR}/mkfit-geom-cms-phase2/CMS-phase2.cc
SRCB := $(notdir ${SRCS})
DEPS := $(SRCB:.cc=.d)
OBJS := $(SRCB:.cc=.o)

TGTS := $(basename ${OBJS})
TGTS := $(addprefix ../, $(addsuffix .so, ${TGTS}))

GEO_phase1_BIN = ../CMS-phase1.bin
GEO_phase2_BIN = ../CMS-phase2.bin

vpath %.cc ${EXTDIR}/mkfit-geom-cms-phase1 ${EXTDIR}/mkfit-geom-cms-phase2

all: ${TGTS} ${GEO_phase1_BIN} ${GEO_phase2_BIN}

%.o: %.cc %.d
	${CXX} ${CPPFLAGS} ${CXXFLAGS} ${VEC_HOST} -c -o $@ $<

%.d: %.cc
	${MAKEDEPEND} -o $@ $<

../%.so: %.o
	${CXX} -shared -L.. -lMkFitCore -o $@ $<

${GEO_phase1_BIN}:
	curl http://xrd-cache-1.t2.ucsd.edu/matevz/PKF/CMS-phase1.bin -o $@

# The geometry dump in format 5 (TrackerInfo::read_bin_file() rejects older formats), D121, 2026-10-23.
${GEO_phase2_BIN}:
	curl -f http://xrd-cache-1.t2.ucsd.edu/matevz/PKF/CMS-phase2.bin-v8-Run4D121 -o $@

ifeq ($(filter clean distclean, ${MAKECMDGOALS}),)
include ${DEPS}
endif

clean:
	-rm -f *.so *.o *.om *.d *.optrpt

distclean: clean
	-rm -f ${TGTS}

echo:
	@echo SRCS = ${SRCS}
	@echo DEPS = ${DEPS}
	@echo OBJS = ${OBJS}
