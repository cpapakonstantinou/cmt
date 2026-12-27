#Project options
PROJECT_NAME = cmt
PROJECT_BRIEF = Coupled Mode Theory
OUTPUT_DIRECTORY = dox
MAJREV = 1
MINREV = 0

#Target options
SHAREDLIB = libcmt
SRC = cmt.cc overlap.cc grating.cc coupler.cc harmonic.cc
PUBLIC_HEADERS = $(addprefix $(INCDIR)/,cmt.h overlap.h grating.h coupler.h harmonic.h)

#Unit test options
TEST_TARGETS = cmt_test grating_test coupler_test harmonic_test

#Dependencies: eim for the modes of a slab, tmm for the unit tests only
PKG_CONFIG_PATH := $(PKG_CONFIG_PATH):/usr/local/lib/pkgconfig
export PKG_CONFIG_PATH
EXTRA_CXXFLAGS = $(shell pkg-config --cflags eim)
LDLIBS = $(shell pkg-config --libs eim) -lm
PC_REQUIRES = eim

include rules.mk

$(TEST_TARGETS:%=$(TESTDIR)/%.o): EXTRA_CXXFLAGS += $(patsubst -I%,-isystem %,$(shell pkg-config --cflags tmm))
TEST_LDLIBS = $(LDLIBS) $(shell pkg-config --libs tmm)
