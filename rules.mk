TESTDIR ?= test
SRCDIR ?= src
INCDIR ?= inc
# Installation layout (GNU conventions, DESTDIR for staged installs):
#   $(BINDIR)/TARGETS, $(LIBDIR)/libNAME.so*, $(INCLUDEDIR)/NAME/*.h, $(PKGCONFIGDIR)/NAME.pc
PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin
LIBDIR ?= $(PREFIX)/lib
INCLUDEDIR ?= $(PREFIX)/include
DATADIR ?= $(PREFIX)/share
PKGCONFIGDIR ?= $(LIBDIR)/pkgconfig
INSTALL_INC ?= $(INCLUDEDIR)/$(PROJECT_NAME)
HEADERS = $(wildcard $(INCDIR)/*.h)
# Headers a user of the library includes; the rest are internal to its sources.
PUBLIC_HEADERS ?= $(INCDIR)/$(PROJECT_NAME).h $(INCDIR)/$(PROJECT_NAME)_simd.h

ifeq ($(origin CXX),default)
CXX = g++-13
endif
CXX_SUFFIX ?= cc
CXX_STD ?=-std=c++23
LD = $(CXX)
OPT ?= -O3
WARN ?= -Wall -Wextra

CXXFLAGS = -fPIC $(CXX_STD) $(OPT) -march=native $(WARN) -I$(INCDIR) $(EXTRA_CXXFLAGS)
LDFLAGS ?=
LDLIBS ?= -lm
TEST_LDFLAGS = $(LDFLAGS)
TEST_LDLIBS = $(LDLIBS)

SHELL := /bin/bash

OBJ = $(SRC:%.$(CXX_SUFFIX)=$(SRCDIR)/%.o)
TEST_SOURCES = $(TEST_TARGETS:%=$(TESTDIR)/%.$(CXX_SUFFIX))
TEST_OBJ = $(TEST_TARGETS:%=$(TESTDIR)/%.o)

define add_section
	$(shell sed -i -e '/^$(1)[ ]*=/{:a' -e '/\\$$/{N;ba' -e '}' -e 's|.*|$(1)=$(2)|' -e '}' $(3))
endef

all: $(SHAREDLIB) $(TARGETS)

tests:$(TEST_TARGETS)

$(SRCDIR)/%.o: $(SRCDIR)/%.$(CXX_SUFFIX) $(HEADERS)
	$(CXX) $(CXXFLAGS) -c -o $@ $<

$(TESTDIR)/%.o: $(TESTDIR)/%.$(CXX_SUFFIX) $(HEADERS) $(wildcard $(TESTDIR)/*.h)
	$(CXX) $(CXXFLAGS) -I$(TESTDIR) -c -o $@ $<

$(SHAREDLIB): $(OBJ)
	$(LD) -o $@.so.$(MAJREV).$(MINREV) -shared $(OBJ) $(LDFLAGS) $(LDLIBS) -Wl,-soname,$@.so.$(MAJREV)
	ln -sf $@.so.$(MAJREV).$(MINREV) $@.so.$(MAJREV)
	ln -sf $@.so.$(MAJREV) $@.so

$(TARGETS): %: $(SRCDIR)/%.o $(OBJ)
	$(LD) -o $@ $< $(OBJ) $(LDFLAGS) $(LDLIBS)

$(TEST_TARGETS): %: $(TESTDIR)/%.o $(OBJ)
	$(LD) -o $@ $(TESTDIR)/$@.o $(OBJ) $(TEST_LDFLAGS) $(TEST_LDLIBS)

unit_test: tests
	@fail=0; for test in $(TEST_TARGETS); do \
		./$$test || fail=1 ; \
	done; exit $$fail

# pkg-config file: consumers build with `pkg-config --cflags --libs NAME`.  PC_REQUIRES lists the
# packages the public headers include (simdx); PC_REQUIRES_PRIVATE those only the .so links.
# PC_CFLAGS is for headers of packages that have no pkg-config file (damm).  Always regenerated,
# so the paths in it follow the PREFIX of the current make install.
.PHONY: $(PROJECT_NAME).pc
$(PROJECT_NAME).pc: Makefile rules.mk
	printf '%s\n' \
		'prefix=$(PREFIX)' 'libdir=$(LIBDIR)' 'includedir=$(INCLUDEDIR)' 'pkgdatadir=$(DATADIR)/$(PROJECT_NAME)' '' \
		'Name: $(PROJECT_NAME)' 'Description: $(PROJECT_BRIEF)' 'Version: $(MAJREV).$(MINREV)' \
		'Requires: $(PC_REQUIRES)' 'Requires.private: $(PC_REQUIRES_PRIVATE)' \
		'Cflags: -I$${includedir}/$(PROJECT_NAME) $(PC_CFLAGS)' 'Libs: -L$${libdir} -l$(SHAREDLIB:lib%=%)' > $@

install: $(SHAREDLIB) $(TARGETS) $(PROJECT_NAME).pc
	install -d $(DESTDIR)$(BINDIR) $(DESTDIR)$(INSTALL_INC) $(DESTDIR)$(LIBDIR) $(DESTDIR)$(PKGCONFIGDIR)
	$(if $(TARGETS),install -m 755 $(TARGETS) $(DESTDIR)$(BINDIR))
	install -m 644 $(PUBLIC_HEADERS) $(DESTDIR)$(INSTALL_INC)
	install -m 755 $(SHAREDLIB).so.$(MAJREV).$(MINREV) $(DESTDIR)$(LIBDIR)
	ln -sf $(SHAREDLIB).so.$(MAJREV).$(MINREV) $(DESTDIR)$(LIBDIR)/$(SHAREDLIB).so.$(MAJREV)
	ln -sf $(SHAREDLIB).so.$(MAJREV) $(DESTDIR)$(LIBDIR)/$(SHAREDLIB).so
	install -m 644 $(PROJECT_NAME).pc $(DESTDIR)$(PKGCONFIGDIR)
	$(INSTALL_DATA_CMD)
	@if [ -z "$(DESTDIR)" ] && [ "$$(id -u)" = 0 ]; then ldconfig || true; fi

uninstall:
	$(RM) -r $(DESTDIR)$(INSTALL_INC) $(DESTDIR)$(DATADIR)/$(PROJECT_NAME)
	$(RM) $(TARGETS:%=$(DESTDIR)$(BINDIR)/%)
	$(RM) $(DESTDIR)$(LIBDIR)/$(SHAREDLIB).so* $(DESTDIR)$(PKGCONFIGDIR)/$(PROJECT_NAME).pc

clean:
	$(RM) $(SRCDIR)/*.o $(TESTDIR)/*.o

cleanall: clean
	$(RM) $(TARGETS) $(TEST_TARGETS) $(SHAREDLIB).* $(SHAREDLIB).so $(PROJECT_NAME).pc *.png *.csv Doxyfile
	$(RM) -r $(OUTPUT_DIRECTORY)

doxygen: Doxyfile
	$(call add_section,PROJECT_NAME,$(PROJECT_NAME),Doxyfile)
	$(call add_section,INPUT,$(INCDIR) $(SRCDIR) $(TESTDIR),Doxyfile)
	$(call add_section,PROJECT_BRIEF,"$(PROJECT_BRIEF)",Doxyfile)
	$(call add_section,OUTPUT_DIRECTORY,$(OUTPUT_DIRECTORY),Doxyfile)
	$(call add_section,EXTENSION_MAPPING,h=c++,Doxyfile)
	$(call add_section,BUILTIN_STL_SUPPORT,YES,Doxyfile)
	$(call add_section,EXTRACT_ALL,YES,Doxyfile)
	$(call add_section,EXTRACT_PRIVATE,YES,Doxyfile)
	$(call add_section,INTERNAL_DOCS,YES,Doxyfile)
	$(call add_section,QUIET,YES,Doxyfile)
	$(call add_section,FILE_PATTERNS,*.h *.$(CXX_SUFFIX),Doxyfile)
	$(call add_section,SOURCE_BROWSER,YES,Doxyfile)
	$(call add_section,GENERATE_LATEX,NO,Doxyfile)
	$(call add_section,HAVE_DOT,YES,Doxyfile)
	$(call add_section,INLINE_INHERITED_MEMBERS,YES,Doxyfile)
	$(call add_section,REPEAT_BRIEF,YES,Doxyfile)
	$(call add_section,WARN_IF_UNDOCUMENTED,NO,Doxyfile)
	$(call add_section,WARN_IF_DOC_ERROR,NO,Doxyfile)
	@doxygen Doxyfile

Doxyfile:
	@doxygen -g $@  > /dev/null

.PHONY: all clean cleanall tests unit_test install uninstall doxygen help

.DEFAULT_GOAL := all
