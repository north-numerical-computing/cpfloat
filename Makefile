# SPDX-FileCopyrightText: 2020 Massimiliano Fasi and Mantas Mikaitis
# SPDX-License-Identifier: LGPL-2.1-or-later

ROOTDIR=$(shell pwd)
DEPSDIR=$(ROOTDIR)/deps/
SRCDIR=$(ROOTDIR)/src/
DOCDIR=$(ROOTDIR)/docs/
MEXDIR=$(ROOTDIR)/mex/
EXAMPLEDIR=$(ROOTDIR)/examples/
TESTDIR=$(ROOTDIR)/test/
UTILDIR=$(ROOTDIR)/util/
BINDIR=$(ROOTDIR)/bin/
BUILDDIR=$(ROOTDIR)/build/
PREFIX?=/usr/local/
LIBDIR=$(BUILDDIR)lib/
INCDIR=$(BUILDDIR)include/
DATDIR=$(ROOTDIR)/datfiles/

PCG_HEADER=$(DEPSDIR)pcg-c/include/pcg_variants.h

SHELL:=/bin/sh
CP:=cp
MKDIR:=mkdir
MV:=mv
RM:=rm -f

CHECKMK:=checkmk
CC:=gcc

DOXYGEN:=doxygen
SPHINXBUILD:=sphinx-build
GIT:=git
MATLAB:=$(shell which matlab) -nodesktop -nosplash
MEXEXT:=$(shell which mexext)
OCTAVE:=octave

WFLAGS=-Wall -Wextra -pedantic
ARCHFLAGS=-march=native
CFLAGS=$(WFLAGS) $(ARCHFLAGS) -std=gnu99 -I $(SRCDIR) \
	-I $(PREFIX)include $(PCG_INCLUDE)
COPTIM=-O3
LDFLAGS=-L $(PREFIX)lib -L $(DEPSDIR)pcg-c/src
LDLIBS=-lm -fopenmp -lpcg_random
CHECKLIBS=-lcheck -lpthread -lsubunit
PCG_INCLUDE=-include $(PCG_HEADER)

.PRECIOUS: %.o





.PHONY: all
all: autotune lib mexmat mexoct





init(%):
	$(GIT) submodule update --init deps/$%

$(DEPSDIR)pcg-c/src/libpcg_random.a: init(pcg-c)
	cd $(DEPSDIR)pcg-c; $(MAKE)

$(PCG_HEADER): init(pcg-c)
	test -f $@

.PHONY: libpcg
libpcg: $(DEPSDIR)pcg-c/src/libpcg_random.a

$(ROOTDIR)%:
	$(MKDIR) -p $@

 $(BINDIR)cpfloat_autotune: $(SRCDIR)cpfloat_autotune.c $(BINDIR) libpcg
	$(CC) $(CFLAGS) $(COPTIM) -o $@ $< $(LDFLAGS) $(LDLIBS)

.PHONY: autotune
autotune: $(BINDIR)cpfloat_autotune
	$<
	$(MV) cpfloat_threshold_*.h $(SRCDIR)





install: lib
	$(CP) $(INCDIR) $(PREFIX)include/
	$(CP) $(LIBDIR) $(PREFIX)lib/

LIB_TARGET_DEPS=$(INCDIR)cpfloat_definitions.h $(INCDIR)cpfloat_docmacros.h \
	$(INCDIR)cpfloat.h \
	$(INCDIR)cpfloat_threshold_binary32.h \
	$(INCDIR)cpfloat_threshold_binary64.h \
	$(LIBDIR)libcpfloat.so $(LIBDIR)libcpfloat.a

lib: $(LIB_TARGET_DEPS)

.PHONY: lib-autotuned
lib-autotuned: autotune lib

HEADERS=$(INCDIR)cpfloat_definitions.h $(INCDIR)cpfloat_docmacros.h \
	$(INCDIR)cpfloat_threshold_binary32.h $(INCDIR)cpfloat_threshold_binary64.h

$(HEADERS):$(INCDIR)cpfloat_%.h:$(SRCDIR)cpfloat_%.h $(INCDIR)
	$(CP) $< $@

$(BUILDDIR)cpfloat.tmp: $(SRCDIR)cpfloat_binary32.h \
		$(SRCDIR)cpfloat_binary64.h | $(BUILDDIR)
	sed '/CPFLOAT_BINARY\|^#include "cpfloat_\(doc\|def\)/d' \
		$(SRCDIR)cpfloat_binary32.h > $(BUILDDIR)cpfloat.tmp
	sed '/CPFLOAT_BINARY\|^#include "cpfloat_\(doc\|def\)/d' \
		$(SRCDIR)cpfloat_binary64.h >> $(BUILDDIR)cpfloat.tmp
	sed 's/static inline //g' $(BUILDDIR)cpfloat.tmp > $(BUILDDIR)cpfloat.tmpfinal
	$(MV) $(BUILDDIR)cpfloat.tmpfinal $(BUILDDIR)cpfloat.tmp

$(BUILDDIR)cpfloat_template.c: $(SRCDIR)cpfloat_template.h | $(BUILDDIR)
	sed 's/static inline//g' $< > $@

$(BUILDDIR)cpfloat.c: $(BUILDDIR)cpfloat.tmp $(BUILDDIR)cpfloat_template.c
	printf "#include \"cpfloat_docmacros.h\"\n\
	#include \"cpfloat_definitions.h\"\n" > $@
	sed 's/template.h/template.c/' $(BUILDDIR)cpfloat.tmp >> $@

$(INCDIR)cpfloat.h: $(BUILDDIR)cpfloat.tmp $(BUILDDIR) $(INCDIR)
	sed '/^\/\*\* @/,/^\/\*\* @/d' $< > $(BUILDDIR)cpfloat-h.tmp
	sed '/^ \*\|\/\*/d' $(BUILDDIR)cpfloat-h.tmp >  $(BUILDDIR)cpfloat-h.tmpfinal
	$(MV)  $(BUILDDIR)cpfloat-h.tmpfinal $(BUILDDIR)cpfloat-h.tmp
	printf "/* SPDX-FileCopyrightText: 2020 Massimiliano Fasi and Mantas Mikaitis */\n\
	/* SPDX-License-Identifier: LGPL-2.1-or-later                         */\n\
	\n\
	/**\n\
	 * @file cpfloat.h\n\
	 * @brief CPFloat header file.\n\
	 */\n\
	\n\
	#ifndef _CPFLOAT_\n\
	#define _CPFLOAT_\n\
	\n\
	#include \"cpfloat_docmacros.h\"\n\
	#include \"cpfloat_definitions.h\"\n\
	\n" > $@
	cat $(BUILDDIR)cpfloat-h.tmp >> $@
	printf "#endif /* #ifndef _CPFLOAT_ */" >> $@

HEADER_DEPS=$(INCDIR)cpfloat_threshold_binary32.h \
	$(INCDIR)cpfloat_threshold_binary64.h \
	$(DEPSDIR)pcg-c/include/pcg_variants.h

$(BUILDDIR)cpfloat-shared.o: $(BUILDDIR)cpfloat.c $(HEADER_DEPS)
	$(CC) $(CFLAGS) $(COPTIM) -fPIC -c $< -o $@

$(BUILDDIR)cpfloat-static.o: $(BUILDDIR)cpfloat.c $(HEADER_DEPS)
	$(CC) $(CFLAGS) $(COPTIM) -fopenmp -c $< -o $@

LIBPCG_OBJ=$(DEPSDIR)pcg-c/src/pcg-global-32.o \
	$(DEPSDIR)pcg-c/src/pcg-advance-64.o \
	$(DEPSDIR)pcg-c/src/pcg-global-64.o \
	$(DEPSDIR)pcg-c/src/pcg-advance-128.o

$(LIBDIR)libcpfloat.so: $(BUILDDIR)cpfloat-shared.o libpcg $(LIBDIR)
	$(CC) -shared -o $@ $< $(LIBPCG_OBJ) $(LDLIBS) -L $(DEPSDIR)pcg-c/src

$(LIBDIR)libcpfloat.a: $(BUILDDIR)cpfloat-static.o libpcg $(LIBDIR)
	ar -cr $@ $< $(LIBPCG_OBJ)





MEXEXTENSION:=`$(MEXEXT)`

.PHONY: mexmat
mexmat: $(BINDIR)cpfloat.m $(BINDIR)cpfloat.$(MEXEXTENSION)

.PHONY: mexoct
mexoct: $(BINDIR)cpfloat.m $(BINDIR)cpfloat.mex

$(BINDIR)cpfloat.m: $(MEXDIR)cpfloat.m $(BINDIR)
	$(CP) $< $@

MEXSTRING="cd $(MEXDIR); \
	retval = cpfloat_compile('cpfloatdir', '$(SRCDIR)', \
		'pcgpath', '$(DEPSDIR)pcg-c/', \
		'compilerpath', '$(CC)'); \
	if retval \
		rehash(); \
		cpfloat_autotune('cpfloatdir', '$(SRCDIR)'); \
		cpfloat_compile('cpfloatdir', '$(SRCDIR)', \
			'pcgpath', '$(DEPSDIR)pcg-c/', \
			'compilerpath', '$(CC)'); \
	end; \
	exit;"

MEXEXTENSION:=`$(MEXEXT)`

$(BINDIR)cpfloat.$(MEXEXTENSION): $(MEXDIR)cpfloat.c libpcg $(BINDIR)
	$(MATLAB) -r $(MEXSTRING)
	$(MV) $(MEXDIR)cpfloat.$(MEXEXTENSION) $@

$(BINDIR)cpfloat.mex: $(MEXDIR)cpfloat.c libpcg $(BINDIR)
	$(OCTAVE) --eval $(MEXSTRING)
	$(MV) $(MEXDIR)cpfloat.mex $@





.PHONY: test
test: ctest-pcg libtest-pcg mtest otest

$(TESTDIR)cpfloat_test.c: $(TESTDIR)cpfloat_test.ts
	$(CHECKMK) clean_mode=1 $< > $@

$(BINDIR)cpfloat_test_pcg: $(TESTDIR)cpfloat_test.c libpcg | $(BINDIR)
	$(CC) $(CFLAGS) $(COPTIM) -fsanitize=undefined -o $@ $< \
		$(CHECKLIBS) $(LDFLAGS) $(LDLIBS)

.PHONY: ctest-pcg
ctest-pcg: $(BINDIR)cpfloat_test_pcg
	OMP_NUM_THREADS=1 $<
	$(MV) cpfloat_test.log $(TESTDIR)

$(BINDIR)cpfloat_test_c_prng: $(TESTDIR)cpfloat_test.c | $(BINDIR)
	$(CC) $(WFLAGS) $(ARCHFLAGS) -std=gnu99 -I$(SRCDIR) $(COPTIM) \
		-fsanitize=undefined -fopenmp -o $@ $< \
		$(CHECKLIBS) -lm -fopenmp

.PHONY: ctest-c-prng
ctest-c-prng: $(BINDIR)cpfloat_test_c_prng
	OMP_NUM_THREADS=1 $<
	$(MV) cpfloat_test.log $(TESTDIR)cpfloat_test_c_prng.log

$(BINDIR)cpfloat_test_pcg_no_omp: $(TESTDIR)cpfloat_test.c libpcg $(BINDIR)
	$(CC) $(WFLAGS) $(ARCHFLAGS) -std=gnu99 -I$(SRCDIR) \
		$(PCG_INCLUDE) $(COPTIM) -fsanitize=undefined -o $@ $< \
		$(CHECKLIBS) $(LDFLAGS) -lm -lpcg_random

.PHONY: ctest-pcg-no-omp
ctest-pcg-no-omp: $(BINDIR)cpfloat_test_pcg_no_omp
	$<
	$(MV) cpfloat_test.log $(TESTDIR)cpfloat_test_pcg_no_omp.log

$(BINDIR)cpfloat_test_c_prng_no_omp: $(TESTDIR)cpfloat_test.c $(BINDIR)
	$(CC) $(WFLAGS) $(ARCHFLAGS) -std=gnu99 -I$(SRCDIR) $(COPTIM) \
		-fsanitize=undefined -o $@ $< $(CHECKLIBS) -lm

.PHONY: ctest-c-prng-no-omp
ctest-c-prng-no-omp: $(BINDIR)cpfloat_test_c_prng_no_omp
	$<
	$(MV) cpfloat_test.log $(TESTDIR)cpfloat_test_c_prng_no_omp.log

$(TESTDIR)libcpfloat_test.c: $(TESTDIR)cpfloat_test.c
	sed '/#include "cpfloat_binary32.h"/d' $< > $@
	sed 's/#include "cpfloat_binary64.h"/#include "cpfloat.h"/g' $@ > cpfloath.temp
	$(MV) cpfloath.temp $@

$(BINDIR)libcpfloat_static_test: $(TESTDIR)libcpfloat_test.c \
		$(LIBDIR)libcpfloat.a $(HEADERS) $(INCDIR)cpfloat.h | $(BINDIR)
	$(CC) $(CFLAGS) $(COPTIM) -fsanitize=undefined -static -o $@ $< \
		-I$(INCDIR) -L$(LIBDIR) -lcpfloat $(CHECKLIBS) -fopenmp -lm

$(BINDIR)libcpfloat_shared_test: $(TESTDIR)libcpfloat_test.c \
		$(LIBDIR)libcpfloat.so $(HEADERS) $(INCDIR)cpfloat.h | $(BINDIR)
	$(CC) $(CFLAGS) $(COPTIM) -fsanitize=undefined -o $@ $< \
		-I$(INCDIR) -L$(LIBDIR) -lcpfloat $(CHECKLIBS) -lm

.PHONY: libtest-pcg
libtest-pcg: libtest-shared-pcg libtest-static-pcg

.PHONY: libtest-shared-pcg
libtest-shared-pcg: $(BINDIR)libcpfloat_shared_test
	export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$(LIBDIR); $<
	$(MV) cpfloat_test.log $(TESTDIR)libcpfloat_dynamic_test.log

.PHONY: libtest-static-pcg
libtest-static-pcg: $(BINDIR)libcpfloat_static_test
	$<
	$(MV) cpfloat_test.log $(TESTDIR)libcpfloat_static_test.log

.PHONY: mtest
mtest: MTESTSTRING="addpath('$(DEPSDIR)float_params'); \
		addpath('$(BINDIR)'); \
		cd $(TESTDIR); \
		cpfloat_test; \
		exit;"

mtest: $(BINDIR)cpfloat.$(MEXEXTENSION) $(BINDIR)cpfloat.m init(float_params)
	$(MATLAB) -r $(MTESTSTRING)

.PHONY: otest
otest: OTESTSTRING="pkglist=pkg('list'); \
		no_fenv=true; \
		for i=1:length(pkglist); \
			if strcmp(pkglist{i}.name, 'fenv'); \
				no_fenv = false; \
				break; \
			end; \
		end; \
		if no_fenv; \
			pkg install -forge fenv; \
		end; \
		pkg load fenv; \
		addpath('$(DEPSDIR)float_params'); \
		addpath('$(BINDIR)'); \
		cd $(TESTDIR); \
		cpfloat_test; \
		exit;"

otest: $(BINDIR)cpfloat.mex $(BINDIR)cpfloat.m init(float_params)
	$(OCTAVE) --eval $(OTESTSTRING)





.PHONY: docs
docs: $(DOCDIR)html

$(DOCDIR)Doxyfile:
	$(DOXYGEN) -g $(DOCDIR)Doxyfile

$(DOCDIR)xml: $(DOCDIR)Doxyfile $(DOCDIR)Doxyfile-project
	$(DOXYGEN) $(DOCDIR)Doxyfile-project

$(DOCDIR)html: $(DOCDIR)xml
	$(SPHINXBUILD) -M html "$(DOCDIR)source" "$(DOCDIR)"

.PHONY: example
example: $(BINDIR)example_manuscript

$(BINDIR)example_manuscript: $(EXAMPLEDIR)example_manuscript.c libpcg $(BINDIR)
	$(CC) $(CFLAGS) $(COPTIM) -o $@ $< $(LDFLAGS) $(LDLIBS)





.PHONY: cleanall
cleanall: clean cleanlib cleandeps cleantest cleandocs

.PHONY: clean
clean:
	$(RM) $(BINDIR)*

.PHONY: cleanlib
cleanlib:
	$(RM) -r $(BUILDDIR)*

.PHONY: cleandeps
cleandeps:
	cd $(DEPSDIR)pcg-c; $(MAKE) clean

.PHONY: cleantest
cleantest:
	$(RM) $(TESTDIR)cpfloat_test $(TESTDIR)*.c $(TESTDIR)*.log

.PHONY: cleandocs
cleandocs:
	$(RM) -r $(DOCDIR)Doxyfile $(DOCDIR)xml
	$(RM) -r $(DOCDIR)html $(DOCDIR)source/cpfloat





license.spdx:
	$(UTILDIR)generate_spdx.sh > $@

# CPFloat - Custom Precision Floating-point numbers.
#
# Copyright 2020 Massimiliano Fasi and Mantas Mikaitis
#
# This library is free software; you can redistribute it and/or modify it under
# the terms of the GNU Lesser General Public License as published by the Free
# Software Foundation; either version 2.1 of the License, or (at your option)
# any later version.
#
# This library is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more
# details.
#
# You should have received a copy of the GNU Lesser General Public License along
# with this library; if not, write to the Free Software Foundation, Inc., 51
# Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA
