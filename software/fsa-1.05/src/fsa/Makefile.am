AM_CPPFLAGS = -I$(top_srcdir)/src -finline-limit=10000

LDADD = \
	$(top_builddir)/src/annealing/libannealing.a \
	$(top_builddir)/src/seq/libseq.a \
	$(top_builddir)/src/util/libutil.a

bin_PROGRAMS = fsa

fsa_SOURCES = \
	fsa.cc \
	algebras.cc \
	aminoacid_indel2dp.cc \
	aminoaciddp.cc \
	anchors.cc \
	nucleotide_indel2dp.cc \
	nucleotidedp.cc

noinst_HEADERS = \
	algebras.h \
	aminoacid_indel2dp.h \
	aminoaciddp.h \
	anchors.h \
	dptables.h \
	mybanding.h \
	nucleotide_indel2dp.h \
	nucleotidedp.h
