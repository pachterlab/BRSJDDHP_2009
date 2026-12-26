AM_CPPFLAGS = -I$(top_srcdir)/src

noinst_LIBRARIES = libannealing.a
libannealing_a_SOURCES = \
	alignment_DAG.cc \
	dotplot.cc

LDADD = libannealing.a \
	$(top_builddir)/src/seq/libseq.a \
	$(top_builddir)/src/util/libutil.a

bin_PROGRAMS = gapcleaner
gapcleaner_SOURCES = gapcleaner.cc

noinst_HEADERS = \
	SafeVector.h \
	SparseMatrix.h \
	alignment_DAG.h \
	dotplot.h
