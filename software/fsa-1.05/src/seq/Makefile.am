AM_CPPFLAGS = -I$(top_srcdir)/src

noinst_LIBRARIES = libseq.a
libseq_a_SOURCES = \
	biosequence.cc \
	alignment.cc \
	gff.cc \
	stockholm.cc

LDADD = libseq.a \
	$(top_builddir)/src/util/libutil.a
bin_PROGRAMS = cmpalign
cmpalign_SOURCES = cmpalign.cc

noinst_HEADERS = \
	biosequence.h \
	alignment.h \
	gff.h \
	stockholm.h
