SUBDIRS = src/util src/seq src/annealing src/fsa display perl examples doc

EXTRA_DIST = FAQ.html LICENSE

# Possibly regenerate version file if this is a git repository.
$(top_srcdir)/version.m4: FORCE
	@cd $(top_srcdir); if test -r version.sh; then ./version.sh; fi
.PHONY: FORCE
