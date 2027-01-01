# Single-process FSA. Source files remain separate from the historical 1.05 replay.
SRC := software/fsa-1.15.9/src
OBJ := build/obj
COMMON := $(filter-out $(SRC)/main/%, $(wildcard $(SRC)/*/*.cc))
OBJECTS := $(patsubst $(SRC)/%.cc,$(OBJ)/%.o,$(COMMON))
PROGRAMS := $(OBJ)/main/main.o $(OBJ)/main/gapcleaner.o
CXXFLAGS ?= -O2
FSA_FLAGS := -std=c++11 -DNDEBUG -Wno-deprecated -Wno-deprecated-declarations -Isoftware -I$(SRC)
PREFIX ?= /usr/local
PYTHON ?= python3

ifneq ($(MUMMER),)
FSA_FLAGS += -DMUMMER_EXEC='"$(MUMMER)"'
endif
ifneq ($(EXONERATE),)
ifeq ($(MUMMER),)
$(error EXONERATE also requires MUMMER)
endif
FSA_FLAGS += -DEXONERATE_EXEC='"$(EXONERATE)"'
endif

.PHONY: all check reproduce install clean FORCE
all: build/fsa

build/fsa: $(OBJ)/main/main.o $(OBJECTS)
build/gapcleaner: $(OBJ)/main/gapcleaner.o $(OBJECTS)
build/fsa build/gapcleaner:
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

# Refresh objects when the compiler, flags or optional anchor programs change.
$(OBJ)/options: FORCE
	@mkdir -p $(@D)
	@printf '%s\n' "$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(FSA_FLAGS) $(LDFLAGS) $(LDLIBS)" > $@.tmp
	@cmp -s $@.tmp $@ || cp $@.tmp $@
	@rm -f $@.tmp
FORCE:

$(OBJ)/%.o: $(SRC)/%.cc Makefile software/config.h $(OBJ)/options
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(FSA_FLAGS) $(if $(filter %dp.cc,$<),-Wno-tautological-compare) -MMD -MP -c $< -o $@

-include $(OBJECTS:.o=.d) $(PROGRAMS:.o=.d)

check: build/fsa
	$(PYTHON) software/check_cli.py

reproduce: check build/gapcleaner
	sh software/test.sh
	$(PYTHON) reproduction/check.py --binary
	$(PYTHON) reproduction/corrections.py

install: build/fsa
	install -d "$(DESTDIR)$(PREFIX)/bin"
	install -m 755 build/fsa "$(DESTDIR)$(PREFIX)/bin/fsa"

clean:
	rm -rf build/obj build/fsa build/gapcleaner build/legacy
