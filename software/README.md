# FSA software

| Version | Date | Use |
|---|---|---|
| [1.15.9](fsa-1.15.9/) | May 2014 | Default command-line aligner. Build with `make`. |
| [1.05](fsa-1.05/) | August 2008 | Historical aligner and `cmpalign` scorer. Build with `sh software/test.sh`. |

These are different releases. The [paper](https://doi.org/10.1371/journal.pcbi.1000392) appeared in May 2009. The exact build used for each published benchmark is unknown. Version 1.05 predates support for exonerate, which first appears in the [release notes](fsa-1.15.9/README) for version 1.09.

## Installation

Run from the repository root. The command-line build uses GNU Make and a C++11 compiler. We tested Apple Clang and GCC on Apple silicon. Compilers may warn about deprecated interfaces in the original sources.

```sh
make -j2
./build/fsa --version
make check
make install PREFIX="$HOME/.local"
```

Installation is optional. It copies only `fsa` into the chosen prefix's `bin` directory. The example above installs `$HOME/.local/bin/fsa`. The default prefix is `/usr/local`. The tests use Python 3.9 or later and the standard library.

### Optional anchors

The standard build runs without external aligners. For long DNA sequences the original program supports the MUMmer `mummer` executable and, optionally, `exonerate`. Give absolute executable paths without spaces when building. For example, with both programs installed in `/usr/local/bin`, run

```sh
make -j2 MUMMER=/usr/local/bin/mummer EXONERATE=/usr/local/bin/exonerate
```

Repeat the same settings on subsequent Make commands, including installation. The paths are compiled into the binary. The external programs are separate dependencies. Anchored runs were not tested in this reconstruction.

### Historical build

The [test script](test.sh) applies [four compatibility edits](compat.patch) to a temporary copy of 1.05. These fix a pointer access, use a portable stream flag type and supply two missing headers. The script builds `build/legacy/fsa` and `build/legacy/cmpalign`, then checks the example alignment. It requires `sh`, `patch`, `diff`, Make and a compiler with C++98 support.

`make reproduce` also builds the 1.15.9 `gapcleaner` utility to check [Theorem 7.1](../reproduction/notes.md#gap-openings). The historical help text overstates its optimality. The source files in both version directories are unchanged. The [root Makefile](../Makefile) and [configuration header](config.h) supply a single-process build. The full upstream distributions include additional tools. The GUI, Java Media Framework, database and distributed computing components are outside this build.

## Licenses

The upstream software notices and author credits are preserved. See the 1.15.9 [README](fsa-1.15.9/README), [LICENSE](fsa-1.15.9/LICENSE) and [GNU GPL](fsa-1.15.9/COPYING), and the 1.05 [README](fsa-1.05/README), [LICENSE](fsa-1.05/LICENSE) and [GNU GPL](fsa-1.05/COPYING). Individual source files also retain their own notices. [Provenance](../provenance/) · [Upstream distributions](https://sourceforge.net/projects/fsa/files/)
