
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Ian Holmes, Lars Barquist and Robert Bradley.
 */

#ifndef DOTPLOT_INCLUDED
#define DOTPLOT_INCLUDED

#define PROB_DISPLAY_CUTOFF 0.01

#include "util/strsaver.h"
#include "util/array2d.h"
#include "seq/biosequence.h"
#include "util/score.h"

/// Base class for probability matrices.
/*
 * Both alignment and fold (for e.g. Pair SCFGs) dotplots inherit from this class.
 */
struct Dotplot : array2d<Prob> {

  /// axis labels
  Biosequence xseq;
  Biosequence yseq;

  /// constructor
  Dotplot (const Biosequence& x, const Biosequence& y);
  Dotplot (const Biosequence& x, const Biosequence& y, const sstring xseqname, const sstring yseqname);

  /// output methods
  /*
   * For e.g. alignment dotplots, output is formatted as:
   * <cruft>
   * .   x1   x2   x3
   * y1  .2   .2   .2
   * y2  .2   .2   .2
   */
  void write_dotplot (const sstring& filename, const double cutoff = PROB_DISPLAY_CUTOFF) const;

  /// (For writing fold dotplots.)
  void write_dotplot (const sstring& prefix, const sstring& seqname, const double cutoff = PROB_DISPLAY_CUTOFF) const;

  /// (For writing alignment dotplots.)
  void write_dotplot (const sstring& prefix, const sstring& xseqname, const sstring& yseqname, const double cutoff = PROB_DISPLAY_CUTOFF) const;

};

#endif /*DOTPLOT_INCLUDED*/	
