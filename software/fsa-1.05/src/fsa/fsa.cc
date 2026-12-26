
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Robert Bradley.
 */


///// Notes //////

/************************************
All nucleotide sequences are treated internally as RNA, meaning that 'T' gets converted to 'U'
(this is done when degenerate characters are randomized in build_multiple_alignment()).
Messing this up will make bad things happen!
NB It's safest to keep all sequences upper-case internally, although it *shouldn't* matter.
************************************/

/************************************
Dirichlet regularization scales:
The emission regularization scales correspond precisely to the total number of
pseudocount emissions because the seed distribution for pseudocount calculation
is normalized to 1.
The default values are (approximately) equal to the number of free parameters in a
symmetric pair emission matrix
  = 1/2 * n * (n - 1) + n
  => 1/2 * 4 * 3 + 4 = 10 for nucleotides
  => 1/2 * 20 * 19 + 20 = 210 for amino acids
The transition regularization scale is chosen completely arbitrarily.
************************************/

#define RNA_ALPHABET_STRING "ACGU"
#define PROTEIN_ALPHABET_STRING "ACDEFGHIKLMNPQRSTVWY"

#define NUM_HMM_STATES 7

#define MODEL_DEFAULT 1
#define TIME_DEFAULT 0.4
#define ALPHA_R_DEFAULT 1.3
#define ALPHA_Y_DEFAULT 1.3
#define BETA_DEFAULT 1.

#define EM_MIN_INC_DEFAULT 0.1
#define EM_MAX_ITER_DEFAULT 3
#define REGULARIZATION_NUC_TRANSITION_SCALE_DEFAULT 3.
#define REGULARIZATION_NUC_EMISSION_SCALE_DEFAULT 10.
#define REGULARIZATION_AA_TRANSITION_SCALE_DEFAULT 3.
#define REGULARIZATION_AA_EMISSION_SCALE_DEFAULT 210.

#define MIN_NUC_EMISSION_TRAINING_DATA 60
#define MIN_NUC_TRANSITION_TRAINING_DATA 60
#define MIN_AA_EMISSION_TRAINING_DATA 1596
#define MIN_AA_TRANSITION_TRAINING_DATA 60

#include <iostream>
#include <fstream>
#include <algorithm>

#include "util/rnd.h"
#include "util/opts_list.h"
#include "util/memcheck.h"
#include "seq/biosequence.h"
#include "seq/stockholm.h"

#include "fsa/mybanding.h"
#include "fsa/nucleotidedp.h"
#include "fsa/aminoaciddp.h"
#include "fsa/nucleotide_indel2dp.h"
#include "fsa/aminoacid_indel2dp.h"

#include "fsa/anchors.h"

#include "annealing/dotplot.h"
#include "annealing/SparseMatrix.h"
#include "annealing/alignment_DAG.h"

/// A struct to hold the alignment parameters and the DP bandwidth.
/*
 * Distributions aren't required to be normalized, so they can be used to hold pseudocounts as well.
 */
struct Params {

public:
  int bandwidth;        /// banding width (of DP matrix)

  double gap_open1;     /// gap-open probability (set 1 of indel states)
  double gap_extend1;   /// gap-extend probability (set 1 of indel states)

  double gap_open2;     /// gap-open probability (set 2 of indel states)
  double gap_extend2;   /// gap-extend probability (set 2 of indel states)

  double to_end;        /// probability to transition to End state of HMM (basically irrelevant)

  double time;                         /// evolutionary time parameter (for Jukes-Cantor & Tamura-Nei)
  vector<double> single_dist;          /// distribution over single nucleotides (for Insert and Delete states)
  vector<vector<double> > pair_dist;   /// distribution over pairs of aligned nucleotides (for Match state)

  // We must store the alphabet like this for sorting later on.
  // (HMMoC-generated DP code demands alphabetical sorting.)
  sstring alphabet_string; /// alphabet of the HMM

  /// one or two sets of indel states
  bool is_indel2;

  /// states of Pair HMM
  vector<sstring> states;

  /// transition probabilities of Pair HMM
  /*
   *     0     1       2       3       4       5   6
   * Start Match Insert1 Delete1 Insert2 Delete2 End
   */
  vector<vector<double> > transition_matrix;

  /// stationary distribution
  vector<double> stat_dist;


  /// constructor
  Params() {

    // initialize state names
    states.resize (NUM_HMM_STATES);
    states[0] = "Start"; states[1] = "Match"; states[2] = "Insert1"; states[3] = "Delete1"; states[4] = "Insert2"; states[5] = "Delete2"; states[6] = "End";

    // initialize transition matrix
    transition_matrix.assign (NUM_HMM_STATES, vector<double> (NUM_HMM_STATES, 0.));

    // initialize stationary distribution
    stat_dist.assign (NUM_HMM_STATES, 0.);

  }


  /// Initialize transition probabilities of Pair HMM.
  /*
   * @param left_match assume homologous regions to left of HMM
   * @param right_match assume homolgous regions to right of HMM
   *
   * Initialize the transition matrix with the desired HMM structure.
   *
   * If left_match is set, then a transition Start -> Match is forced.
   * This is appropriate if you know there is homology to the "left."
   * If right_match is set, then only the {Insert, Delete} -> End transitions
   * are disallowed.  This is appropriate if you know
   * there is homology to the "right."
   * Note that this transition matrix is NOT symmetric, but rather
   * favors aligments which "begin" with homologous regions and end
   * with possibly non-homologous regions.  This is intentional and reflects
   * the implicit assumptions most people make when constructing alignments.
   */
  void init_transition_matrix (bool left_match = false, bool right_match = false, bool ragged_ends = false) {
    
    // these must manually be set to 0 because they are re-estimated
    // by train_params even if the HMM only has 1 set of indel states
    // (sanity checks against divide-by-zero errors give it a non-zero value)
    if (!is_indel2)
      gap_open2 = gap_extend2 = 0.;

    // calculate stationary distribution of chain
    stat_dist[1] = (1 - gap_extend1) * (1 -gap_extend2) / ((1 - gap_extend1) * (1 - gap_extend2) + (gap_open1 / 2) * (1 - gap_extend2) + (gap_open2 / 2) * (1 - gap_extend1));
    stat_dist[2] = stat_dist[3] = ((gap_open1 / 2) / (2 * (1 - gap_extend1))) * stat_dist[1];
    stat_dist[4] = stat_dist[5] = ((gap_open2 / 2) / (2 * (1 - gap_extend2))) * stat_dist[1];

    // Start
    transition_matrix[0][1] = left_match ? 1.0 : 1.0 - gap_open1 - gap_open2;             // Start -> Match
    transition_matrix[0][2] = transition_matrix[0][3] = left_match ? 0. : gap_open1 / 2;  //       -> Insert1 | Delete1
    transition_matrix[0][4] = transition_matrix[0][5] = left_match ? 0. : gap_open2 / 2;  //       -> Insert2 | Delete2

    // Match
    transition_matrix[1][1] = 1.0 - gap_open1 - gap_open2 - to_end;      // Match -> Match
    transition_matrix[1][2] = transition_matrix[1][3] = gap_open1 / 2;   //       -> Insert1 | Delete1
    transition_matrix[1][4] = transition_matrix[1][5] = gap_open2 / 2;   //       -> Insert2 | Delete2
    transition_matrix[1][6] = to_end;                                    //       -> End

    // Insert1 and Delete1
    transition_matrix[2][2] = transition_matrix[3][3] = gap_extend1;                                                    // Insert1 -> Insert1
    transition_matrix[2][1] = transition_matrix[3][1] = right_match ? 1.0 - gap_extend1 : 1.0 - gap_extend1 - to_end;   //         -> Match
    transition_matrix[2][6] = transition_matrix[3][6] = right_match ? 0. : to_end;                                      //         -> End

    // Insert2 and Delete2
    transition_matrix[4][4] = transition_matrix[5][5] = gap_extend2;                                                    // Insert2 -> Insert2
    transition_matrix[4][1] = transition_matrix[5][1] = right_match ? 1.0 - gap_extend2 : 1.0 - gap_extend2 - to_end;   //         -> Match
    transition_matrix[4][6] = transition_matrix[5][6] = right_match ? 0. : to_end;                                      //         -> End

  }

  /// Normalize transition matrix to be a (left) stochastic matrix.
  void normalize_transition_matrix() {
    
    show_transition_matrix (cerr);
    for (int i = 0; i < (int) transition_matrix.size(); ++i) {
      if (i == 6) // don't try to normalize transitions from End
	continue;
      double total = 0;
      for (int j = 0; j < (int) transition_matrix[i].size(); ++j) {
	assert (transition_matrix[i][j] >= 0.);
	total += transition_matrix[i][j];
      }
      for (int j = 0; j < (int) transition_matrix[i].size(); ++j)
	transition_matrix[i][j] /= total;
    }
    show_transition_matrix (cerr);

  }

  /// Copy all parameters.
  /*
   * @param from Params template
   */
  void copy_all (const Params& from) {
    copy_indel (from);
    copy_subst (from);
    bandwidth = from.bandwidth;
  }

  /// Copy indel parameters (for transition probabilities).
  /*
   * @param from Params template
   */
  void copy_indel (const Params& from) {
    is_indel2 = from.is_indel2;
    gap_open1 = from.gap_open1;
    gap_open2 = from.gap_open2;
    gap_extend1 = from.gap_extend1;
    gap_extend2 = from.gap_extend2;
    to_end = from.to_end;
    transition_matrix.assign (from.transition_matrix.begin(), from.transition_matrix.end());
  }

  /// Copy emission distributions.
  /*
   * @param from Params template
   */
  void copy_subst (const Params& from) {
    time = from.time;
    single_dist.assign (from.single_dist.begin(), from.single_dist.end());
    pair_dist.assign (from.pair_dist.begin(), from.pair_dist.end());
    alphabet_string = from.alphabet_string;
  }

  /// Show indel parameters and the corresponding transition matrix.
  const void show_transition_matrix (ostream& o) const {

    // show raw params
    o << "gap_open1 = " << gap_open1 << endl;
    o << "gap_extend1 = " << gap_extend1 << endl;
    o << "gap_open2 = " << gap_open2 << endl;
    o << "gap_extend2 = " << gap_extend2 << endl;
    o << "to_end = " << to_end << endl;
    o << endl;

    // now show transition matrix
    int width = 15;
    // state label row
    o.width (width); o << "";
    for (int i = 0; i < (int) states.size(); ++i) {
      if (!is_indel2 && ((i == 4) || (i == 5)))
	continue;
      o.width (width);
      o << states[i];
    }
    o << endl;
    // transition matrix
    for (int i = 0; i < (int) states.size(); ++i) {
      if (!is_indel2 && ((i == 4) || (i == 5)))
	continue;
      o.width (width);
      o << states[i];
      for (int j = 0; j < (int) states.size(); ++j) {
	if (!is_indel2 && ((j == 4) || (j == 5)))
	  continue;
	o.width (width);
	o << setprecision (PRECISION_DEFAULT) << transition_matrix[i][j];
      }
      o << endl;
    }
    
  }

  /// Show emit distributions in human-readable format.
  const void show_emission (ostream& o) const {

    int width = 10;

    // single distribution
    // character label row
    o.width (width); o << "";
    for (int i = 0; i < (int) single_dist.size(); ++i) {
      o.width (width);
      o << alphabet_string[i];
    }
    o << endl;
    // actual entries
    o.width (width); o << "";
    for (int i = 0; i < (int) single_dist.size(); ++i) {
      o.width (width);
      Prob p = (single_dist[i] > DOUBLE_VERY_TINY) ? single_dist[i] : DOUBLE_VERY_TINY;
      o << setprecision (PRECISION_DEFAULT) << p;
    }
    o << endl; o << endl;

    // pair distribution
    // character label row
    o.width (width); o << "";
    for (int i = 0; i < (int) single_dist.size(); ++i) {
      o.width (width);
      o << alphabet_string[i];
    }
    o << endl;
    // actual entries
    for (int i = 0; i < (int) pair_dist.size(); ++i) {
      o.width (width);
      o << alphabet_string[i];
      for (int j = 0; j < (int) pair_dist.size(); ++j) {
	o.width (width);
	Prob p = (pair_dist[i][j] > DOUBLE_VERY_TINY) ? pair_dist[i][j] : DOUBLE_VERY_TINY;
	o << setprecision (PRECISION_DEFAULT) << p;
      }
      o << endl;
    }
    
  }

  /// Show all parameters.
  const void show (ostream& o) const {
    show_transition_matrix (o);
    show_emission (o);
  }

  /// Write transition probs to disk.
  /*
   * @param filename filename
   */
  const void write_transition (const sstring& filename) const {
    ofstream file (filename.c_str());
    if (!file)
      THROWEXPR ("Couldn't create file with name '" << filename << "'.");
    show_transition_matrix (file);
    file.close();
  }

  /// Write emission probs to disk.
  /*
   * @param filename filename
   */
  const void write_emission (const sstring& filename) const {
    ofstream file (filename.c_str());
    if (!file)
      THROWEXPR ("Couldn't create file with name '" << filename << "'.");
    show_emission (file);
    file.close();
  }

  /// Write emission probs in .dat-format file to disk for viewParams.pl to use.
  /*
   * @param filename filename
   */
  const void write_emission_dat (const sstring& filename) const {
    ofstream file (filename.c_str());
    if (!file)
      THROWEXPR ("Couldn't create file with name '" << filename << "'.");
    // print single_dist
    for (int i = 0; i < (int) single_dist.size(); ++i)
      file << i+1 << ' ' << single_dist[i] << endl; // viewParams.pl wants 1-based indexing
    // print pair_dist
    for (int i = 0; i < (int) single_dist.size(); ++i)
      for (int j = 0; j < (int) single_dist.size(); ++j)
	file << i+1 << ' ' << j+1 << ' ' << pair_dist[i][j] << endl;
    
    file.close();
  }

  /// Are the parameters biologically meaningful?
  /*
   * Returns false if odds (match) < odds (mismatch),
   * where odds (mismatch) = P (a ~ c) / (P (a) * P (c)), etc.
   */
  bool is_biological() const {
    for (int i = 0; i < (int) pair_dist.size(); ++i) {
      double match_odds = pair_dist[i][i] / (single_dist[i] * single_dist[i]);
      for (int j = i+1; j < (int) pair_dist.size(); ++j) {
	double mismatch_odds = max (pair_dist[i][j] / (single_dist[i] * single_dist[j]), pair_dist[j][i] / (single_dist[i] * single_dist[j]));
	if (match_odds < mismatch_odds)
	  return false;
      }
    }
    return true;
  }

  /// Compute branch-length based on log-det transform.
  /*
   * @param which specifies which index is the ancestral sequence
   *
   * which specifies which index (0 = first => columns, 1 = second => rows) of pair_dist
   * is the ancestral sequence.  It follows that
   *  which = 0 gives a right stochastic matrix,
   *     where summing over the second index (rows) of the conditional matrix submat gives 1.
   *  which = 1 gives a left stochastic matrix,
   *     where summing over the first index (columns) of the conditional matrix submat gives 1.
   */
  const double branch_length (int which) {
    vector<double> freq ((int) pair_dist.size(), 0.);
    vector<vector<double> > submat (pair_dist.begin(), pair_dist.end());    

    assert ((which == 0) || (which == 1));
    if (which == 0) {
      // assemble frequencies implied by pair_dist P(x,y):
      // sum over second index to get frequency of first index P(x)
      for (int i = 0; i < (int) pair_dist.size(); ++i)
	for (int j = 0; j < (int) pair_dist.size(); ++j)
	  freq[i] += pair_dist[i][j];
      // convert to conditional substitution matrix:
      // divide each entry by frequency of first index => P(x,y) / P(x) = P(y|x)
      // giving a distribution over the /second/ index 
      // (yes, this is counter-intuitive, but it makes sense in terms of the Ps)
      for (int i = 0; i < (int) pair_dist.size(); ++i)
	for (int j = 0; j < (int) pair_dist.size(); ++j)
	  submat[i][j] /= freq[i];
    } else {
      for (int i = 0; i < (int) pair_dist.size(); ++i)
	for (int j = 0; j < (int) pair_dist.size(); ++j)
	  freq[i] += pair_dist[j][i];
      for (int i = 0; i < (int) pair_dist.size(); ++i)
	for (int j = 0; j < (int) pair_dist.size(); ++j)
	  submat[i][j] /= freq[j];
    }

    // check that the probabilities sum appropriately, ie
    // that we actually do have a stochastic matrix
    if (which == 0) {
      for (int i = 0; i < (int) submat.size(); ++i) {
	double sum = 0.;
	for (int j = 0; j < (int) submat.size(); ++j)
	  sum += submat[i][j];
	assert (abs(1.0 - sum) < DOUBLE_VERY_TINY);
      }
    } else {
      for (int i = 0; i < (int) pair_dist.size(); ++i) {
	double sum = 0;
	for (int j = 0; j < (int) pair_dist.size(); ++j)
	  sum += submat[j][i];
	assert (abs(1.0 - sum) < DOUBLE_VERY_TINY);
      }
    }

    return logdet (submat);
  }

  /// Compute -log det.
  /*
   * \return -1 if undefined (if determinant < 0).
   */
  const double logdet (const vector<vector<double> >& matrix) {
    double det = determinant (matrix);
    return (det > 0.) ? (-log (det)) : -1;
  }

  /// Compute the determinant of the substitution matrix.
  /*
   * @param matrix matrix of interest
   */
  const double determinant (const vector<vector<double> >& matrix) {
    double det = 0;
    int dim = (int) matrix.size();
    assert (dim >= 2);

    if (dim == 2)
      det = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0];
    else {
      for (int j1 = 0; j1 < dim; ++j1) {
	vector<vector<double> > minor_mat (dim-1, vector<double> (dim-1));
	for (int i = 1; i < dim; ++i) {
	  int j2 = 0;
	  for (int j = 0; j < dim; ++j) {
	    if (j == j1)
	      continue;
	    minor_mat[i-1][j2] = matrix[i][j];
	    ++j2;
	  }
	}
	det += ((j1 % 2 == 0) ? 1 : -1) * matrix[0][j1] * determinant (minor_mat);
      }
    }

    return det;
  }

  /// Assert distributions normalized.
  void assert_normalized() const {
    double single_total = 0;
    double pair_total = 0;
    for (int i = 0; i < (int) pair_dist.size(); ++i) {
      assert (!(single_dist[i] < 0));
      single_total += single_dist[i];
      for (int j = 0; j < (int) pair_dist.size(); ++j) {
	assert (!(pair_dist[i][j] < 0));
	pair_total += pair_dist[i][j];
      }
    }
    assert (abs (1. - single_total ) < DOUBLE_TINY);
    assert (abs (1. - pair_total ) < DOUBLE_TINY);
  }

  /// Normalize distributions.
  void normalize() {
    double single_total = 0;
    double pair_total = 0;
    for (int i = 0; i < (int) pair_dist.size(); ++i) {
      assert (!(single_dist[i] < 0));
      single_total += single_dist[i];
      for (int j = 0; j < (int) pair_dist.size(); ++j) {
	assert (!(pair_dist[i][j] < 0));
	pair_total += pair_dist[i][j];
      }
    }
    for (int i = 0; i < (int) pair_dist.size(); ++i) {
      single_dist[i] /= single_total;
      for (int j = 0; j < (int) pair_dist.size(); ++j) {
	pair_dist[i][j] /= pair_total;
      }
    }
    assert_normalized();
  }

};


/// Accessor classes for the standard DP algorithms (nucleotide).
class NucleotideWithoutBanding {

public:
  
  typedef NucleotideAlignDPTable    DPTable;
  typedef NucleotideAlignBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Forward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Backward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelch (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

};

/// Accessor classes for the banded DP algorithms (nucleotide).
class NucleotideWithBanding {

public:

  typedef NucleotideAlignWithBandingDPTable    DPTable;
  typedef NucleotideAlignWithBandingBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::ForwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelchBanding (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

};

/// Accessor classes for the standard DP algorithms (amino acid).
class AminoAcidWithoutBanding {

public:
  
  typedef AminoAcidAlignDPTable    DPTable;
  typedef AminoAcidAlignBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
      return ::Forward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Backward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelch (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

};

/// Accessor classes for the banded DP algorithms (amino acid).
class AminoAcidWithBanding {

public:

  typedef AminoAcidAlignWithBandingDPTable    DPTable;
  typedef AminoAcidAlignWithBandingBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::ForwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelchBanding (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

};

/// Accessor classes for the standard DP algorithms (nucleotide with 2 sets of indel states).
class NucleotideIndel2WithoutBanding {

public:
  
  typedef NucleotideIndel2AlignDPTable    DPTable;
  typedef NucleotideIndel2AlignBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Forward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Backward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelch (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

};

/// Accessor classes for the banded DP algorithms (nucleotide with 2 sets of indel states).
class NucleotideIndel2WithBanding {

public:

  typedef NucleotideIndel2AlignWithBandingDPTable    DPTable;
  typedef NucleotideIndel2AlignWithBandingBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::ForwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelchBanding (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

};

/// Accessor classes for the standard DP algorithms (amino acid with 2 sets of indel states).
class AminoAcidIndel2WithoutBanding {

public:
  
  typedef AminoAcidIndel2AlignDPTable    DPTable;
  typedef AminoAcidIndel2AlignBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Forward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::Backward (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelch (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix);
  }

};

/// Accessor classes for the banded DP algorithms (amino acid with 2 sets of indel states).
class AminoAcidIndel2WithBanding {

public:

  typedef AminoAcidIndel2AlignWithBandingDPTable    DPTable;
  typedef AminoAcidIndel2AlignWithBandingBaumWelch  BaumWelchCounters;

  static bfloat Forward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::ForwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat Backward (DPTable** ppOutTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBanding (ppOutTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

  static bfloat BackwardBaumWelch (BaumWelchCounters& bw, DPTable* pInTable, Params& params, const sstring& iSequence1, const sstring& iSequence2) {
    return ::BackwardBaumWelchBanding (bw, pInTable, iSequence1, iSequence2, params.single_dist, params.pair_dist, params.transition_matrix, params.bandwidth);
  }

};



/// Create alignment dotplot from DP matrices.
template<class T>
Dotplot get_alignment_dotplot_engine (Params& params, const Named_seq& xseq, const Named_seq& yseq,
				      bool left_match = false, bool right_match = false, bool ragged_ends = false) {

  // print log message
  if (CTAGGING(6,FSA))
    CTAG(6,FSA) << "Summing over alignments of '" << xseq.first << "' and '" << yseq.first << "' to get posterior probs." << endl;

  int xlen = (int) xseq.second.length();
  int ylen = (int) yseq.second.length();

  // initialize transition matrix
  params.init_transition_matrix (left_match, right_match, ragged_ends);

  // ensure that left_match and right_match are reasonable
  assert ((xlen >= ((int) left_match + (int) right_match)) && (ylen >= ((int) left_match + (int) right_match)));

  // calculate the Forward and Backward tables, to compute posteriors
  typename T::DPTable *pFW, *pBW;
  bfloat fw = T::Forward (&pFW, params, xseq.second, yseq.second);
  T::Backward (&pBW, params, xseq.second, yseq.second);

  if (CTAGGING(5,FSA))
    CTAG(5,FSA) << "Per-site log-likelihood = " << log (fw) / ((int) xseq.second.length() + (int) yseq.second.length()) << "." << endl;

  Dotplot dotplot (xseq.second, yseq.second);
  string inner_seq = "sequence2";
  int match_id = pBW->getId ("match");

  // the first coordinate in getProb refers to the fastest coordinate (inner loop), sequence2;
  // therefore switch x and y when calling getProb if necessary
  if (pFW->outputId[0] == inner_seq) {

    bfloat total = pBW->getProb ("start", 0, 0);
    for (int x = 0; x < xlen; ++x) {
      for (int y = 0; y < ylen; ++y) {
	Prob& p = dotplot (x, y);
	p += pFW->getProb (match_id, y + 1, x + 1) * pBW->getProb (match_id, y + 1, x + 1) / total; // HMMoC DP accessor code is 1-based
      }
    }

  }
  // else don't
  else {

    bfloat total = pBW->getProb ("start", 0, 0);
    for (int x = 0; x < xlen; ++x) {
      for (int y = 0; y < ylen; ++y) {
	Prob& p = dotplot (x, y);
	p += pFW->getProb (match_id, x + 1, y + 1) * pBW->getProb (match_id, x + 1, y + 1) / total; // HMMoC DP accessor code is 1-based
      }
    }

  }

  // finished, so clean up
  delete pFW;
  delete pBW;

  return dotplot;
}


/// Create an alignment posterior probability Post_probs from DP matrices.
/*
 * @param params parameters
 * @param xseq first sequence X
 * @param yseq second sequence Y
 * \return Post_probs (format expected by SparseMatrix constructor).
 *
 * The construction of the Post_probs object guarantees proper lexical sorting.
 */
template<class T>
Post_probs get_alignment_post_probs_engine (Params& params, const Named_seq& xseq, const Named_seq& yseq,
					    bool left_match, bool right_match, bool ragged_ends) {

  // print log message
  if (CTAGGING(6,FSA))
    CTAG(6,FSA) << "Summing over alignments of '" << xseq.first << "' and '" << yseq.first << "' to get posterior probs." << endl;

  int xlen = (int) xseq.second.length();
  int ylen = (int) yseq.second.length();

  // initialize transition matrix
  params.init_transition_matrix (left_match, right_match, ragged_ends);

  // ensure that left_match and right_match are reasonable
  assert ((xlen >= ((int) left_match + (int) right_match)) && (ylen >= ((int) left_match + (int) right_match)));

  // calculate the Forward and Backward tables, to compute posteriors
  typename T::DPTable *pFW, *pBW;
  bfloat fw = T::Forward (&pFW, params, xseq.second, yseq.second);
  T::Backward (&pBW, params, xseq.second, yseq.second);

  if (CTAGGING(5,FSA))
    CTAG (5,FSA) << "Per-site log-likelihood = " << log (fw) / (xlen + ylen) << "." << endl;

  // first assemble posterior vector from post prob information
  Post_probs post_probs;

  string inner_seq = "sequence2";
  int match_id = pBW->getId ("match");

  // the first coordinate in getProb refers to the fastest coordinate (inner loop), sequence2;
  // therefore switch x and y when calling getProb if necessary
  if (pFW->outputId[0] == inner_seq) {

    bfloat total = pBW->getProb ("start", 0, 0);
    for (int x = 0; x < xlen; ++x) {
      for (int y = 0; y < ylen; ++y) {
	Prob p = pFW->getProb (match_id, y + 1, x + 1) * pBW->getProb (match_id, y + 1, x + 1) / total; // HMMoC DP accessor code is 1-based
	// sparse storage
	if (p >= POSTERIOR_PROB_CUTOFF)
	  post_probs.push_back (Post_prob (x, y, p));
      }
    }

  }
  // else don't
  else {

    bfloat total = pBW->getProb ("start", 0, 0);
    for (int x = 0; x < xlen; ++x) {
      for (int y = 0; y < ylen; ++y) {
	Prob p = pFW->getProb (match_id, x + 1, y + 1) * pBW->getProb (match_id, x + 1, y + 1) / total; // HMMoC DP accessor code is 1-based
	// sparse storage
	if (p >= POSTERIOR_PROB_CUTOFF)
	  post_probs.push_back (Post_prob (x, y, p));
      }
    }

  }

  // finished, so clean up
  delete pFW;
  delete pBW;

  return post_probs;
}

/// Use Baum-Welch training to estimate transition (indel) and emission parameters.
/*
 * @param params parameters
 * @param named_seqs sequence data
 * @param seq_pairs sequence pairs to consider
 * @param learn_gap learn indel parameters
 * @param learn_emit learn emit parameters
 * @param regularize regularize parameters
 * @param pseudocounts pseudocounts for emission regularization with a Dirichlet
 * @param iterations maximum number of rounds of EM
 * @param min_inc minimum fractional increase in log-likelihood before termination
 *
 * Unsupervised training on the passed list of sequences.
 * Returns the total forward likelihood.
 * Dirichlet regularization according to the passed pseudocounts (held in a Params object, but not normalized).
 */
template<class T>
bool train_params_engine (Params& params, const Named_seqs& named_seqs, const Pair_vector& seq_pairs,
			  bool left_match, bool right_match, bool ragged_ends,
			  bool learn_gap, bool learn_emit, bool regularize, const Params& pseudocounts, int iterations, double min_inc) {

  // get number of seqs
  int num_seqs = (int) named_seqs.size();
  int num_seq_pairs = (int) seq_pairs.size();

  // log
  assert (num_seqs >= 2);
  sstring what_training;
  if (learn_gap && learn_emit)
    what_training << "gap and emit";
  else if (learn_gap && !learn_emit)
    what_training << "gap";
  else if (!learn_gap && learn_emit)
    what_training << "emit";
  else
    what_training << "nothing; why am I training?";
  if ((num_seqs == 2) && CTAGGING(6,FSAEM))
    CTAG(6,FSAEM) << "Training parameters (" << what_training << ") for '" << named_seqs[0].first << "' and '" << named_seqs[1].first << "'." << endl;
  else if ((num_seqs != 2) && CTAGGING(8,FSAEM))
    CTAG(8,FSAEM) << "Training parameters (" << what_training << ") for " << named_seqs.size() << " sequences (using " << num_seq_pairs << "/" << num_seqs * (num_seqs - 1) / 2 << " possible sequence pairs)." << endl;

  // get alphabet size and alphabet
  int alphabet_size = (int) params.alphabet_string.length();

  // init DP tables
  typename T::DPTable* pFW;
  typename T::BaumWelchCounters baum_welch;

  bfloat curr_fw_total = 0;
  bfloat prev_fw_total = 0;

  string emit1 = "emit1";
  string emit2 = "emit2";
  string emit12 = "emit12";

  for (int iter = 1; iter <= iterations; ++iter) { // 1-based for easy logging
    
    // initialize transition matrix
    params.init_transition_matrix (left_match, right_match, ragged_ends);

    // reset counts and begin round of EM
    baum_welch.resetCounts();
    curr_fw_total = 0;
    int sites = 0;

    if ((num_seqs == 2) && CTAGGING(6,FSAEM))
      CTAG(6,FSAEM) << "Beginning EM round " << iter << "/" << iterations << endl;
    else if ((num_seqs != 2) && CTAGGING(7,FSAEM))
      CTAG(7,FSAEM) << "Beginning EM round " << iter << "/" << iterations << endl;

    // accumulate counts for all sequence pairs
    for (int cnt = 0; cnt < (int) seq_pairs.size(); ++cnt) {
      int i = seq_pairs[cnt].first;
      int j = seq_pairs[cnt].second;

      sites += named_seqs[i].second.size() + named_seqs[j].second.size();

      // ensure that left_match and right_match are reasonable
      assert (((int) named_seqs[i].second.length() >= ((int) left_match + (int) right_match)) && ((int) named_seqs[j].second.length() >= ((int) left_match + (int) right_match)));

      // calculate the forward DP table
      bfloat fw = T::Forward (&pFW, params, named_seqs[i].second, named_seqs[j].second);
      curr_fw_total += fw;

      if (CTAGGING(4,FSAEM))
	CTAG(4,FSAEM) << "Adding counts for '" << named_seqs[i].first << "' and '" << named_seqs[j].first << "' (per-site log-likelihood = " << log (fw) / (named_seqs[i].second.size()+named_seqs[j].second.size()) << ")" << endl;

      // calculate the Baum-Welch estimated transition counts
      bfloat bw = T::BackwardBaumWelch (baum_welch, pFW, params, named_seqs[i].second, named_seqs[j].second);

      // log progress
      if (num_seqs > 2) {
	int percent_done = (int) floor ((100.0 * (cnt+1) / num_seq_pairs) + 0.5);
	if (CTAGGING(7,FSA))
	  CTAG(7,FSA) << "Processed sequence pair '" << named_seqs[i].first << "' and '" << named_seqs[j].first << "' (" << percent_done << "% complete)." << endl;
      }

      // remove the forward table
      delete pFW;
    }

    if (learn_gap) {

      // get the expected transition counts
      double trMM = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trMM")];
      double trMI1 = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trMI1")];
      double trMD1 = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trMD1")];

      // these guys don't exist if only 1 set of indel states, so do this to avoid a segfault...
      double trMI2 = params.is_indel2 ? (double) baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trMI2")] : 0.;
      double trMD2 = params.is_indel2 ? (double) baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trMD2")] : 0.;

      double trI1I1 = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trI1I1")];
      double trI1M = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trI1M")];
      double trD1D1 = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trD1D1")];
      double trD1M = baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trD1M")];

      double trI2I2 = params.is_indel2 ? (double) baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trI2I2")] : 0.;
      double trI2M = params.is_indel2 ? (double) baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trI2M")] : 0.;
      double trD2D2 = params.is_indel2 ? (double) baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trD2D2")] : 0.;
      double trD2M = params.is_indel2 ? (double) baum_welch.transitionBaumWelchCount00[baum_welch.transitionIndex ("trD2M")] : 0.;

      double match_to_indel1 = trMI1 + trMD1 + DOUBLE_TINY; // ensure sanity
      double indel1_to_indel1 = trI1I1 + trD1D1 + DOUBLE_TINY;
      double match_to_indel2 = trMI2 + trMD2 + DOUBLE_TINY;
      double indel2_to_indel2 = trI2I2 + trD2D2 + DOUBLE_TINY;
      double from_match = trMM + match_to_indel1 + match_to_indel2 + DOUBLE_TINY;
      double from_indel1 = trI1I1 + trI1M + trD1D1 + trD1M + DOUBLE_TINY;
      double from_indel2 = trI2I2 + trI2M + trD2D2 + trD2M + DOUBLE_TINY;

      // log transition counts
      if (CTAGGING(-1,FSAEM)) {
	CL << "Transition counts:" << endl
	   << "match_to_indel1 = " << match_to_indel1 << endl
	   << "match_to_indel2 = " << match_to_indel2 << endl
	   << "indel1_to_indel1 = " << indel1_to_indel1 << endl
	   << "indel2_to_indel2 = " << indel2_to_indel2 << endl
	   << "from_match = " << from_match << endl
	   << "from_indel1 = " << from_indel1 << endl
	   << "from_indel2 = " << from_indel2 << endl;
      }

      // regularization
      if (regularize) {
	// add pseudocounts, scaled by the number of sequence pairs
	if (CTAGGING(2,FSAEM))
	  CL << "Adding transition pseudocounts" << endl;
	match_to_indel1 += pseudocounts.gap_open1 * num_seq_pairs;
	match_to_indel2 += pseudocounts.gap_open2 * num_seq_pairs;
	from_match += pseudocounts.gap_open1 * num_seq_pairs + pseudocounts.gap_open2 * num_seq_pairs;
	indel1_to_indel1 += pseudocounts.gap_extend1 * num_seq_pairs;
	indel2_to_indel2 += pseudocounts.gap_extend2 * num_seq_pairs;
	from_indel1 += pseudocounts.gap_extend1 * num_seq_pairs;
	from_indel2 += pseudocounts.gap_extend2 * num_seq_pairs;

	// log counts post-regularization
	if (CTAGGING(-1,FSAEM)) {
	  CL << "Transition counts after regularization:" << endl
	     << "match_to_indel1 = " << match_to_indel1 << endl
	     << "match_to_indel2 = " << match_to_indel2 << endl
	     << "indel1_to_indel1 = " << indel1_to_indel1 << endl
	     << "indel2_to_indel2 = " << indel2_to_indel2 << endl
	     << "from_match = " << from_match << endl
	     << "from_indel1 = " << from_indel1 << endl
	     << "from_indel2 = " << from_indel2 << endl;
	}
      }

      // re-estimate indel parameters
      params.gap_open1 = match_to_indel1 / from_match;
      params.gap_extend1 = indel1_to_indel1 / from_indel1;
      params.gap_open2 = match_to_indel2 / from_match;
      params.gap_extend2 = indel2_to_indel2 / from_indel2;

      // force indel paramaters to be sane:
      // Problems can arise b/c the Insert->Match transitions are calculated internally in the DP code as 
      //    1.0 - gap_extend - to_end
      // and Match->Match probs as
      //    1.0 - gap_open - to_end
      // If gap_extend becomes 1 (as is wont to happen), then this quantity becomes negative and Very Bad Things can happen.
      // Make sure that it doesn't:
      // Force all transition probabilities to be in the range [DOUBLE_TINY, 1.0 - DOUBLE_TINY].
      params.gap_open1 = (params.gap_open1 > (1.0 - DOUBLE_TINY)) ? 1.0 - DOUBLE_TINY : params.gap_open1;
      params.gap_open1 = (params.gap_open1 < DOUBLE_TINY) ? DOUBLE_TINY : params.gap_open1;
      params.gap_extend1 = (params.gap_extend1 > (1.0 - DOUBLE_TINY)) ? 1.0 - DOUBLE_TINY : params.gap_extend1;
      params.gap_extend1 = (params.gap_extend1 < DOUBLE_TINY) ? DOUBLE_TINY : params.gap_extend1;
      params.gap_open2 = (params.gap_open2 > (1.0 - DOUBLE_TINY)) ? 1.0 - DOUBLE_TINY : params.gap_open2;
      params.gap_open2 = (params.gap_open2 < DOUBLE_TINY) ? DOUBLE_TINY : params.gap_open2;
      params.gap_extend2 = (params.gap_extend2 > (1.0 - DOUBLE_TINY)) ? 1.0 - DOUBLE_TINY : params.gap_extend2;
      params.gap_extend2 = (params.gap_extend2 < DOUBLE_TINY) ? DOUBLE_TINY : params.gap_extend2;

    }

    // re-estimate emission parameters
    if (learn_emit) {

      // accumulate total counts for normalization and log expected counts
      double singletotal = 0;
      double pairtotal = 0;
      if (CTAGGING(-1,FSAEM))
	CL << "Emission counts:" << endl;
      for (int i = 0; i < alphabet_size; ++i) {
	if (CTAGGING(-1,FSAEM)) {
	  CL << " " << emit1 << "[" << params.alphabet_string[i] << "]: " << baum_welch.emissionBaumWelchCount10[i][baum_welch.emissionIndex (emit1)] << endl
	     << " " << emit2 << "[" << params.alphabet_string[i] << "]: " << baum_welch.emissionBaumWelchCount01[i][baum_welch.emissionIndex (emit2)] << endl;
	}
	singletotal += baum_welch.emissionBaumWelchCount10[i][baum_welch.emissionIndex (emit1)] + baum_welch.emissionBaumWelchCount01[i][baum_welch.emissionIndex (emit2)];
      }
      for (int i = 0; i < alphabet_size; ++i) {
	for (int j = 0; j < alphabet_size; ++j) {
	  if (CTAGGING(-1,FSAEM))
	    CL << " " << emit12 << "[" << params.alphabet_string[i] << params.alphabet_string[j] << "]: " << baum_welch.emissionBaumWelchCount11[i][j][baum_welch.emissionIndex (emit12)] << endl;
	  pairtotal += baum_welch.emissionBaumWelchCount11[i][j][baum_welch.emissionIndex (emit12)];
	}
      }
      
      // regularization
      if (regularize) {
	// add pseudocounts, scaled by the number of sequence pairs
	if (CTAGGING(2,FSAEM))
	  CL << "Adding emission pseudocounts" << endl;
	for (int i = 0; i < alphabet_size; ++i) {
	  baum_welch.emissionBaumWelchCount10[i][baum_welch.emissionIndex (emit1)] += pseudocounts.single_dist[i] * num_seq_pairs; // scale by number of sequence pairs b/c pseudocounts are for a single pairwise comparison
	  baum_welch.emissionBaumWelchCount01[i][baum_welch.emissionIndex (emit2)] += pseudocounts.single_dist[i] * num_seq_pairs;
	  singletotal += 2 * pseudocounts.single_dist[i] * num_seq_pairs;
	  for (int j = 0; j < alphabet_size; ++j) {
	    baum_welch.emissionBaumWelchCount11[i][j][baum_welch.emissionIndex (emit12)] += pseudocounts.pair_dist[i][j] * num_seq_pairs;
	    pairtotal += pseudocounts.pair_dist[i][j] * num_seq_pairs;
	  }
	}

	// log counts post-regularization
	if (CTAGGING(-1,FSAEM)) {
	  CL << "Emission counts after regularization:" << endl;
	  for (int i = 0; i < alphabet_size; ++i) {
	    CL << " " << emit1 << "[" << params.alphabet_string[i] << "]: " << baum_welch.emissionBaumWelchCount10[i][baum_welch.emissionIndex (emit1)] << endl
	       << " " << emit2 << "[" << params.alphabet_string[i] << "]: " << baum_welch.emissionBaumWelchCount01[i][baum_welch.emissionIndex (emit2)] << endl;
	  }
	  for (int i = 0; i < alphabet_size; ++i)
	    for (int j = 0; j < alphabet_size; ++j)
	      CL << " " << emit12 << "[" << params.alphabet_string[i] << params.alphabet_string[j] << "]: " << baum_welch.emissionBaumWelchCount11[i][j][baum_welch.emissionIndex (emit12)] << endl;
	}

      }

      // re-estimate emission params
      for (int i = 0; i < alphabet_size; ++i) {
	params.single_dist[i] = (baum_welch.emissionBaumWelchCount10[i][baum_welch.emissionIndex (emit1)] + baum_welch.emissionBaumWelchCount01[i][baum_welch.emissionIndex (emit2)]) / singletotal;
	for (int j = 0; j < alphabet_size; ++j)
	  params.pair_dist[i][j] = baum_welch.emissionBaumWelchCount11[i][j][baum_welch.emissionIndex (emit12)] / pairtotal;
      }

    }

    // log all new params
    if (CTAGGING(1,FSAEM)) {
      CL << "Parameter estimates after EM round " << iter << "/" << iterations << endl;
      if (learn_gap)
	params.show_transition_matrix (CL);
      if (learn_emit)
	params.show_emission (CL);
    }

    params.assert_normalized();

    // check that fractional increase in log-likelihood is sufficient to continue
    // (conditional to cover case of first iteration)
    const double inc = abs (static_cast<double> (log (curr_fw_total) / ((abs (log (prev_fw_total)) < DOUBLE_TINY) ? 1 : log (prev_fw_total)) - 1.0));
    if ((curr_fw_total <= prev_fw_total) || (inc < min_inc))	// fractional improvement too low, so stop
      {
	// did our probabilities fail to increase?
	if ((curr_fw_total + DOUBLE_TINY < prev_fw_total) && CTAGGING(7,FSAEM)) // ignore rounding errors
	  CL << "Warning: per-site log-likelihood dropped from " << log (prev_fw_total) / sites
				<< " to " << log (curr_fw_total) / sites << " during EM." << endl;
	if (CTAGGING(4,FSAEM))
	  CL << "Failed EM fractional improvement threshold of " << min_inc << "; stopping (inc = " << inc << ")." << endl;
	break;
      }
    prev_fw_total = curr_fw_total;

  }

  return true;
}



/// This class holds a running FSA program.
struct FSA {

  // option list
  Opts_list opts;

  // output
  bool write_stockholm;    /// output Stockholm instead of MFA
  bool write_params;       /// write bubbleplot-format files showing emission parameters during training
  bool write_divergences;  /// write divergences to file
  bool write_dotplots;     /// write dotplot-format files showing post. prob. matrices
  bool show_intermediates; /// show all intermediate alignments produced during sequence annealing
  bool output_for_gui;     /// log intermediate alignments formatted for GUI displayer
  sstring gui_prefix;    /// prefix for gui output file

  // model options
  bool is_indel2;      /// 1 or 2 sets of indel states
  double gap_open1;    /// gap-open probability of set 1 of indel states
  double gap_extend1;  /// gap-extend probability of set 1 of indel states
  double gap_open2;    
  double gap_extend2;
  bool ragged_ends;    /// allow for easy insertions and deletions at ends of sequences
  int model;           /// substitution model (also used as seed for learning)
  double time;         /// Jukes-Cantor/Tamura-Nei evolutionary time parameter
  double alpha_R;      /// Tamura-Nei alpha_R parameter
  double alpha_Y;      /// Tamura-Nei alpha_Y parameter
  double beta;         /// Tamura-Nei beta parameter

  // parameter estimation options
  bool learn_gap;                           /// learn indel parameters
  bool learn_emit_db;                       /// learn emit parameters over all sequences
  bool learn_emit_bypair;                   /// learn emit parameters for each pair
  bool nolearn;                             /// no learning (redundant but convenient)
  bool regularize;                          /// regularize learned parameters with Dirichlet distribution specified by model
  double regularization_emission_scale;     /// scaling factor (per sequence pair) for the Dirichlet pseudocounts for emissions (nuc or aa)
  double regularization_transition_scale;   /// scaling factor (per sequence pair) for the Dirichlet pseudocounts for transitions (nuc or aa)
  double em_min_inc;                        /// minimal fractional increase in log-likelihood per round EM
  int em_max_iter;                          /// max number of rounds of EM
  int min_emit_training_data;               /// minimum amount of sequence data for training emission probs
  int min_gap_training_data;                /// minimum amount of sequence data for training indel probs

  // sequence annealing options
  double gap_factor;                   /// the gap factor
  bool enable_dynamic_weights;         /// dynamic edge-weight calculation
  int num_refinement_steps;            /// number of iterative refinement steps

  // alignment speedup options
  int bandwidth;                       /// banding width
  double fraction_alignment_pairs;     /// fraction of all (n choose 2) pairs to consider during alignment inference
  int num_alignment_pairs;             /// total number of all (n choose 2) pairs to consider during alignment inference
  double fraction_training_pairs;      /// fraction of all (n choose 2) pairs to consider during parameter training
  int num_training_pairs;              /// total number of all (n choose 2) pairs to consider during parameter training
  bool fast_defaults;                  /// only look at 10 * Erdos-Renyi threshold percent of sequence pairs for alignment
  int max_ram;                         /// maximum RAM (in megabytes) to use for DP

  // anchoring options
  bool anchored;                       /// use anchor annealing
  int anchor_minlen;                   /// minimum anchor length
  int anchor_max_join_length;          /// maximum separation of parallel, adjacent anchor to concatenate
  bool use_translated;                 /// perform anchoring in protein space

  // sequence composition
  bool is_rna;
  bool is_protein;

  // sequence alphabet
  Alphabet alphabet;       /// store alphabet for randomizing degenerate characters, etc.
  sstring alphabet_string;  /// store alphabet in alphabetical order (VERY IMPORTANT!)

  // sequence data
  FASTA_sequence_database seq_db;   /// hold all input sequence data
  Named_seqs named_seqs;            /// hold all input sequence data (FSA's internal format)
  Pair_vector alignment_seq_pairs;  /// hold sequence pairs to be used for alignment
  Pair_vector training_seq_pairs;   /// hold sequence pairs to be used for parameter training (only relevant if learn_emit_db is set)
  int num_seqs;                     /// total number of input sequences
  int num_seq_pairs;                /// total number of possible input sequence pairs

  // parameters
  vector<Params> alignment_params;    /// hold (trained) parameters for each alignment_seq_pair

  // main methods
  void init_opts();
  void input_data();
  void set_up_defaults();
  void parse_opts();
  void choose_seq_pairs();
  void build_multiple_alignment();
  void build_anchored_multiple_alignment();
  int run();

  // params and pseudocounts
  vector<Prob> count_char_freq (const Named_seqs& named_seqs);
  void init_indel_params (Params& params);
  void init_subst_params (Params& params, const vector<Prob>& char_freq, int model = MODEL_DEFAULT, double time = TIME_DEFAULT);
  void init_pseudocounts (Params& pseudo, const Params& seed, double transition_scale, double emit_scale);

  // inference
  bool train_params (Params& params, const Named_seqs& named_seqs, const Pair_vector& subset,
		     bool left_match, bool right_match, bool ragged_ends,
		     const Params& pseudocounts, bool learn_emit);
  Post_probs get_alignment_post_probs (Params& params, const Named_seq& xseq, const Named_seq& yseq,
				       bool left_match, bool right_match, bool ragged_ends);
  Dotplot get_alignment_dotplot (Params& params, const Named_seq& xseq, const Named_seq& yseq,
				 bool left_match, bool right_match, bool ragged_ends);

  // misc
  double erdos_renyi_p_cutoff (int nodes);
  void show_divergences (ostream& o);
  int estimate_ram_needed (int xlen, int ylen);

  // constructor
  FSA (int argc, char** argv);

};

/// constructor
FSA::FSA (int argc, char** argv) :
  opts (argc, argv),
  alphabet (RNA_alphabet)
{ }

/// Main program: creates & runs an FSA object from command-line args.
int main (int argc, char** argv) {
  FSA fsa (argc, argv);
  return fsa.run();
}

/// Initialize command-line options.
void FSA::init_opts() {

  opts.newline();
  INIT_CONSTRUCTED_OPTS_LIST (opts, -1, "[options] <sequence file(s)>", "Distance-based alignment of DNA, RNA and proteins.");

  opts.print_title ("Output options");
  opts.add ("-stockholm", write_stockholm = false, "output Stockholm alignments (default is multi-FASTA format)", false);
  opts.add ("-write-params", write_params = false, "write learned emission distributions (substitution matrices) to disk", false);
  opts.add ("-write-posteriors", write_dotplots = false, "write learned pairwise posterior alignment probability matrices to disk", false);
  opts.add ("-write-divergences", write_divergences = false, "write pairwise divergences using log-det transform on learned substitution matrices to disk", false);
  opts.add ("-show-intermediates", show_intermediates = false, "show all intermediate alignments produced by sequence annealing", false);  
  opts.add ("-gui", output_for_gui = false, "as above, but formattted for interactive Java GUI", false);
  opts.newline();

  opts.print_title ("Pair HMM model options");
  opts.add ("-indel2", is_indel2, "use two sets of indel states in pair HMM (default is one set)", true);
  opts.add ("-gapopen1", gap_open1 = 0., "initial gap-open probability (for set 1 of indel states)", false);       // the command-line values, if passed, are used in init_indel()
  opts.add ("-gapextend1", gap_extend1 = 0., "initial gap-extend probability (for set 1 of indel states)", false);
  opts.add ("-gapopen2", gap_open2 = 0., "initial gap-open probability (for set 2 of indel states)", false);
  opts.add ("-gapextend2", gap_extend2 = 0., "initial gap-extend probability (for set 2 of indel states)", false);
  // --raggedends option disabled for now (8/6/08)
  //  opts.add ("-raggedends", ragged_ends = false, "favor padding indels at starts and ends of sequences", true);
  ragged_ends = false;
  opts.add ("-model", model = MODEL_DEFAULT, "initial substitution model: 0 = Jukes-Cantor, 1 = Tamura-Nei / BLOSUM62-like (proteins)", true);
  opts.add ("-time", time = TIME_DEFAULT, "Jukes-Cantor/Tamura-Nei evolutionary time parameter", true);
  opts.add ("-alphar", alpha_R = ALPHA_R_DEFAULT, "Tamura-Nei rate alpha_R (transition: purine)", true);
  opts.add ("-alphay", alpha_Y = ALPHA_Y_DEFAULT, "Tamura-Nei rate alpha_Y (transition: pyrimidine)", true);
  opts.add ("-beta", beta = BETA_DEFAULT, "Tamura-Nei rate beta (transversion)", true);
  opts.newline();

  opts.print_title ("Parameter estimation options");
  opts.add ("-learngap", learn_gap, "estimate indel probabilities for each pair of sequences (--nolearngap to disable)", true);
  opts.add ("-learnemit-bypair", learn_emit_bypair, "(default for DNA and RNA) estimate emission probabilities for each pair of sequences (--nolearnemit-bypair to disable)", false);
  opts.add ("-learnemit-db", learn_emit_db, "(default for proteins) estimate emission probabilities averaged over all sequences (--nolearnemit-db to disable)", false);
  opts.add ("-nolearn", nolearn = false, "disable ALL parameter learning", false);
  opts.add ("-regularize", regularize, "regularize learned emission and gap probabilities with Dirichlet prior", true);
  opts.add ("-regularization-gapscale", regularization_transition_scale, "scaling factor for transition prior", false);
  opts.add ("-regularization-emitscale", regularization_emission_scale, "scaling factor for emission Dirichlet prior", false);
  opts.add ("-mininc", em_min_inc = EM_MIN_INC_DEFAULT, "minimum fractional increase in log-likelihood per round of EM", true);
  opts.add ("-maxrounds", em_max_iter = EM_MAX_ITER_DEFAULT, "maximum number of iterations of EM", true);
  opts.add ("-minemitdata", min_emit_training_data, "minimum amount of sequence data (# of aligned pairs of characters) for training emission probs", false);
  opts.add ("-mingapdata", min_gap_training_data, "minimum amount of sequence data (# of aligned pairs of characters) for training gap probs", false);
  opts.newline();

  opts.print_title ("Multiple alignment options: sequence annealing");
  // hack to use #define directive
  sstring gf_opt; gf_opt << "gap factor; 0 for highest sensitivity (the internal effective minimum is " << POSTERIOR_PROB_CUTOFF << "); >1 for higher specificity";
  opts.add ("gf -gapfactor", gap_factor = 1, gf_opt.c_str(), true);
  opts.add ("-dynamicweights", enable_dynamic_weights = true, "enable dynamic edge re-weighting", true);
  opts.add ("-refinement", num_refinement_steps = 0, "number of iterative refinement steps (-1 to unlimit)", false);
  opts.newline();

  opts.print_title ("Alignment speedup options: many sequences");
  opts.add ("-alignment-fraction", fraction_alignment_pairs = 1., "randomized fraction of all (n choose 2) pairs of sequences to consider during alignment inference", true);
  opts.add ("-alignment-number", num_alignment_pairs = 0, "total number of (randomized) pairs of sequences to consider during alignment inference", false);
  opts.add ("-learning-fraction", fraction_training_pairs = 1., "randomized fraction of all (n choose 2) pairs of sequences to consider during parameter learning", true);
  opts.add ("-learning-number", num_training_pairs = 0, "total number of (randomized) pairs of sequences to consider during parameter learning", true);
  opts.print ("      Note that --learning-fraction and --learning-number are only relevant when --learnemit-db is set."); opts.newline();
  opts.add ("-fast", fast_defaults = false, "fast alignment: look at 5 * Erdos-Renyi threshold percent of sequence pairs for alignment and max of 100 for learning", false);
  opts.newline();
  opts.add ("-maxram", max_ram = (int) (0.8 * total_ram()), "maximum RAM to use (in megabytes)", true); // use 80% of max RAM by default
  opts.add ("-bandwidth", bandwidth = 0, "banding (default is no banding)", false);
  opts.newline();

  opts.print_title ("Alignment speedup options: long sequences");
  opts.add ("-anchored", anchored = false, "use anchoring (--noanchored to disable)", false);
  opts.add ("-minlen", anchor_minlen, "minimum length of exact matches for anchoring", false);
  opts.add ("-maxjoinlen", anchor_max_join_length = 2, "maximum ungapped separation of parallel adjacent anchors to join", true);
  opts.add ("-translated", use_translated = false, "perform anchoring in protein space", true);

  opts.print ("Input sequence file must be in FASTA format."); opts.newline();
  opts.newline();
  opts.print ("FSA attempts to automatically figure out an appropriate parameter seed, learning strategy, etc.;"); opts.newline();
  opts.print ("you can override its automated choices with the above options.");

}

/// Input data.
/*
 * Detects whether nucleotide (DNA or RNA) or amino acid sequence.
 * Also adjusts the default regularization scales as appropriate.
 */
void FSA::input_data() {

  // get sequence filenames
  const vector<sstring>& seq_filename = opts.get_not_opts();
  
  // check for at least one sequence file
  if (seq_filename.size() == 0)
    THROWEXPR (opts.short_help() << "Please specify at least one sequence file.");
  // read everything in as a Stockholm alignment
  for_const_contents (vector<sstring>, seq_filename, sf)
    {
      ifstream in (sf->c_str());
      if (!in) THROWEXPR ("Sequence file not found: '" << *sf << "'.");
      seq_db.read_FASTA (in);
    }
  // check names are unique
  seq_db.index.assert_names_unique (true);
  // update the sequence database index
  seq_db.update_index();

  // figure out which alphabet we're using
  if (seq_db.matches_alphabet (RNA_alphabet)) {
    is_rna = true;
    is_protein = false;
    alphabet = RNA_alphabet;
    // store alphabet as string
    // NB can't use e.g. Alphabet::chars_uc because not alphabetical sorting (which we require).
    alphabet_string = RNA_ALPHABET_STRING;
  }
  else if (seq_db.matches_alphabet (Protein_alphabet)) {
    is_rna = false;
    is_protein = true;
    alphabet = Protein_alphabet;
    alphabet_string = PROTEIN_ALPHABET_STRING;
  }
  else {
    THROWEXPR ("This doesn't seem to be nucleotide or amino acid sequence; I'm bailing.");
  }
  seq_db.update_alphabet (&alphabet);
  seq_db.seqs_update (alphabet, (Profile_flags_enum::Profile_flags) (Profile_flags_enum::DSQ | Profile_flags_enum::SCORE));
  // important note: at this point the dsq, etc. have degenerate characters randomized, but
  // this actual Named_profile::seq's still have the original sequence data (complete with degenerate characters).

  // calculate some statistics
  num_seqs = (int) seq_db.size();
  num_seq_pairs = num_seqs * (num_seqs - 1) / 2;
  if (num_seqs < 2)
    THROWEXPR (opts.short_help() << "You must include at least 2 sequences to be aligned.");
  CTAG(9,FSA) << "Read " << num_seqs << " sequences." << endl;

  // get gui filename
  gui_prefix << *(seq_filename.begin());

}

/// Construct preset options for DNA, RNA and proteins.
/*
 * Sets up default HMM structure (1 or 2 sets of indel states),
 * learning strategy and memory and speed usage before command-line
 * options (which may override these values) are parsed.
 */
void FSA::set_up_defaults() {

  // set regularization scales to defaults
  regularization_transition_scale = is_rna ? REGULARIZATION_NUC_TRANSITION_SCALE_DEFAULT : REGULARIZATION_AA_TRANSITION_SCALE_DEFAULT;
  regularization_emission_scale = is_rna ? REGULARIZATION_NUC_EMISSION_SCALE_DEFAULT : REGULARIZATION_AA_EMISSION_SCALE_DEFAULT;

  // set training data cutoffs to defaults
  min_emit_training_data = is_rna ? MIN_NUC_EMISSION_TRAINING_DATA : MIN_AA_EMISSION_TRAINING_DATA;
  min_gap_training_data = is_rna ? MIN_NUC_TRANSITION_TRAINING_DATA : MIN_AA_TRANSITION_TRAINING_DATA;

  // set up anchoring defaults
  anchor_minlen = is_rna ? ANCHOR_NUC_MINLEN_DEFAULT : ANCHOR_AA_MINLEN_DEFAULT;

  int meanlen = (int) floor (seq_db.mean_length());

  // model
  bool rna_defaults = (is_rna && (meanlen <= 200)) ? true : false;
  bool longrna_defaults = (is_rna && (meanlen > 200)) ? true : false;
  bool protein_defaults = (is_protein) ? true : false;

  // small RNA
  if (rna_defaults) {
    is_indel2 = false;
    model = 1;
    time = 0.4;
    alpha_R = 1.3;
    alpha_Y = 1.3;
    beta = 1;
    learn_gap = true;
    learn_emit_bypair = true;
    learn_emit_db = false;
    regularize = true;
    anchored = false;
  }

  // same as rna_default, but with anchoring
  if (longrna_defaults) {
    is_indel2 = false;
    model = 1;
    time = 0.4;
    alpha_R = 1.3;
    alpha_Y = 1.3;
    beta = 1;
    learn_gap = true;
    learn_emit_bypair = true;
    learn_emit_db = false;
    regularize = true;
    anchored = true;
  }

  // protein:
  if (protein_defaults) {
    is_indel2 = false;
    model = 1;
    learn_gap = (num_seq_pairs * meanlen > min_gap_training_data) ? true : false;
    learn_emit_bypair = false;
    learn_emit_db = (num_seq_pairs * meanlen > min_emit_training_data) ? true : false;
    regularize = true;
    anchored = false;
  }

}

/// Parse options.
/*
 * Provides opportunity for command-line options to override defaults.
 */
void FSA::parse_opts() {

  opts.parse_or_die();

  // sane parameters
  if ((time < 0) || (alpha_R < 0) || (alpha_Y < 0) || (beta < 0))
    THROWEXPR ("Jukes-Cantor and Tamura-Nei parameters --time, --alphar, --alphay and --beta must be positive.");

  // check that bandwidth is sane
  if (bandwidth < 0)
    THROWEXPR ("Please specify a positive banding width.");

  // don't allow too many iterations of EM
  if (em_max_iter > EM_MAX_ITER_DEFAULT) {
    CL << "Reducing max rounds of EM to " << EM_MAX_ITER_DEFAULT << endl;
    em_max_iter = EM_MAX_ITER_DEFAULT;
  }
  
  // check learning strategy is consistent
  if (learn_emit_db && learn_emit_bypair)
    THROWEXPR ("Cannot both learn across all seqs and by pair.  Please tell me which to ignore with --nolearnemit-db or --nolearnemit-bypair.");

  // enforce no learning if so requested
  if (nolearn)
    learn_emit_db = learn_emit_bypair = learn_gap = false;

  // check that regularization is sane
  if ((regularization_transition_scale < 0) || (regularization_emission_scale < 0))
    THROWEXPR ("Regularization scales must be >= 0.");

  // warning about low gap factor
  if (gap_factor < POSTERIOR_PROB_CUTOFF)
    CL << "A gap factor < " << POSTERIOR_PROB_CUTOFF << " is not allowed; " << POSTERIOR_PROB_CUTOFF << " will be used internally instead." << endl;

  // fast options:
  //  Scaled by 5 (so we do ~90% of all (10 choose 2) pairs for an alignment of 15 sequences)
  //  100 =~ (15 choose 2) => the number of pairwise comparisons available for an alignment of 15 sequences.
  if (fast_defaults) {
    fraction_alignment_pairs = 5 * erdos_renyi_p_cutoff (num_seqs);
    num_training_pairs = 100;
  }

  // convert from fraction to absolute number of pairs for inference (alignment and training)
  // if num_alignment_pairs not specified, then initialize with 
  //  fraction_alignment_pairs if specified
  //  all pairs if not
  if (num_alignment_pairs < DOUBLE_TINY)
    num_alignment_pairs = (int) floor (num_seq_pairs * fraction_alignment_pairs);
  if (num_training_pairs < DOUBLE_TINY)
    num_training_pairs = (int) floor (num_seq_pairs * fraction_training_pairs);

  // now store fractions (used for logging)
  fraction_alignment_pairs = num_alignment_pairs / num_seq_pairs;
  fraction_training_pairs = num_training_pairs / num_seq_pairs;

  // make sure that we can generate a spanning tree to get a complete alignment
  if (num_alignment_pairs < (num_seqs - 1))
    THROWEXPR("You must allow at least (N - 1) = " << num_seqs - 1 << " sequence pairs with --alignment-fraction or --alignment-number in order to get a complete alignment.");

  // make sure that we can do the same for training
  if (num_training_pairs < 1)
    THROWEXPR("You must allow at least 1 sequence pair with --learning-fraction or --learning-number in order to learn parameters.");

  // make sure that a reasonable number of alignment pairs are requested
  if (num_alignment_pairs > num_seq_pairs) {
    CL << "Warning: Reducing --alignment-number " << num_alignment_pairs << " to " << num_seq_pairs << ", the maximum possible number of unique sequence pairs." << endl;
    num_alignment_pairs = num_seq_pairs;
  }

  // ensure training pairs are a subset of alignment pairs
  if (num_training_pairs > num_alignment_pairs) {
    if (learn_emit_db) // only warn if it's relevant
      CL << "Warning: Reducing --training-number " << num_training_pairs << " to the specified --alignment-number " << num_alignment_pairs
	 << ".  You cannot train over more sequence pairs than you use for alignment."
	 << endl;
    num_training_pairs = num_alignment_pairs;
  }

  // no point in writing divergences unless learning by pair
  if (!learn_emit_bypair && write_divergences)
    THROWEXPR ("Writing divergences doesn't make sense unless --learnemit-bypair is set.");

  // can't learn by db if anchored
  if (learn_emit_db && anchored)
    THROWEXPR ("Only --learnemit-bypair is allowed for anchoring (learning over all seqs isn't well-defined with anchors).");

  // don't try to translate sequence if we're already in protein space
  if (is_protein && use_translated)
    use_translated = false;

  // refinement
  if (num_refinement_steps == -1)
    num_refinement_steps = 99999999;

}



/// Init indel parameters.
// This is a bit weird: It initializes the values to the defaults,
// then checks to see if command-line values were passed.  If so, 
// then it uses those instead.
void FSA::init_indel_params (Params& params) {

  params.is_indel2 = is_indel2;
  params.to_end = 0.001;

  // if nucleotide
  if (is_rna) {
    if (!is_indel2) {
      params.gap_open1 = 0.02;
      params.gap_extend1 = 0.3;
      params.gap_open2 = 0;
      params.gap_extend2 = 0;
    } else {
      params.gap_open1 = 0.012; // have mixture components still sum to gap_open prob of 0.02 as above
      params.gap_extend1 = 0.4;
      params.gap_open2 = 0.008;
      params.gap_extend2 = 0.9;
    }
  }
  // if amino acid (Probcons defaults for these -- taken from probcons/Defaults.h)
  else {
    if (!is_indel2) {
      params.gap_open1 = 0.01993141696f;
      params.gap_extend1 = 0.7943345308f;
      params.gap_open2 = 0;
      params.gap_extend2 = 0;
    } else {
      params.gap_open1 = 0.0119511066f;
      params.gap_extend1 = 0.3965826333f;
      params.gap_open2 = 0.008008334786f;
      params.gap_extend2 = 0.8988758326f;
    }
  }

  // initialize indel params to command-line values if passed
  if (gap_open1 > DOUBLE_TINY)
    params.gap_open1 = gap_open1;
  if (gap_extend1 > DOUBLE_TINY)
    params.gap_extend1 = gap_extend1;
  if (gap_open2 > DOUBLE_TINY)
    params.gap_open2 = gap_open2;
  if (gap_extend2 > DOUBLE_TINY)
    params.gap_extend2 = gap_extend2;

  // log seed params
  if (CTAGGING(-1,FSAEM)) {
    CL << "Seed indel parameters:" << endl;
    params.show_transition_matrix (CL);
  }

}

/// Get character frequencies.
/*
 * @param named_seqs sequence data
 * Force tiny value for all characters, even if absent.
 */
// NB: We CANNOT use seq_db.get_null_model (alphabet.size())
// because it will return an answer sorted non-alphabetically =>
// will give us WRONG results!
vector<Prob> FSA::count_char_freq (const Named_seqs& named_seqs) {

  if (CTAGGING(5,FSA))
    CL << "Counting empirical character frequencies." << endl;

  map<char,int> char_cnt;
  for (int c = 0; c < (int) alphabet_string.length(); ++c)
    char_cnt[alphabet_string[c]] = 0;

  double total = DOUBLE_TINY * (int) alphabet_string.length(); // account for tiny values (ensure proper normalization)
  for (int i = 0; i < (int) named_seqs.size(); ++i) {
    sstring seq = named_seqs[i].second;
    seq.to_upper(); // ensure upper-case (alphabet_string is upper-case)
    for (int c = 0; c < (int) seq.length(); ++c) {
      assert (alphabet.contains_strict (seq[c])); // ensure no degenerate characters for safety
      char ch = seq[c]; // handle case of 'T'
      if ((is_rna) && ((ch == 'T') || (ch == 't')))
	ch = 'U';
      ++char_cnt[ch];
    }
    total += (int) seq.length();
  }
  vector<Prob> char_freq ((int) alphabet_string.length(), 0.);
  for (int c = 0; c < (int) alphabet_string.length(); ++c)
    char_freq[c] = (DOUBLE_TINY + char_cnt[alphabet_string[c]]) / total;

  return char_freq;
}

/// Init substitution parameters (both nuc and amino acid).
/*
 * @param params parameters to initialize
 * @param char_freq empirical character frequencies
 * @param model substitution model to use
 * @param time evolutionary time parameter of substitution model
 */
void FSA::init_subst_params (Params& params, const vector<Prob>& char_freq, int model /* = MODEL_DEFAULT */, double time /* = TIME_DEFAULT */) {

  // time parameter
  params.time = time;

  // alphabet_string
  params.alphabet_string = alphabet_string;

  // allocate memory
  params.single_dist.resize (alphabet.size());
  params.pair_dist.resize (alphabet.size());
  for (int i = 0; i < alphabet.size(); i++)
    params.pair_dist[i].resize (alphabet.size());

  // init nuc models
  if (is_rna) {

    // ProbConsRNA defaults (taken from probconsRNA/Defaults.h)
    double probcons_single[4] = {
      0.2270790040f, 0.2422080040f, 0.2839320004f, 0.2464679927f };
    double probcons_pair[4][4] = {
      { 0.1487240046f, 0.0184142999f, 0.0361397006f, 0.0238473993f },
      { 0.0184142999f, 0.1583919972f, 0.0275536999f, 0.0389291011f },
      { 0.0361397006f, 0.0275536999f, 0.1979320049f, 0.0244289003f },
      { 0.0238473993f, 0.0389291011f, 0.0244289003f, 0.1557479948f } };


    // now set up the substitution model
    switch (model) {

    case 0: // Jukes-Cantor model
      for (int i = 0; i < 4; i++) {
	params.single_dist[i] = 1 / 4.0;
	for (int j = 0; j < 4; j++) {
	  if (i == j) {
	    params.pair_dist[i][j] = params.single_dist[i] * (1/4.0 + (3/4.0) * exp (-4.0 * time / 3.0));
	  } else {
	    params.pair_dist[i][j] = params.single_dist[i] * (1/4.0 - (1/4.0) * exp (-4.0 * time / 3.0));
	  }
	}
      }
      break;

    case 1: // Tamura-Nei model
      // empirical char freqs
      params.single_dist.assign (char_freq.begin(), char_freq.end());
      for (int i = 0; i < 4; i++) {
	for (int j = 0; j < 4; j++) {
	  double alphai = (i == 0 || i == 2) ? alpha_R : alpha_Y;
	  double pj = (j == 0 || j == 2) ? (char_freq[0] + char_freq[2]) : (char_freq[1] + char_freq[3]); // piR or piY, as appropriate for j
	  assert (alphai > 0 && pj > 0);
	  // if no change
	  if (i == j) {
	    params.pair_dist[i][j] = exp (-(alphai + beta) * time)
	      + exp (-beta * time) * (1 - exp (-alphai * time)) * (char_freq[j] / pj)
	      + (1 - exp (-beta * time)) * char_freq[j];
	    params.pair_dist[i][j] *= char_freq[i]; // convert from subst. prob. to joint prob.
	  }
	  // else if transition
	  else if (abs (i - j) == 2) {
	    params.pair_dist[i][j] = 0.
	      + exp (-beta * time) * (1 - exp (-alphai * time)) * (char_freq[j] / pj)
	      + (1 - exp (-beta * time)) * char_freq[j];
	    params.pair_dist[i][j] *= char_freq[i];
	  }
	  // else transversion
	  else {
	    params.pair_dist[i][j] = 0.
	      + 0.
	      + (1 - exp (-beta * time)) * char_freq[j];
	    params.pair_dist[i][j] *= char_freq[i];
	  }
	}
      }
      break;

    case 5: // ProbCons
      for (int i = 0; i < 4; i++) {
	params.single_dist[i] = probcons_single[i];
	for (int j = 0; j < 4; j++) {
	  params.pair_dist[i][j] = probcons_pair[i][j];
	}
      }
      break;

    default:
      THROWEXPR ("Model " << model << " does not exist.  Please choose a valid model." << endl);
    }

  }

  // proteins
  else {
    
    // BLOSUM62 matrix (taken from probcons/Defaults.h and converted per my AA sorting)
    double BLOSUM62_single[20] = {
      0.07831005, 0.02189704, 0.05130349, 0.05615771, 0.04463228, 0.07783433, 0.02601093, 0.06511648, 0.05877077, 0.09716489, 0.02438117, 0.04433257, 0.03940142, 0.03585766, 0.05246024, 0.05849916, 0.05115306, 0.07343426, 0.01203523, 0.03124726 };
    double BLOSUM62_pair[20][20] = {
      { 0.02373072, 0.00145515, 0.00223549, 0.00332218, 0.00165004, 0.00597898, 0.00114353, 0.00318853, 0.00331693, 0.00449576, 0.00148878, 0.00210228, 0.00230618, 0.00219102, 0.00244502, 0.00631752, 0.00389995, 0.00533241, 0.00039119, 0.0013184 },
      { 0.00145515, 0.0101347, 0.00036798, 0.00037956, 0.00052274, 0.00071206, 0.00026421, 0.0009404, 0.00046951, 0.00138494, 0.00037421, 0.00042479, 0.00034766, 0.00032102, 0.00044701, 0.00094867, 0.00073798, 0.00119152, 0.00010666, 0.00036626 },
      { 0.00223549, 0.00036798, 0.01911178, 0.004968, 0.00069041, 0.00235249, 0.00097077, 0.00105355, 0.00252518, 0.00161966, 0.00047808, 0.0035354, 0.00125381, 0.00176784, 0.00161657, 0.00285226, 0.00180488, 0.00127915, 0.00016015, 0.00066005 },
      { 0.00332218, 0.00037956, 0.004968, 0.01676565, 0.00078814, 0.0021486, 0.00131767, 0.00124207, 0.0042842, 0.00222063, 0.00076105, 0.00224738, 0.0015155, 0.00345128, 0.00268865, 0.00293898, 0.0021676, 0.00178697, 0.00023815, 0.00092548 },
      { 0.00165004, 0.00052274, 0.00069041, 0.00078814, 0.01661038, 0.00115204, 0.00072545, 0.00279948, 0.00087222, 0.00533369, 0.00116111, 0.00084658, 0.00060701, 0.00059248, 0.00090768, 0.00119036, 0.00107595, 0.00256159, 0.00085751, 0.00368739 },
      { 0.00597898, 0.00071206, 0.00235249, 0.0021486, 0.00115204, 0.04062876, 0.00103704, 0.0014252, 0.00259311, 0.00212853, 0.00066504, 0.00288882, 0.00155601, 0.00142432, 0.00194865, 0.00381962, 0.00214841, 0.00194579, 0.00038786, 0.00089301 },
      { 0.00114353, 0.00026421, 0.00097077, 0.00131767, 0.00072545, 0.00103704, 0.00867996, 0.00059716, 0.00121376, 0.00111754, 0.00042237, 0.00141205, 0.00049078, 0.00113901, 0.00132105, 0.00116422, 0.00077747, 0.00071553, 0.00019097, 0.00131038 },
      { 0.00318853, 0.0009404, 0.00105355, 0.00124207, 0.00279948, 0.0014252, 0.00059716, 0.01778263, 0.00157852, 0.01071834, 0.00224097, 0.00104273, 0.00103767, 0.00100883, 0.00138145, 0.00173565, 0.00248968, 0.01117956, 0.00039549, 0.00127857 },
      { 0.00331693, 0.00046951, 0.00252518, 0.0042842, 0.00087222, 0.00259311, 0.00121376, 0.00157852, 0.01612228, 0.00259626, 0.0009612, 0.0025731, 0.00154836, 0.00312308, 0.0059565, 0.00312633, 0.00250862, 0.00210897, 0.00028448, 0.00100817 },
      { 0.00449576, 0.00138494, 0.00161966, 0.00222063, 0.00533369, 0.00212853, 0.00111754, 0.01071834, 0.00259626, 0.03583921, 0.00461939, 0.00160275, 0.0015731, 0.00180553, 0.00246811, 0.00250962, 0.00302273, 0.0091446, 0.00076736, 0.00219713 },
      { 0.00148878, 0.00037421, 0.00047808, 0.00076105, 0.00116111, 0.00066504, 0.00042237, 0.00224097, 0.0009612, 0.00461939, 0.00409522, 0.00063401, 0.00046718, 0.00075546, 0.00076734, 0.00087787, 0.00093371, 0.00197461, 0.00016253, 0.00054105 },
      { 0.00210228, 0.00042479, 0.0035354, 0.00224738, 0.00084658, 0.00288882, 0.00141205, 0.00104273, 0.0025731, 0.00160275, 0.00063401, 0.01281864, 0.00100282, 0.00158223, 0.00207782, 0.00301397, 0.00220144, 0.00136609, 0.00021006, 0.0007496 },
      { 0.00230618, 0.00034766, 0.00125381, 0.0015155, 0.00060701, 0.00155601, 0.00049078, 0.00103767, 0.00154836, 0.0015731, 0.00046718, 0.00100282, 0.01846071, 0.00090111, 0.00106268, 0.00180037, 0.00147982, 0.00135781, 0.00015674, 0.00047608 },
      { 0.00219102, 0.00032102, 0.00176784, 0.00345128, 0.00059248, 0.00142432, 0.00113901, 0.00100883, 0.00312308, 0.00180553, 0.00075546, 0.00158223, 0.00090111, 0.00756604, 0.00253532, 0.00191155, 0.00154526, 0.00132844, 0.00020592, 0.00070192 },
      { 0.00244502, 0.00044701, 0.00161657, 0.00268865, 0.00090768, 0.00194865, 0.00132105, 0.00138145, 0.0059565, 0.00246811, 0.00076734, 0.00207782, 0.00106268, 0.00253532, 0.01775118, 0.0022454, 0.00186053, 0.00169359, 0.00029139, 0.0009943 },
      { 0.00631752, 0.00094867, 0.00285226, 0.00293898, 0.00119036, 0.00381962, 0.00116422, 0.00173565, 0.00312633, 0.00250962, 0.00087787, 0.00301397, 0.00180037, 0.00191155, 0.0022454, 0.01346609, 0.00487295, 0.00241601, 0.00026525, 0.00102648 },
      { 0.00389995, 0.00073798, 0.00180488, 0.0021676, 0.00107595, 0.00214841, 0.00077747, 0.00248968, 0.00250862, 0.00302273, 0.00093371, 0.00220144, 0.00147982, 0.00154526, 0.00186053, 0.00487295, 0.01299436, 0.00343452, 0.00024961, 0.00094759 },
      { 0.00533241, 0.00119152, 0.00127915, 0.00178697, 0.00256159, 0.00194579, 0.00071553, 0.01117956, 0.00210897, 0.0091446, 0.00197461, 0.00136609, 0.00135781, 0.00132844, 0.00169359, 0.00241601, 0.00343452, 0.02075171, 0.00038538, 0.00148001 },
      { 0.00039119, 0.00010666, 0.00016015, 0.00023815, 0.00085751, 0.00038786, 0.00019097, 0.00039549, 0.00028448, 0.00076736, 0.00016253, 0.00021006, 0.00015674, 0.00020592, 0.00029139, 0.00026525, 0.00024961, 0.00038538, 0.00563625, 0.00069226 },
      { 0.0013184, 0.00036626, 0.00066005, 0.00092548, 0.00368739, 0.00089301, 0.00131038, 0.00127857, 0.00100817, 0.00219713, 0.00054105, 0.0007496, 0.00047608, 0.00070192, 0.0009943, 0.00102648, 0.00094759, 0.00148001, 0.00069226, 0.00999315 } };


    switch (model) {

    case 1: // BLOSUM62, but converted to empirical target aa frequencies
      params.single_dist.assign (char_freq.begin(), char_freq.end());
      for (int i = 0; i < 20; i++) {
	for (int j = 0; j < 20; j++) {
	  params.pair_dist[i][j] = BLOSUM62_pair[i][j] * (char_freq[i] * char_freq[j]) / (BLOSUM62_single[i] * BLOSUM62_single[j]);
	}
      }
      params.normalize();
      break;

    case 5: // BLOSUM62
      for (int i = 0; i < 20; i++) {
	params.single_dist[i] = BLOSUM62_single[i];
	for (int j = 0; j < 20; j++) {
	  params.pair_dist[i][j] = BLOSUM62_pair[i][j];
	}
      }
      break;

    default:
      THROWEXPR ("Model " << model << " does not exist.  Please choose a valid model." << endl);
    }

  }

  params.assert_normalized();

  // log seed params
  if (CTAGGING(-1,FSAEM)) {
    CL << "Seed emit parameters:" << endl;
    params.show_emission (CL);
  }

  params.assert_normalized();
  
}

/// Init pseudocounts, scaled versions of the passed seed distribution.
/*
 * @param pseudo pseodocounts object
 * @param seed seed distribution (scaled to get pseudocounts)
 * @param transition_scale scaling factor for transition pseudocounts
 * @param emission_scale scaling factor for emission pseudocounts
 *
 * Pseudocounts for a single pairwise alignment.
 */
void FSA::init_pseudocounts (Params& pseudo, const Params& seed, double transition_scale, double emission_scale) {

  if (CTAGGING(2,FSA))
    CL << "Initializing pseudocounts." << endl;

  // get seed distributions
  pseudo.copy_all (seed);

  // now scale to get counts
  pseudo.gap_open1 *= transition_scale;
  pseudo.gap_open2 *= transition_scale;
  pseudo.gap_extend1 *= transition_scale;
  pseudo.gap_extend2 *= transition_scale;
  for (int i = 0; i < (int) pseudo.pair_dist.size(); ++i) {
    pseudo.single_dist[i] *= emission_scale;
    for (int j = 0; j < (int) pseudo.pair_dist.size(); ++j)
      pseudo.pair_dist[i][j] *= emission_scale;
  }

}


/// Wrapper for train_params_engine<T>.
/*
 * @param params Params object to train
 * @param named_seqs sequence data
 * @param subset sequence pairs to consider
 * @param pseudocounts pseudocounts
 * @param learn_emit learn emit parameter
 * \return whether training completed
 *
 * Decides whether to learn gap parameters based on FSA::learn_gap.
 * Doesn't learn if the estimated memory usage is greater than max_ram.
 */
bool FSA::train_params (Params& params, const Named_seqs& named_seqs, const Pair_vector& subset,
			bool left_match, bool right_match, bool ragged_ends,
			const Params& pseudocounts, bool learn_emit) {

  // enforce max_ram cutoff
  for (Pair_vector::const_iterator pair = subset.begin(); pair != subset.end(); ++pair) {
    int i = (*pair).first;
    int j = (*pair).second;
    int needed = estimate_ram_needed (named_seqs[i].second.length(), named_seqs[j].second.length());
    if ((max_ram > 0) && (needed > max_ram)) {
      CTAG(8,FSAEM) << "Warning: Skipping inference step because estimated memory usage (" << needed << " MB) "
		    << "is greater than specified limit (" << max_ram << " MB)." << endl
		    << "Offending sequences are '" << named_seqs[i].first << "' and '" << named_seqs[j].first << "'." << endl;
      return false;
    }
  }

  // without banding
  if (bandwidth == 0) {
    if (is_rna && !is_indel2)
      return train_params_engine<NucleotideWithoutBanding> (params, named_seqs, subset,
							    left_match, right_match, ragged_ends,
							    learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else if (is_rna && is_indel2)
      return train_params_engine<NucleotideIndel2WithoutBanding> (params, named_seqs, subset,
								  left_match, right_match, ragged_ends,
								  learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else if (!is_rna && !is_indel2)
      return train_params_engine<AminoAcidWithoutBanding> (params, named_seqs, subset,
							   left_match, right_match, ragged_ends,
							   learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else if (!is_rna && is_indel2)
      return train_params_engine<AminoAcidIndel2WithoutBanding> (params, named_seqs, subset,
								 left_match, right_match, ragged_ends,
								 learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else
      THROWEXPR ("Unreachable code.");
  }
  // with banding
  else {
    if (is_rna && !is_indel2)
      return train_params_engine<NucleotideWithBanding> (params, named_seqs, subset,
							 left_match, right_match, ragged_ends,
							 learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else if (is_rna && is_indel2)
      return train_params_engine<NucleotideIndel2WithBanding> (params, named_seqs, subset,
							       left_match, right_match, ragged_ends,
							       learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else if (!is_rna && !is_indel2)
      return train_params_engine<AminoAcidWithBanding> (params, named_seqs, subset,
							left_match, right_match, ragged_ends,
							learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else if (!is_rna && is_indel2)
      return train_params_engine<AminoAcidIndel2WithBanding> (params, named_seqs, subset,
							      left_match, right_match, ragged_ends,
							      learn_gap, learn_emit, regularize, pseudocounts, em_max_iter, em_min_inc);
    else
      THROWEXPR ("Unreachable code.");
  }

}


/// Wrapper for get_alignment_dotplot_engine<T>.
Dotplot FSA::get_alignment_dotplot (Params& params, const Named_seq& xseq, const Named_seq& yseq,
				    bool left_match, bool right_match, bool ragged_ends) {

  // enforce max_ram cutoff
  int needed = estimate_ram_needed (xseq.second.length(), yseq.second.length());
  if ((max_ram > 0) && (needed > max_ram)) {
    CTAG(8,FSAEM) << "Warning: Skipping inference step because estimated memory usage (" << needed << " MB) "
		  << "is greater than specified limit (" << max_ram << " MB)." << endl
		  << "Offending sequences are '" << xseq.first << "' and '" << yseq.first << "'." << endl;
    return Dotplot (xseq.second.length(), yseq.second.length());
  }

  // without banding
  if (bandwidth == 0) {
    if (is_rna && !is_indel2)
      return get_alignment_dotplot_engine<NucleotideWithoutBanding> (params, xseq, yseq,
								     left_match, right_match, ragged_ends);
    else if (is_rna && is_indel2)
      return get_alignment_dotplot_engine<NucleotideIndel2WithoutBanding> (params, xseq, yseq,
									   left_match, right_match, ragged_ends);
    else if (!is_rna && !is_indel2)
      return get_alignment_dotplot_engine<AminoAcidWithoutBanding> (params, xseq, yseq,
								    left_match, right_match, ragged_ends);
    else if (!is_rna && is_indel2)
      return get_alignment_dotplot_engine<AminoAcidIndel2WithoutBanding> (params, xseq, yseq,
									  left_match, right_match, ragged_ends);
    else
      THROWEXPR ("Unreachable code.");
  }
  // with banding
  else {
    if (is_rna && !is_indel2)
      return get_alignment_dotplot_engine<NucleotideWithBanding> (params, xseq, yseq,
								  left_match, right_match, ragged_ends);
    else if (is_rna && is_indel2)
      return get_alignment_dotplot_engine<NucleotideIndel2WithBanding> (params, xseq, yseq,
									left_match, right_match, ragged_ends);
    else if (!is_rna && !is_indel2)
      return get_alignment_dotplot_engine<AminoAcidWithBanding> (params, xseq, yseq,
								 left_match, right_match, ragged_ends);
    else if (!is_rna && is_indel2)
      return get_alignment_dotplot_engine<AminoAcidIndel2WithBanding> (params, xseq, yseq,
								       left_match, right_match, ragged_ends);
    else
      THROWEXPR ("Unreachable code.");
  }

}


/// Wrapper for get_alignment_post_probs_engine<T>.
Post_probs FSA::get_alignment_post_probs (Params& params, const Named_seq& xseq, const Named_seq& yseq,
					  bool left_match, bool right_match, bool ragged_ends) {

  // enforce max_ram cutoff
  int needed = estimate_ram_needed (xseq.second.length(), yseq.second.length());
  if ((max_ram > 0) && (needed > max_ram)) {
    CTAG(8,FSAEM) << "Warning: Skipping inference step because estimated memory usage (" << needed << " MB) "
		  << "is greater than specified limit (" << max_ram << " MB)." << endl
		  << "Offending sequences are '" << xseq.first << "' and '" << yseq.first << "'." << endl;
    return Post_probs();
  }

  // without banding
  if (bandwidth == 0) {
    if (is_rna && !is_indel2)
      return get_alignment_post_probs_engine<NucleotideWithoutBanding> (params, xseq, yseq,
									left_match, right_match, ragged_ends);
    else if (is_rna && is_indel2)
      return get_alignment_post_probs_engine<NucleotideIndel2WithoutBanding> (params, xseq, yseq,
									      left_match, right_match, ragged_ends);  
    else if (!is_rna && !is_indel2)
      return get_alignment_post_probs_engine<AminoAcidWithoutBanding> (params, xseq, yseq,
								       left_match, right_match, ragged_ends);
    else if (!is_rna && is_indel2)
      return get_alignment_post_probs_engine<AminoAcidIndel2WithoutBanding> (params, xseq, yseq,
									     left_match, right_match, ragged_ends);
    else
      THROWEXPR ("Unreachable code.");
  }
  // with banding
  else {
    if (is_rna && !is_indel2)
      return get_alignment_post_probs_engine<NucleotideWithBanding> (params, xseq, yseq,
								     left_match, right_match, ragged_ends);
    else if (is_rna && is_indel2)
      return get_alignment_post_probs_engine<NucleotideIndel2WithBanding> (params, xseq, yseq,
									   left_match, right_match, ragged_ends);
    else if (!is_rna && !is_indel2)
      return get_alignment_post_probs_engine<AminoAcidWithBanding> (params, xseq, yseq,
								    left_match, right_match, ragged_ends);
    else if (!is_rna && is_indel2)
      return get_alignment_post_probs_engine<AminoAcidIndel2WithBanding> (params, xseq, yseq,
									  left_match, right_match, ragged_ends);
    else
      THROWEXPR ("Unreachable code.");
  }

}

/// Erdos-Renyi threshold probability.
/*
 * @param nodes number of nodes in graph
 *
 * Probability above which an Erdos-Renyi random graph will almost surely be connected.
 */
double FSA::erdos_renyi_p_cutoff (int nodes) {

  double epsilon = 0.1;
  return ((1 + epsilon) * log ((double) nodes) / (1.0 * nodes));

}


/// Show pairwise distance estimates.
/*
 * Reports a pairwise divergence of -1 if the calculation wasn't done 
 * or the substitution matrix wasn't positive definite.
 */
void FSA::show_divergences (ostream& o) {

  // first compute a matrix of divergences (-1 for no information)
  vector<vector<double> > distmat (num_seqs, vector<double> (num_seqs, -1));
  for (int cnt = 0; cnt < (int) alignment_seq_pairs.size(); ++cnt) {
    int i = alignment_seq_pairs[cnt].first;
    int j = alignment_seq_pairs[cnt].second;
    distmat[i][j] = alignment_params[cnt].branch_length (0);
    distmat[j][i] = alignment_params[cnt].branch_length (1);
  }

  // now display: first get width
  int width = 0;
  for (int i = 0; i < (int) named_seqs.size(); ++i)
    width = max (width, (int) named_seqs[i].first.length());
  width += 2;

  // state label row
  o.width (width); o << "";
  for (int i = 0; i < num_seqs; ++i) {
    o.width (width);
    o << named_seqs[i].first;
  }
  o << endl;
  // divergences
  for (int i = 0; i < num_seqs; ++i) {
    o.width (width);
    o << named_seqs[i].first;
    for (int j = 0; j < num_seqs; ++j) {
      o.width (width);
      if (i == j)
	o << 0.;
      else
	o << setprecision (PRECISION_DEFAULT) << distmat[i][j];
    }
    o << endl;
  }

}

/// Estimates the amount of RAM (in Mb) needed for DP.
/*
 * @param xlen length of first sequence X
 * @param ylen length of second second Y
 * \return Estimated lower-bound on size of DP matrix in megabytes.
 *
 * Size of state space is hard-coded in.
 */
int FSA::estimate_ram_needed (int xlen, int ylen) {
  
  int needed = (int) floor (((xlen + 1.0) / (1.0 * MEGABYTE)) * (ylen + 1) * (double) sizeof (bfloat));
  needed *= is_indel2 ? 5 : 3; // hardcode in size of Pair HMM state space (not counting state and end)
  needed *= 2;                 // factor of 2 for when we store both forward and backward DP matrices (for posterior decoding)

  return needed;
}


/// Choose sequence pairs to consider for inference and alignment.
void FSA::choose_seq_pairs() {

  // assemble sequence data
  for (int i = 0; i < num_seqs; ++i) {
    const Named_profile& np = *seq_db.index.profile[i];
    Biosequence nondegen_seq = alphabet.new_dsq2seq (np.dsq); // hacky way to remove degen chars: dsq already has degeneracies removed, so convert back to Biosequence
    nondegen_seq.to_upper(); // force upper-case for safety
    named_seqs.push_back (Named_seq (np.name, nondegen_seq));
  }

  // do Erdos-Renyi calculation; warn if we're below the threshold
  double p_cutoff = erdos_renyi_p_cutoff (num_seqs);
  CTAG(7,FSAEM) << "Erdos-Renyi cutoff p = " << p_cutoff << "." << endl;
  if (fraction_alignment_pairs < p_cutoff) {
    CL << "Warning: The input fraction of alignment pairs is less than the threshold for completeness in an Erdos-Renyi random graph; "
       << "you may get a poorly-connected alignment!" << endl;
  }
  
  // assemble randomized list of sequence pairs to process for building an alignment
  CTAG(8,FSA) << "Generating a randomized set of " << num_alignment_pairs << " of " << num_seq_pairs << " possible sequence pairs to build an alignment." << endl;

  // keep track of which seq pairs we've added
  vector<vector<bool> > added (num_seqs, vector<bool> (num_seqs, false));

  // first ensure a spanning tree
  int center = 0; // center of the star-topology spanning tree
  for (int i = 1; i < num_seqs; ++i) {
    alignment_seq_pairs.push_back (make_pair (center, i));
    added[center][i] = true;
  }

  CTAG(8,FSA) << "Sequence " << named_seqs[center].first << " is the center of the star-topology spanning tree." << endl;

  // then randomly add more until we hit num_alignment_pairs
  while ((int) alignment_seq_pairs.size() < num_alignment_pairs) {
    int i = (int) floor (Rnd::prob() * num_seqs);
    int j = (int) floor (Rnd::prob() * num_seqs);
    if (i > j)
      swap (i, j);
    if ((i < j) && !added[i][j]) {
      alignment_seq_pairs.push_back (make_pair (i, j));
      added[i][j] = true;
    }
  }
  assert (num_alignment_pairs == (int) alignment_seq_pairs.size());

  // if learn_emit_db, build a list of training_seq_pairs which is a subset of alignment_seq_pairs
  if (learn_emit_db) {

    CTAG(8,FSA) << "Generating a randomized set of " << num_training_pairs << " of " << num_seq_pairs << " possible sequence pairs to learn parameters." << endl;
  
    // keep track of which seq pairs we've added
    vector<bool> added (num_alignment_pairs, false);
    
    // first ensure a spanning tree
    for (int i = 0; i < num_seqs - 1; ++i) {
      training_seq_pairs.push_back (alignment_seq_pairs[i]);
      added[i] = true;
    }

    // then randomly add more
    while ((int) training_seq_pairs.size() != num_training_pairs) {
      int i = (int) floor (Rnd::prob() * num_alignment_pairs);
      if (!added[i]) {
	training_seq_pairs.push_back (alignment_seq_pairs[i]);
	added[i] = true;
      }
    }

    assert (num_training_pairs == (int) training_seq_pairs.size());
  }

}


/// Build multiple alignment.
void FSA::build_multiple_alignment() {

  bool left_match = false;  // do not require homology beyond sequence boundaries
  bool right_match = false;

  // initialize parameter seed
  Params params_seed;
  vector<Prob> char_freq_total (count_char_freq (named_seqs));
  params_seed.bandwidth = bandwidth;
  init_indel_params (params_seed);
  init_subst_params (params_seed, char_freq_total, model, time);

  // initialize pseudocounts (for regularization) according to the params_seed distribution
  Params pseudocounts;
  init_pseudocounts (pseudocounts, params_seed, regularization_transition_scale, regularization_emission_scale);

  // if requested, learn params_seed over a subset of alignment_seq_pairs (reduced by fraction_training_pairs)
  if (learn_emit_db)
    train_params (params_seed, named_seqs, training_seq_pairs,
		  left_match, right_match, ragged_ends,
		  pseudocounts, learn_emit_db);

  // initialize params for each alignment_seq_pair
  alignment_params.resize ((int) alignment_seq_pairs.size());
  for (int cnt = 0; cnt < (int) alignment_seq_pairs.size(); ++cnt)
    alignment_params[cnt].copy_all (params_seed);

  // store sparse matrices for AMA: store only sparse matrices for memory efficiency
  SafeVector<SafeVector<SparseMatrix*> > sparse_matrices (num_seqs, SafeVector<SparseMatrix*> (num_seqs, NULL));

  // now do all-pairs comparison
  CTAG(9,FSA) << "Collecting pairwise posterior probabilities." << endl;

  // loop through sequence database
  for (int cnt = 0; cnt < (int) alignment_seq_pairs.size(); ++cnt) {

    // initialize all the sequence data
    int i = alignment_seq_pairs[cnt].first;
    int j = alignment_seq_pairs[cnt].second;

    Named_seq xseq = named_seqs[i];
    Named_seq yseq = named_seqs[j];

    int xlen = (int) xseq.second.length();
    int ylen = (int) yseq.second.length();

    Named_seqs named_seq_pair;
    named_seq_pair.push_back (xseq);
    named_seq_pair.push_back (yseq);
    Pair_vector both; both.push_back (make_pair (0, 1));

    // train params and get alignment posteriors:
    // only train if there is enough sequence data
    if (learn_gap || learn_emit_bypair) {
      // 2 cases where we learn:
      // 1) learn emit and possibly gap:
      //     only learn emit if there's enough sequence data (which implies sufficient data for learning gap)
      // 2) learn only gap
      //     only learn gap if there's enough sequence data
      if (learn_emit_bypair && ((0.5 * (xlen + ylen)) > min_emit_training_data))
	train_params (alignment_params[cnt], named_seq_pair, both,
		      left_match, right_match, ragged_ends,
		      pseudocounts, learn_emit_bypair);
      else if (learn_gap && ((0.5 * (xlen + ylen)) > min_gap_training_data))
	train_params (alignment_params[cnt], named_seq_pair, both,
		      left_match, right_match, ragged_ends,
		      pseudocounts, false);
    }

    // perform inference
    // note that we don't need to enforce lexical ordering here (it's guaranteed by the get_alignment_post_probs())
    Post_probs post_probs (get_alignment_post_probs (alignment_params[cnt], xseq, yseq,
						     left_match, right_match, ragged_ends));

    // create sparse matrix
    sparse_matrices[i][j] = new SparseMatrix ((int) xseq.second.length(), (int) yseq.second.length(), post_probs);
    sparse_matrices[j][i] = sparse_matrices[i][j]->ComputeTranspose(); // pre-compute the transpose for speed

    // log progress through sequence pairs
    int percent_done = (int) floor ((100.0 * (cnt+1) / (int) alignment_seq_pairs.size()) + 0.5);
    if (CTAGGING(7,FSA))
      CTAG(7,FSA) << "Processed sequence pair '" << xseq.first << "' and '" << yseq.first << "'; "
		  << percent_done << "% (" << cnt+1 << "/" << (int) alignment_seq_pairs.size() << ") complete."
		  << endl;

  } // end loop over named_seqs

  // log
  CTAG(8,FSA) << "Processed a total of " << floor ((100.0 * (int) alignment_seq_pairs.size() / num_seq_pairs) + 0.5) << "% ("
	      << (int) alignment_seq_pairs.size() << "/" << num_seq_pairs << ") of all sequence pairs."
	      << endl;

  // write trained params and/or dotplots for all seq pairs if requested
  if (write_params || write_dotplots) {
    CTAG(8,FSA) << "Writing learned parameters and/or dotplots to disk." << endl;
    sstring filename;

    for (int cnt = 0; cnt < (int) alignment_seq_pairs.size(); ++cnt) {
      Named_seq xseq = named_seqs[alignment_seq_pairs[cnt].first];
      Named_seq yseq = named_seqs[alignment_seq_pairs[cnt].second];

      if (write_params) {
	// emission in human-readable format
	filename.clear();
	filename << "params.emission.learned"
		 << "." << xseq.first << "-" << yseq.first;
	alignment_params[cnt].write_emission (filename);

	// emission in .dat format
	filename.clear();
	filename << "params.emission.learned"
		 << "." << xseq.first << "-" << yseq.first
		 << ".dat";
	alignment_params[cnt].write_emission_dat (filename);

	// transition in human-readable format
	filename.clear();
	filename << "params.transition.learned"
		 << "." << xseq.first << "-" << yseq.first;
	alignment_params[cnt].write_transition (filename);
      }

      if (write_dotplots) {
	filename.clear();
	filename << "posterior.final."
		 << xseq.first << '-' << yseq.first;
	get_alignment_dotplot (alignment_params[cnt], xseq, yseq,
			       left_match, right_match, ragged_ends).write_dotplot (filename);
      }

    }
  }

  // write pairwise distance estimates
  if (write_divergences) {
    CTAG(8,FSA) << "Writing distance matrix to disk." << endl;
    sstring filename;

    filename << "divergences";
    ofstream file (filename.c_str());
    if (!file)
      THROWEXPR ("Couldn't create file with name '" << filename << "'.");
    show_divergences (file);
    file.close();
  }

  // now do sequence annealing
  Alignment_DAG dag (seq_db);
  dag.anneal (sparse_matrices,
	      true,                                   // use_tgf = true
	      gap_factor, enable_dynamic_weights, 0,  // edge_weight_threshold = 0
	      num_refinement_steps,
	      show_intermediates, output_for_gui, gui_prefix, !write_stockholm);
  dag.dfs_topological_sort();

  // we're done!
  Stockholm stock = dag.get_stockholm (sparse_matrices);
  if (write_stockholm)
    stock.write_Stockholm (cout);
  else
    stock.write_MFA (cout);

}

/// Build multiple alignment.
void FSA::build_anchored_multiple_alignment() {

  // get resolved anchors
  CTAG(9,FSA) << "Getting anchors for " << floor ((100.0 * (int) alignment_seq_pairs.size() / num_seq_pairs) + 0.5)
	      << "% (" << (int) alignment_seq_pairs.size() << "/" << num_seq_pairs << ") of all sequence pairs."
	      << endl;

  // get resolved anchors for the sequence pairs which we're going use for alignment
  Anchor_resolver anchor_resolver (seq_db, named_seqs, alignment_seq_pairs);
  vector<Anchors > resolved_anchors_list = anchor_resolver.get_resolved_anchors (anchor_minlen, anchor_max_join_length, use_translated,
										 num_refinement_steps,
										 output_for_gui, gui_prefix);

  // now align the subsequences between the anchors

  // initialize parameter seed
  Params params_seed;
  vector<Prob> char_freq_total (count_char_freq (named_seqs));
  params_seed.bandwidth = bandwidth;
  init_indel_params (params_seed);
  init_subst_params (params_seed, char_freq_total, model, time);

  // initialize pseudocounts (for regularization) according to the params_seed distribution
  Params pseudocounts;
  init_pseudocounts (pseudocounts, params_seed, regularization_transition_scale, regularization_emission_scale);

  // initialize params for each alignment_seq_pair
  alignment_params.resize ((int) alignment_seq_pairs.size());
  for (int cnt = 0; cnt < (int) alignment_seq_pairs.size(); ++cnt)
    alignment_params[cnt].copy_all (params_seed);

  // store sparse matrices for AMA: store only sparse matrices for memory efficiency
  SafeVector<SafeVector<SparseMatrix*> > sparse_matrices (num_seqs, SafeVector<SparseMatrix*> (num_seqs, NULL));

  // now do all-pairs comparison
  CTAG(9,FSA) << "Collecting pairwise posterior probabilities for each anchored subsequence pair." << endl;

  // loop through sequence database
  for (int cnt = 0; cnt < (int) alignment_seq_pairs.size(); ++cnt) {

    // initialize all the sequence data
    int i = alignment_seq_pairs[cnt].first;
    int j = alignment_seq_pairs[cnt].second;

    Named_seq xseq = named_seqs[i];
    Named_seq yseq = named_seqs[j];

    int xlen = (int) xseq.second.length();
    int ylen = (int) yseq.second.length();

    // hold posterior information for this sequence pair
    Post_probs post_probs;

    // loop through the anchors for this sequence pair:
    // look at the subsequence from the previous to the current anchor
    // This all relies on the list of anchors being properly sorted, but we guarantee this
    // during our anchor resolution.
    Anchors& anchors = resolved_anchors_list[cnt];
    int xprevright = 0; // x right coordinate of previous anchor (closed interval)
    int yprevright = 0;
    for (int a = 0; a <= (int) anchors.size(); ++a) { // we're going over the bound of Anchors anchors here
                                                      // in order to catch the last anchored subsequence pair

      // specify homology assumptions beyond (to left and right of) current subsequences
      // note that this gives appropriate settings for the case of no anchors as well
      bool left_match = true;          // for interior anchored pairs, homology is assumed to both left and right
      bool right_match = true;
      if (a == 0)                      // if first anchored pair, then no homology assumed to left
	left_match = false;
      if (a == (int) anchors.size())   // if last anchored pair, then no homology assumed to right
	right_match = false;
      
      // calculate the minimum required subsequence length
      // (left_match forces Start -> Match and right_match forces Match -> End)
      int minsublen = (int) left_match + (int) right_match;

      // get coordinates for current anchor, making sure to catch end case,
      // for which we have no right-anchoring information
      int xcurrleft, xcurrright;       // anchor is the closed interval [xcurrleft, xcurrright]
      int ycurrleft, ycurrright;
      if (a == (int) anchors.size()) { // if last anchored pair,
	xcurrleft = xlen;              // create a fake anchor which lies just beyond the sequence boundaries (0-based indexing)
	xcurrright = -1;               // (fake value)
	ycurrleft = ylen;
	ycurrright = -1;
      } else {
	xcurrleft = anchors[a].xcoords.first;
	xcurrright = anchors[a].xcoords.second;
	ycurrleft = anchors[a].ycoords.first;
	ycurrright = anchors[a].ycoords.second;
      }

      // assert that anchors are non-overlapping (at a pairwise level)
      if (a != 0) {
	assert (xprevright < xcurrleft);
	assert (yprevright < ycurrleft);
      }

      // create subsequences (xsubleft + xsublen) and (ysubleft + ysublen)
      Named_seq xsubseq, ysubseq;

      int xsubleft, ysubleft; // left coordinate of closed interval
      int xsublen, ysublen;   // length of closed interval

      // if first anchored pair, then make sure to get first character in subseq
      xsubleft = (xprevright == 0) ? xprevright : xprevright + 1;
      ysubleft = (yprevright == 0) ? yprevright : yprevright + 1;
      // cover case of abutting (adjacent) or overlapping anchors
      xsubleft = (xsubleft > xcurrleft) ? xcurrleft : xsubleft;
      ysubleft = (ysubleft > ycurrleft) ? ycurrleft : ysubleft;

      xsublen = xcurrleft - xsubleft; // we don't include the anchors themselves
      ysublen = ycurrleft - ysubleft; // the subseq [xsubleft + xsublen] is a closed interval (this is important to remember!)

      // subsequence names
      xsubseq.first << xseq.first << "_[" << xsubleft << "-" << xsubleft + xsublen - 1 << "]";
      ysubseq.first << yseq.first << "_[" << ysubleft << "-" << ysubleft + ysublen - 1 << "]";
      // subsequences themselves
      xsubseq.second = xseq.second.substr (xsubleft, xsublen);
      ysubseq.second = yseq.second.substr (ysubleft, ysublen);

      Named_seqs subseq_pair;
      subseq_pair.push_back (xsubseq);
      subseq_pair.push_back (ysubseq);
      Pair_vector both; both.push_back (make_pair (0, 1));

      // cover case of 0-length subseqs:
      //  when anchors begin or end at sequence boundaries,
      //  are adjacent or are overlapping.
      // store anchor indices and update posteriors,
      // then continue to next anchor
      if ((xsublen <= minsublen) || (ysublen <= minsublen)) {
	// update posteriors to record current anchor info if not a fake anchor
	if (a < (int) anchors.size()) {
	  for (int x = 0; x <= xcurrright - xcurrleft; ++x) // closed interval!
	    post_probs.push_back (Post_prob (xcurrleft + x, ycurrleft + x, anchors[a].score_to_prob())); // force high probability for anchor
	}
	// increment the anchor indices
	xprevright = xcurrright;
	yprevright = ycurrright;
	// log
	double anchors_done = 100.0 * (a+1) / ((int) anchors.size() + 1);
	if (CTAGGING(6,FSA))
	  CTAG(6,FSA) << "Processed anchored subsequence pair '" << xsubseq.first << "' and '" << ysubseq.first << "'; "
		      << floor (anchors_done + 0.5) << "% (" << a+1 << "/" << (int) anchors.size() + 1 << ") complete."
		      << endl;
	// skip inference step
	continue;
      }

      // re-initialize params for this anchored pair of subseqs
      alignment_params[cnt].copy_all (params_seed);

      // train params and get alignment posteriors
      // only train if there is enough sequence data
      if (learn_gap || learn_emit_bypair) {
	// 2 cases where we learn:
	// 1) learn emit and possibly gap:
	//     only learn emit if there's enough sequence data (which implies sufficient data for learning gap)
	// 2) learn only gap
	//     only learn gap if there's enough sequence data
	if (learn_emit_bypair && ((0.5 * (xsublen + ysublen)) > min_emit_training_data))
	  train_params (alignment_params[cnt], subseq_pair, both,
			left_match, right_match, ragged_ends,
			pseudocounts, learn_emit_bypair);
	else if (learn_gap && ((0.5 * (xsublen + ysublen)) > min_gap_training_data))
	  train_params (alignment_params[cnt], subseq_pair, both,
			left_match, right_match, ragged_ends,
			pseudocounts, false);
      }

      // perform inference
      Post_probs subseq_post_probs (get_alignment_post_probs (alignment_params[cnt], xsubseq, ysubseq,
							      left_match, right_match, ragged_ends));

      // store this subsequence information in the posterior maps for the entire sequence pair:
      // first store the posteriors calculated for these subsequences
      for (Post_probs::iterator iter = subseq_post_probs.begin(); iter != subseq_post_probs.end(); ++iter) {
	int subx = (*iter).x;    // coordinates within the subseqs
	int suby = (*iter).y;
	Prob p = (*iter).prob;
	int x = xsubleft + subx; // coordinates for the entire sequences
	int y = ysubleft + suby;
	assert (x < xlen);       // (0-based coordinates)
	assert (y < ylen);
	post_probs.push_back (Post_prob (x, y, p));
      }

      // then fix the current anchors
      //  (unless we're at the end case, for which we've created a fake anchor beyond the sequence boundaries)
      if (a < (int) anchors.size()) {
	for (int x = 0; x <= xcurrright - xcurrleft; ++x) // closed interval!
	  post_probs.push_back (Post_prob (xcurrleft + x, ycurrleft + x, anchors[a].score_to_prob())); // force high probability for anchor
      }

      // log progress through anchors
      int anchors_done = (int) floor ((100.0 * (a+1) / ((int) anchors.size() + 1)) + 0.5);
      if (CTAGGING(6,FSA))
	CTAG (6,FSA) << "Processed anchored subsequence pair '" << xsubseq.first << "' and '" << ysubseq.first << "'; "
		     << anchors_done << "% (" << a+1 << "/" << (int) anchors.size() + 1 << ") complete."
		     << endl;

      // increment the anchor indices
      xprevright = xcurrright;
      yprevright = ycurrright;
      
    }

    // Enforce lexical ordering of post_probs:
    // Unfortunately, storing anchor posteriors before subsequence posteriors isn't sufficient to preserve
    // lexical ordering; overlapping anchors will still cause problems.  We therefore force a sort
    // before constructing the SparseMatrix.  This costs O (n log n) time, but is unavoidable
    // unless we deal more cleverly with overlapping anchors.
    sort (post_probs.begin(), post_probs.end());

    // create sparse matrix for sequence pair
    sparse_matrices[i][j] = new SparseMatrix ((int) xseq.second.length(), (int) yseq.second.length(), post_probs);
    sparse_matrices[j][i] = sparse_matrices[i][j]->ComputeTranspose(); // pre-compute the transpose for speed

    // log progress through sequence pairs
    int percent_done = (int) floor ((100.0 * (cnt+1) / (int) alignment_seq_pairs.size()) + 0.5);
    if (CTAGGING(7,FSA))
      CTAG(7,FSA) << "Processed sequence pair '" << xseq.first << "' and '" << yseq.first << "'; "
		  << percent_done << "% (" << cnt+1 << "/" << (int) alignment_seq_pairs.size() << ") complete."
		  << endl;

  } // end loop over named_seqs

  // log
  CTAG(8,FSA) << "Processed a total of " << floor ((100.0 * (int) alignment_seq_pairs.size() / num_seq_pairs) + 0.5) << "% ("
	      << (int) alignment_seq_pairs.size() << "/" << num_seq_pairs << ") of all sequence pairs."
	      << endl;

  // now do sequence annealing
  Alignment_DAG dag (seq_db);
  dag.anneal (sparse_matrices,
	      true,                                   // use_tgf = true
	      gap_factor, enable_dynamic_weights, 0,  // edge_weight_threshold = 0
	      num_refinement_steps,
	      show_intermediates, output_for_gui, gui_prefix, !write_stockholm);
  dag.dfs_topological_sort();
  
  // we're done!
  Stockholm stock = dag.get_stockholm (sparse_matrices);
  if (write_stockholm)
    stock.write_Stockholm (cout);
  else
    stock.write_MFA (cout);

}

int FSA::run() {

  try
    {
      // It's important that we input the data /before/ parsing the command-line options.
      // This allows us to set preset values for DNA, RNA and proteins and then let
      // them be overriden by the command-line options.
      init_opts();
      input_data();
      set_up_defaults();
      parse_opts();
      choose_seq_pairs();
      if (anchored)
	build_anchored_multiple_alignment();
      else
	build_multiple_alignment();
    }
  catch (const Dart_exception& e)
    {
      CLOGERR << e.what();
      exit(1);
    }

  return 0;
}
