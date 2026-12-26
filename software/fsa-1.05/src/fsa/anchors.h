
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Robert Bradley.
 */

#ifndef ANCHORS_INCLUDED
#define ANCHORS_INCLUDED

#include <iostream>
#include <fstream>

#include "seq/biosequence.h"
#include "seq/stockholm.h"
#include "annealing/dotplot.h"
#include "annealing/SparseMatrix.h"
#include "annealing/alignment_DAG.h"

#define MEGABYTE 1048576

#define ANCHOR_NUC_MINLEN_DEFAULT 10
#define ANCHOR_AA_MINLEN_DEFAULT 5

/// Sequence name plus sequence.
typedef pair<sstring, Biosequence> Named_seq;
typedef vector<Named_seq > Named_seqs;

typedef vector<pair<int, int> > Pair_vector;

/// Comparator function object for duples of integers.
/*
 * Orders by first coordinate, then second coordinate.
 */
struct Duple_comparator {
  bool operator() (const pair<int, int> l, const pair<int, int> r) const {
    if (l.first == r.first)
      return (l.second < r.second);
    else
      return (l.first < r.first);
  }
};

/// Represent a single anchor.
/*
 * Assumes a 0-based coordinate system and a fully-closed interval.
 */
struct Anchor {

  pair<int, int> xcoords;  /// interval of the anchor in sequence X
  pair<int, int> ycoords;  /// interval of the anchor in sequence Y
  int x;                   /// center of the interval xcoords
  int y;                   /// center of the interval ycoords
  int length;              /// length of the (ungapped) matched sequence
  double score;            /// score of the anchor (higher is better)

  /// constructor
  Anchor (pair<int, int> xcoords, pair<int, int> ycoords);

  /// constructor
  Anchor (pair<int, int> xcoords, pair<int, int> ycoords, double score);

  /// Is it parallel to another anchor?
  inline bool is_parallel (const Anchor& a) const {
    return (xcoords.first - a.xcoords.first == ycoords.first - a.ycoords.first);
  }

  /// Output operator.
  friend ostream& operator<< (ostream& o, const Anchor& anchor)  {
    o << "[" << anchor.xcoords.first << ", " << anchor.xcoords.second << "] ~ [" << anchor.ycoords.first << ", " << anchor.ycoords.second << "]" << " => "
      << setprecision (PRECISION_DEFAULT) << anchor.score;
    return o;
  }

  /// Re-calculate x, y and length.
  void update();

  /// Map score to a high probability.
  /*
   * \return probability of anchor
   * \see FSA::build_anchored_multiple_alignment()
   *
   * Linear map from a score in the interval [0,1] to a 
   * high probability in [1 - 0.01, 1].
   * The point of this is: When performing anchor annealing, we want an actual
   * score/probability distribution on candidate anchors.
   * However, post-anchor annealing, the probability distribution over anchored
   * characters is a series of step functions, ie all the mass is concentrated
   * in single aligned pairs.  We therefore no longer want the 'score'
   * but rather a probability near 1, where the mapping preserves
   * the ordering of the scores.
   */
  inline double score_to_prob() const {
    return ((1.0 - DOUBLE_TINY) + DOUBLE_TINY * score);
  }

  /// Compute the p-value associated with two anchored subsequences.
  /*
   * @param xseq complete sequence X
   * @param yseq complete sequence Y
   * \return p-value of anchored subseqs under a null model
   *
   * Computed p-value is that associated with the null model,
   * so a lower p-value is more significant.
   */
  double p_value (const Biosequence& xseq, const Biosequence& yseq) const;

  /// Lexical order, preferring x coordinate, on the left-hand boundaries.
  /*
   * Sorted first by the left-hand x coordinate,
   * then the left-hand y coordinate.
   */
  bool operator<(const Anchor& r) const {
    return lexical_comparison_x (*this, r);
  }

  /// Equality.
  bool operator==(const Anchor& r) const {
    if ((xcoords.first == r.xcoords.first) && (xcoords.second == r.xcoords.second) && (ycoords.first == r.ycoords.first) && (ycoords.second == r.ycoords.second))
      return true;
    else
      return false;
  }

  /// Lexical order on x coordinate.
  static bool lexical_comparison_x (const Anchor& l, const Anchor& r) {
    if (l.xcoords.first == r.xcoords.first)
      return (l.xcoords.second < r.xcoords.second);
    else
      return (l.xcoords.first < r.xcoords.first);
  }

  /// Lexical order on y coordinate.
  static bool lexical_comparison_y (const Anchor& l, const Anchor& r) {
    if (l.ycoords.first == r.ycoords.first)
      return (l.ycoords.second < r.ycoords.second);
    else
      return (l.ycoords.first < r.ycoords.first);
  }

  /// Lexical order, preferring x, then y, on the left-hand boundaries.
  static bool lexical_comparison_x_y (const Anchor& l, const Anchor& r) {
    if (l.xcoords.first == r.xcoords.first)
      return (l.ycoords.first < r.ycoords.first);
    else
      return (l.xcoords.first < r.xcoords.first);
  }

  /// Lexical order, preferring y coordinate, then x, on the left-hand boundaries.
  static bool lexical_comparison_y_x (const Anchor& l, const Anchor& r) {
    if (l.ycoords.first == r.ycoords.first)
      return (l.xcoords.first < r.xcoords.first);
    else
      return (l.ycoords.first < r.ycoords.first);
  }

  /// Lexical order, preferring x, then y, on the centroids.
  static bool lexical_comparison_x_y_centroid (const Anchor& l, const Anchor& r) {
    if (l.x == r.x)
      return (l.y < r.y);
    else
      return (l.x < r.x);
  }

};


/// A vector of anchors.
struct Anchors : vector<Anchor> {

 public:

  /// constructor
  Anchors () : xlen (-1), ylen (-1) { }
  
  /// constructor
  /*
   * @param xseq sequence X
   * @param yseq sequence Y
   */
  Anchors (const Biosequence& xseq, const Biosequence& yseq) : 
  xseq (xseq), yseq (yseq), xlen ((int) xseq.length()), ylen ((int) yseq.length()) { }

  /// show
  void show (ostream& o) const;

  /// Output for GUI.
  /*
   * @param xidx index of sequence X
   * @param yidx index of sequence Y
   *
   * Format is 
   * (0 ~ 1) == [1,6] ~ [3,8] => 0.9
   * meaning that sequences 0 and 1 have an anchor which
   * spans [1,6] in sequence 0 (X) and [3,8] in sequence 1 (Y)
   * and has a score of 0.9.
   */
  void write_gui_output (ostream& o, int xidx, int yidx) const;

  /// Convert these anchors to a Post_probs format.
  /*
   * Enforces lexical ordering, preferring x coordinate, on centroids of anchors.
   * For subsequent conversion to a SparseMatrix object.
   * Recommended function; memory-efficient.
   */
  const Post_probs convert_to_post_probs() const;

  /// Creates a map from anchored coordinates x and y specified by an anchor to the anchor index in (*this).
  /*
   * A set of anchors is nondegenerate if two anchored coordinates x and y in the intervals xcoords and ycoords
   * of anchors uniquely specify the containing anchor.
   * \return false if the set of anchors is degenerate (more than one spanning anchor in (*this)).
   */
  bool create_spanning_map();

  /// Returns the anchor index if an anchor which anchors coordinates x and y exists; returns -1 otherwise.
  /*
   * @param x coordinate anchored in first sequence X
   * @param y coordinate anchored in second sequence Y
   */
  int exists_spanning_anchor (int x, int y) const;

  /// Returns the anchor which anchors coordinates x and y.
  /*
   * @param x coordinate anchored in first sequence X
   * @param y coordinate anchored in second sequence Y
   * \return anchor which anchors coordinates x and y
   *
   * Assumes that exists_spanning_anchor (x, y) has been used
   * to check that such an anchor does exist.
   * Calls exists_spanning_anchor (x, y).
   */
  const Anchor get_spanning_anchor (int x, int y);

  /// Resolve parallel degenerate, overlapping and adjacent anchors.
  /*
   * @param max_join_distance maximum separation between parallel anchors to concatenate
   * \return true if non-degenerate spanning map created successfully.
   *
   * Drop degenerate anchors which are entirely spanned by a larger parallel anchor.
   * Merge overlapping parallel anchors.
   * Concatenate nearby (semi-adjacent) parallel anchors which are separated by <= max_join_distance (ungapped).
   */
  bool resolve_parallel (int max_join_distance = 0);

  /// Remove overlaps between anchors.
  /*
   * @param minlen minimum anchor length
   *
   * Resolve overlapping anchors favor of the highest-scoring one.
   * Internally enforces lexical ordering of anchors.
   * This is absolutely crucial for efficient DP on unanchored regions.
   */
  void remove_overlaps (int minlen = ANCHOR_NUC_MINLEN_DEFAULT);

  /// Update score of an anchor and map to [0,1].
  /*
   * @param idx index of the anchor in (*this)
   * \see impose_normalized_probability_distribution()
   *
   * Updates the score of the anchor (*this)[idx]. Scores are computed as (1 - p_value) of the anchor.
   * They therefore fall in the interval [0,1] and can be interpreted as probabilities, 
   * but do NOT generally form a probability distribution over anchored positions.
   * The scores for a particular sequence position aren't required to be normalized to sum to <= 1.
   */
  void update_score (int idx);

  /// Convert scores to a normalized probability distribution.
  /*
   * Calls update_score() on all anchors.
   * Guarantees that the distribution over anchor centroids is normalized, ie
   *   sum_j P (x_i ~ y_j) <= 1 for every i
   *   sum_i P (x_i ~ y_j) <= 1 for every j
   * where x_i and y_j are centroids of anchored intervals.
   * This normalization is accomplished as follows:
   * If we have candidate anchors A ~ A1 and A ~ A2,
   *   X .....A.......
   *   Y ..A1.....A2..
   * then P (A ~ A1) and P (A ~ A2) as reported by update_score()
   * become P (A ~ A1) / 2 and P (A ~ A2) / 2.
   * Because they each can be individually interpreted as probabilities (<= 1),
   * this guarantees a normalized distribution.
   * Note that this has the effect of heuristically penalizing (reducing the 
   * p-values of) non-unique anchors as shown in the example above.
   */
  void impose_normalized_probability_distribution();

 private:

  Biosequence xseq; /// first sequence X
  Biosequence yseq; /// second sequence Y

  int xlen; /// length of first sequence X
  int ylen; /// length of second sequence Y

  /// Map from the anchored coordinates x and y specified by an anchor to the anchor index in (*this).
  /*
   * If coordinates x and y are anchored by an anchor A, then we
   * say that anchor A "spans" x and y.
   */
  map<pair<int, int>, int, Duple_comparator> spanning_map;

};


/// Toy anchoring.
/*
 * Use with toy file anchors_cabbage.fasta.
 */
struct Cabbage_adapter {

public:

  /// constructor
  Cabbage_adapter (const Named_seq& xseq, const Named_seq& yseq) : xseq (xseq), yseq (yseq) { }

  /// Gets a set of anchors.
  Anchors get_candidate_anchors() const;

private:

  /// Named sequences.
  const Named_seq& xseq;
  const Named_seq& yseq;

};


/// Anchoring with MUMmer.
/*
 * Called as 'mummer -mum'.
 */
struct Mummer_adapter {

public:

  /// find anchors in protein space
  /*
   * This should only be called if the sequences are nucleotide sequence!
   * Otherwise results will be meaningless.
   */
  const bool use_translated;

  /// constructor
  /*
   * @param xseq Named_seq X
   * @param yseq Named_seq Y
   */
  Mummer_adapter (const Named_seq& xseq, const Named_seq& yseq, bool use_translated = false)
  : xseq (xseq), yseq (yseq), use_translated (use_translated) { }

  /// Gets a set of anchors.
  /*
   * @param minlen minimum length of an exact match
   *
   * Wrapper function for call_mummer();
   * needed to handle case of using translated anchors.
   * Anchors may be degenerate, overlapping, etc.
   * Does NOT call create_spanning_map() before returning list of anchors.
   */
  Anchors get_candidate_anchors (int minlen = ANCHOR_NUC_MINLEN_DEFAULT) const;

private:

  /// Actually calls MUMmer and parses output.
  /*
   * @param xseq sequence X to run on
   * @param yseq sequence Y to run on
   * \return Anchors found by MUMmer
   *
   * Forks a MUMmer process and reads from STDOUT via a pipe.
   * Note that the parameters xseq and yseq are NOT necessarily the same
   * as the member variables xseq and yseq.
   */
  Anchors call_mummer (const Biosequence& xseq, const Biosequence& yseq, int minlen = ANCHOR_NUC_MINLEN_DEFAULT) const;

  const Named_seq& xseq; /// Named_seq X
  const Named_seq& yseq; /// Named_seq Y

};


/// Adapter class to perform anchor annealing.
struct Anchor_resolver {

public:

  /// constructor
  /*
   * @param seq_db sequence data
   * @param named_seqs ordered sequence data
   * @param seq_pairs sequence pairs in named_seqs to consider
   */
  Anchor_resolver (const FASTA_sequence_database& seq_db, const Named_seqs& named_seqs, const Pair_vector& seq_pairs)
  : seq_db (seq_db), named_seqs (named_seqs), seq_pairs (seq_pairs), num_seqs ((int) named_seqs.size()) { }

  /// Perform anchor annealing to get a set of consistent anchors.
  /*
   * @param minlen minimum length of anchor
   * @param max_join_distance maximum separation between parallel anchors to concatenate
   * @param use_translated find anchors in protein space
   * @param num_refinement_steps number of iterative refinement steps
   * @param output_for_gui output anchoring information for MAD GUI
   * @param gui_prefix prefix for GUI output filename
   * \return set of resolved anchors
   * \see Anchors::impose_normalized_probability_distribution()
   *
   * Each entry in vector<Anchors > corresponds to a set of pairwise anchors;
   * all anchors in the corresponding complete "multiple anchoring" are consistent.
   * Anchor annealing is performed on the "reduced" sequences obtained by
   * storing only the positions corresponding to the centroids of candidate anchors
   * (this dramatically speeds up depth-first search on the sequences).
   * While the same algorithm is used, anchor annealing is qualitatively different
   * from sequence annealing.  The reason is this: Sequence annealing is designed
   * for the case where we have information P (x ~ y) that characters are aligned.
   * In anchor annealing, in contrast, we have p-values of anchors occuring
   * under a null model rather than an actual probability distribution over
   * anchored positions.  We therefore want to greedily call anchors with the smallest
   * p-values and ignore "gap" information entirely (which isn't well-defined
   * for anchors).  We can do exactly this by using the maxstep weighting scheme 
   * with a gap factor of 0 (yes, it's a bit of a hack).
   * Note that we always call Anchors::impose_normalized_probability_distribution
   * before performing anchor annealing in order to heuristically reduce
   * the p-values associated with non-unique anchors.
   */
  const vector<Anchors > get_resolved_anchors (int minlen = ANCHOR_NUC_MINLEN_DEFAULT, int max_join_distance = 0, bool use_translated = false,
					       int num_refinement_steps = 0,
					       bool output_for_gui = false, sstring gui_prefix = "") const;

private:

  /// Hold all input sequence data.
  const FASTA_sequence_database& seq_db;

  /// Hold all input sequence data.
  const Named_seqs& named_seqs;

  /// Hold sequence pairs to find pairwise anchors for.
  const Pair_vector& seq_pairs;

  /// Number of sequences.
  int num_seqs;

};


#endif /* ANCHORS_INCLUDED */

