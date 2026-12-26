
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Ariel Schwartz and Robert Bradley.
 *  Sudeep Juvekar wrote the iterative refinement code do_lateral_refinement().
 */



// to do:

// - try converting dfs_f and dfs_b to a true postorder dfs
//    in order to return R_{forward,backward} in topological order
//    => avoid two sorts in reorder() ?

// - experiment with not using dynamic edge weights (seems to increase SPS but decrease PPV)



/* Notes */

// I have empirically observed that using the sort algorithm on a vector<Column*>
//  is *much* faster than using list<Column*>::sort.  I have no idea why,
//  but it means that R_forward and R_backward had better be vectors!

// If I decide that I want to keep track of ppv as well as ama (expected accuracy),
//  then add a member to Column and have update_weight_{tgf,maxstep} return a pair<p_match,p_gap>
//  so that I can update those on the fly.


#ifndef ALIGNMENT_DAG_INCLUDED
#define ALIGNMENT_DAG_INCLUDED

#define ACCURACY_ANNOT "Accuracy"
#define GUI_FILENAME_DAG_SUFFIX ".gui"
#define GUI_FILENAME_PROB_SUFFIX ".probs"
#define INVALID_EDGE -1e10 // to do: this could be fragile; replace with negative return value and test for that?

#include <stack>
#include <list>
#include <map>
#include <queue>
#include <iostream>
#include <algorithm>

#include "seq/biosequence.h"
#include "seq/stockholm.h"
#include "annealing/SparseMatrix.h"

// Note:
// All indexing of sequence data is 0-based here,
// but SparseMatrix uses 1-based indexing.

/// (sequence, position) duple
typedef pair<int, int> Seq_pos;

/// Map of sequences to positions.
// I have experimented with using __gnu_cxx::hash_map instead,
// but observed better performance in practice with a standard map.
typedef map<int, int> Seq_pos_map;

/// Column of the alignment.
/*
 * These are the nodes of the DAG.
 */
class Column {
  
  int index;                  /// the position of the column in the alignment (0-based)
  int orig_index;             /// the original index (when DAG first initialized)
  Seq_pos_map seq_pos_map;    /// map of (seq_id,pos) pairs in the column
  Column* merged_into;        /// the Column which this column has merged into
  bool marked;                /// indicates if the column has been visited by the dfs 
  bool dead;                  /// mark a column as dead (dropped from the DAG)

 /// (unnormalized) expected accuracy of matches for this column
 /*
  * The match accuracy is defined as sum over (n choose 2) pairs of aligned characters of
  *   P(char1 ~ char2) - P(char1 ~ -) - P(char2 ~ -)
  * It can therefore take a maximum value of (n choose 2) * 2,
  * where the factor of 2 arises because we're counting # chars, not just # pairs (cf update_weight_tgf()).
  * Note that this value can become negative if the gap factor is < 1!
  */
  double accuracy;

 public:

  /// Constructor.
  /*
   * @param index the initial index of the column
   */
  Column (int index) : index (index), orig_index (index), merged_into (this), marked (false), dead (false), accuracy (0) {
  }

  /// Constructor.    
  /*
   * @param index the initial index of the column
   */
  Column (int index, double accuracy) : index (index), orig_index (index), merged_into (this), marked (false), dead (false), accuracy (accuracy) {
  }

  /// Compares two columns based on their current indices.
  bool operator< (Column const &r) const {
    return (index < r.index);
  }

  /// Compares two columns based on their current indices.
  bool operator== (Column const &r) const {
    return (index == r.index);
  }

  /// Has the column has been marked as visited?
  inline bool is_marked() const {
    return marked;
  }

  /// Mark the column as visited.
  inline void mark() {
    marked = true;
  }

  /// Unmark the column as visited.
  inline void unmark() {
    marked = false;
  }

  /// Is the column dead?
  inline bool is_dead() const {
    return dead;
  }

  /// Mark the column as dead.
  /*
   * Columns are marked as dead when they have been merged into another column
   * (ie, the node which they represent is no longer present in the DAG).
   */
  inline void set_dead() {
    dead = true;
  }

  /// Returns the current index of the column.
  /*
   * The index of the column is its position in the total order specified by the alignment.
   * 0-based.
   */
  inline int get_index() const {
    return index;
  }

  /// Set the index.
  inline void set_index (int idx) {
    index = idx;
  }

  /// Returns the original index of the column.
  inline int get_orig_index() const {
    return orig_index;
  }

  /// Get the Column* which this column has been merged into.
  inline Column* get_merged_into() const {
    return merged_into;
  }

  /// Set the Column* which this column has been merged into.
  inline void set_merged_into (Column* col) {
    merged_into = col;
  }

  /// Get the sequence positions represented by this column.
  inline const Seq_pos_map& get_seq_pos_map() const {
    return seq_pos_map;
  }

  /// Add a sequence position.
  inline void add_seq_pos (const Seq_pos& seq_pos) {
    seq_pos_map.insert (seq_pos);
  }

  /// Remove the entry for a particular sequence.
  inline void erase_seq_pos (int seq) {
    if (seq_pos_map.erase (seq) != 1)
      THROWEXPR ("Invalid attempt to erase a (sequence, position) pair.");
  }

  /// Get the expected accuracy of the column.
  inline double get_accuracy() const {
    return accuracy;
  }

  /// Set the expected accuracy.
  inline void set_accuracy (double acc) {
    accuracy = acc;
  }

  /// Get the denominator for calculating the normalized expected accuracy (AMA) of the column.
  /*
   * Normalization is by the sum-of-pairs number of characters in the column
   * (but only if we have posterior information available for a pair).
   */
  int get_accuracy_denominator (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, const int num_seqs) const;

  /// Output operator.
  friend ostream& operator<< (ostream& o, const Column& col) {
    o << "column " << col.index << ": ";
    const Seq_pos_map seqs = col.seq_pos_map;
    Seq_pos_map::const_iterator iter = seqs.begin();
    o << "(" << iter->first << ", " << iter->second << ")";
    for (++iter; iter != seqs.end(); ++iter)
      o << " ~ (" << iter->first << ", " << iter->second << ")";
    return o;
  }

  /// Get the expected sum-of-pairs score of this column.
  /*
   * @param gap_factor gap factor
   * @see change_in_expected_score()
   *
   * Calculates the value of the objective function
   * (AMA modified by the gap factor) for this column.
   */
  double expected_score (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, double gap_factor, int num_seqs) const;

  /// Get the change in expected sum-of-pairs score from aligning a character here.
  /*
   * @param seq_pos a character (sequence, position) which isn't aligned in this column
   * @param gap_factor gap factor
   *
   * Given a character (sequence and position seq_pos) which is not aligned in this column,
   * returns the /change/ in expected score (AMA modified by gap factor) associated with 
   * aligning the character as part of this column.
   * Returns INVALID_EDGE if the character is already aligned here.
   */
  double change_in_expected_score (Seq_pos seq_pos, const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, double gap_factor, int num_seqs) const;

};


/// Edge between two columns.
/*
 * Store information about a candidate edge (between columns,
 * ie nodes of the DAG) calculate edge weights.
 */
class Edge {

 public:
  Column* source;  /// source column (outgoing edge)
  Column* dest;    /// destination column (incoming edge)
  double weight;    /// column weight

  /// Constructor.
  /*
   * @param source source column
   * @param dest dest column
   * @param weight weight of the edge
   */
  Edge (Column* source, Column* dest, double weight) : source (source), dest (dest), weight (weight) { }

  /// If requested, updates weight based on tgf.
  /*
   * @param update_weight update weight of the edge
   * \return change in expected sum-of-pairs score (AMA modified by gap factor) from adding the edge.
   */
  double update_weight_tgf (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, bool update_weight = true);

  /// If requested, updates weight based on maxstep.
  /*
   * @param update_weight update weight of the edge
   * \return change in expected sum-of-pairs score (AMA modified by gap factor) from adding the edge.
   */
  double update_weight_maxstep (const SafeVector<SafeVector<SparseMatrix *> >& sparse_matrices, double gap_factor, bool update_weight = true);

  /// Compare two edges based on their weights.
  bool operator< (Edge const e2) const {
    return weight < e2.weight;
  }

  /// Output operator.
  friend ostream& operator<<(ostream& o,const Edge& edge) {
    o << *edge.source << " -> " << *edge.dest << "; weight = " << edge.weight;
    return o;
  }

  /// Output for GUI.
  /*
   * @param delta change in expected accuracy resulting from adding this edge
   *
   * Only for use after calling add_edge();
   * assumes that source and dest of this edge have been reset with get_merged_into().
   */
  inline void write_gui_output (ostream& o, double delta) {
    assert (source->get_merged_into() == source);
    assert (dest->get_merged_into() == source);
    o << source->get_orig_index() << " -> " << dest->get_orig_index() << " => " << delta << endl;
  }

};


/// Function object for defining a binary comparison operator for column pointers.
/*
 * Comparison is based on the corresponding columns' indices.
 * @see Column::operator<().
 */
class greater_index : binary_function<Column*, Column*, bool> {
 public:
  bool operator() (Column* x, Column* y) const { return (*y  < *x); }
};

/// Function object for defining a binary comparison operator for column pointers.
/*
 * Comparison is based on the corresponding columns' indices.
 * @see Column::operator<().
 */
class smaller_index : binary_function<Column*, Column*, bool> {
 public:
  bool operator() (Column* x, Column* y) const { return (*x  < *y); }
};

/// Function object for defining a binary comparison operator for column pointers.
/*
 * Comparison is based on the corresponding edges' weights.
 */
class smaller_weight : binary_function<Edge*, Edge*, bool> {
 public:
  bool operator() (Edge* x, Edge* y) { return (x->weight < y->weight); }
};




typedef vector<Column*> Seq_pos_col_map;

/// Store a multiple alignment as a DAG and perform sequence annealing.
/*
 * Imposes a total order on the DAG at all times with 
 * an explicit vector representation of the columns.
 */
class Alignment_DAG {

  vector<Column*> columns;                       /// the current columns of the alignment
  const FASTA_sequence_database& seq_db;         /// sequence data
  int num_seqs;                                  /// number of sequences in the alignment
  int num_columns;                               /// number of columns in the alignment
  vector<Seq_pos_col_map > seq_pos_col_maps;     /// mapping from sequence positions pair<seq, pos> to the containing Column*

  double expected_accuracy;                       /// expected accuracy of the alignment

 private:

 public:
  
  /// Constructor.
  /*
   * Initialize alignment DAG to the null alignment.
   * Initializes to the "maximal chain decomposition" null alignment,
   * which imposes the total order corresponding to a chain decomposition
   * where the number of chains is maximized.
   * This also corresponds to maximizing the possible number of gap-opens.
   */
  Alignment_DAG (FASTA_sequence_database& seq_db);

  /// Constructor.
  /*
   * Initialize alignment DAG to the passed Stockholm alignment.
   */
  Alignment_DAG (FASTA_sequence_database& seq_db, Stockholm& stock);

  /// Destructor.
  ~Alignment_DAG();

 public:

  /// Get the columns of the alignment.
  const vector<Column*>& get_columns() const {
    return (*this).columns;
  }

  /// Depth-first search for toplogical sorting a la Tarjan.
  /*
   * Computes the Dilworth chain decomposition for the graph.
   * Uses a non-recursive (external stack-based) implementation of a postorder traversal of the graph.
   * Pretty tricky.
   */
  void dfs_topological_sort();

  /// Perform sequence annealing.
  /*
   * @param gap_factor gap factor
   * @param enable_dynamic_weights re-weight edges after merges 
   * @param use_tgf use tgf instead of maxstep weighting
   * @param edge_weight_threshold the threshold for accepting edges
   * @param show_intermediates write intermediates alignments after adding each edge
   * @param write_mfa write MFA instead of Stockholm
   */
  void anneal (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices,
	       bool use_tgf,
	       double gap_factor, bool enable_dynamic_weights, double edge_weight_threshold,
	       int num_refinement_steps,
	       bool show_intermediates, bool output_for_gui, sstring gui_prefix, bool write_mfa);

  /// Display the DAG in human-readable format.
  /*
   * Show the current total order.
   * If aligned_only, then only show columns with aligned characters.
   */
  void show (ostream& o, bool aligned_only = false);

  /// Get the Stockholm object corresponding to the current alignment.
  /*
   * @param dilworth_resort impose a total order corresponding to a minimal chain decompostion of the DAG
   *
   * Mark up with unnormalized column accuracy scores.
   */
  Stockholm get_stockholm() const;

  /// Get the Stockholm object corresponding to the current alignment.
  /*
   * @param dilworth_resort impose a total order corresponding to a minimal chain decompostion of the DAG
   *
   * Mark up with normalized column accuracy scores.
   */
  Stockholm get_stockholm (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices) const;


 private:

  /// Get the Column* specified by seq_pos.
  inline Column* get_seq_pos_col (const Seq_pos seq_pos) {
    assert ((seq_pos.first >= 0) && (seq_pos.first < (int) seq_pos_col_maps.size()));
    assert ((seq_pos.second >= 0) && (seq_pos.second < (int) seq_pos_col_maps[seq_pos.first].size()));
    assert (seq_pos_col_maps[seq_pos.first][seq_pos.second] != 0);

    return seq_pos_col_maps[seq_pos.first][seq_pos.second];
  }

  /// Set the Column* specified by seq_pos.
  inline void set_seq_pos_col (const Seq_pos seq_pos, Column* col) {
    assert ((seq_pos.first >= 0) && (seq_pos.first < (int) seq_pos_col_maps.size()));
    assert ((seq_pos.second >= 0) && (seq_pos.second < (int) seq_pos_col_maps[seq_pos.first].size()));

    seq_pos_col_maps[seq_pos.first][seq_pos.second] = col;
  }

  /// Output for GUI.
  /*
   * @param show_edges show edges of the DAG
   *
   * Should only be called before annealing begins.
   */
  void write_gui_output (ostream& o, bool show_edges = false);

  /// Forward depth-first search of the Pearce-Kelly algorithm.
  /*
   * @param l_bound lower bound of the DFS
   * @param u_bound upper bound of the DFS
   * @param R_forward visited nodes
   *
   * Search forwards, ie in the direction from l_bound to upper bound.
   * Look for cycles in the graph, ie a path l_bound ~> u_bound.
   * Store visited nodes (columns) in R_forward.
   * Non-recursive (external stack-based) implementation of DFS.
   * Note that the traversal is neither preorder nor postorder, but rather something arbitrary
   * (because the columns reached by the iteration over sequence positions
   * won't be sorted w.r.t. the total order of the DAG).
   */
  bool dfs_f (Column* l_bound, Column* u_bound, vector<Column*>& R_forward);

  /// Backward depth-first search of the Pearce-Kelly algorithm.
  /*
   * @param l_bound lower bound of the (backward) DFS
   * @param u_bound upper bound of the (backward) DFS
   * @param R_backward visited nodes
   *
   * Searches backwards, ie in the direction from u_bound to u_bound.
   * Store visited nodes (columns) in R_backward.
   * Non-recursive (external stack-based) implementation of DFS.
   * Note that the traversal is neither preorder nor postorder, but rather something arbitrary
   * (because the columns reached by the iteration over sequence positions
   * won't be sorted w.r.t. the total order of the DAG).
   */
  void dfs_b (Column* u_bound, Column* l_bound, vector<Column*>& R_backward);

  /// Reorder procedure of the Pearce-Kelly algorithm.
  /*
   * @param R_forward nodes reached by a forward DFS
   * @param R_backward nodes reached by a backward DFS
   */
  void reorder (vector<Column*>& R_forward, vector<Column*>& R_backward);

  /// Unmark all columns in the vector.
  /*
   * @param cols columns to unmark
   */
  void unmark (vector<Column*>& cols);

  /// Merge the source and dest columns of the edge into the source column.
  /*
   * @param edge edge to merge
   * @param delta change in expected accuracy resulting from adding the edge
   */
  void merge (Edge* edge, double delta);

  /// Add a new edge to the alignment DAG.
  /*
   * @param edge edge to add
   * @param delta change in expected accuracy resulting from adding the edge
   */
  int add_edge (Edge* edge, double delta);

  // (sequence position to shift, (original column, new column))
  typedef pair<Seq_pos, pair<int, int> > Shift;

  /// Perform one iteration of lateral refinement.
  /*
   * Iterate through all columns of the alignment, re-aligning characters 
   * according to the per-column change in expected AMA.
   */
  void do_lateral_refinement (const SafeVector<SafeVector<SparseMatrix *> >& sparse_matrices, double gap_factor);

  /// Get the overall and per-column expected AMA (formatted as a string for #=GC annotation).
  /*
   * Not normalized.
   */
  pair<double, sstring> get_accuracy_annotation() const;

  /// Get the overall and per-column normalized expected AMA (formatted as a string for #=GC annotation).
  /*
   * The sparse matrices are necessary for calculating the denominator for normalization.
   */
  pair<double, sstring> get_accuracy_annotation_normalized (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices) const;

  /// Get the expected sum-of-pairs score of the alignment.
  /*
   * Calculates the value of the objective function (AMA modified by the gap factor)
   * over all columns.
   */
  double expected_score (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, double gap_factor) const;

  /// Output operator.
  friend ostream& operator<< (ostream& o,const Alignment_DAG& dag) {
    for (vector<Column*>::const_iterator iter = dag.columns.begin(); iter != dag.columns.end(); ++iter)
      o << **iter << endl;
    return o;
  }

};

#endif /* ALIGNMENT_DAG_INCLUDED */
