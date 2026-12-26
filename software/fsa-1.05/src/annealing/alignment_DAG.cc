
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Ariel Schwartz and Robert Bradley.
 *  Sudeep Juvekar wrote the iterative refinement code do_lateral_refinement().
 */

#include "annealing/SparseMatrix.h"
#include "annealing/alignment_DAG.h"

int Column::get_accuracy_denominator (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, const int num_seqs) const {

  int ama_denom = 0;    // denominator of expected AMA calcuation: number of (sum-of-pairs) characters
  for (Seq_pos_map::const_iterator seq_pos = seq_pos_map.begin(); seq_pos != seq_pos_map.end(); seq_pos++) {
    int i = seq_pos->first;
    
    for (int j = 0; j < num_seqs; j++) {

      if (i == j)
	continue;

      // skip if we have no posterior information
      if ((sparse_matrices[i][j] == 0) && (sparse_matrices[j][i] == 0))
	continue;

      // if seq j isn't present in this column, then increment as for p_gap
      if (seq_pos_map.find (j) == seq_pos_map.end())
	ama_denom += 1;

      // if it is, then increment as for p_match
      else if (i < j)
	ama_denom += 2;

    }
  }

  return ama_denom;
}

double Column::expected_score (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, double gap_factor, int num_seqs) const {

  double p_match = 0;
  double p_gap = 0;
  for (Seq_pos_map::const_iterator seq_pos = seq_pos_map.begin(); seq_pos != seq_pos_map.end(); seq_pos++) {
    int i = seq_pos->first;
    int ii = seq_pos->second;
    
    for (int j = 0; j < num_seqs; j++) {

      if (i == j)
	continue;

      SparseMatrix* ijMatrix = sparse_matrices[i][j];
      // do we have the (i,j) posterior probability matrix available?
      // if not, go to the next matrix
      bool computed_transpose = false;
      if (ijMatrix == 0) {
	// see if transpose is available
	if (sparse_matrices[j][i] != 0) {
	  ijMatrix = sparse_matrices[j][i]->ComputeTranspose();
	  computed_transpose = true;
	}
	else
	  continue;
      }

      // if seq j isn't present in this column, then increment p_gap accordingly
      if (seq_pos_map.find (j) == seq_pos_map.end())
	p_gap += ijMatrix->GetGapPosterior (0, ii + 1);
      // if it is, then increment p_match
      else if (i < j) {
	int jj = (seq_pos_map.find (j))->second;
	p_match += ijMatrix->GetValue (ii + 1, jj + 1);
      }

      // clean up
      if (computed_transpose)
	delete ijMatrix;

    }
  }

  return (2 * p_match + gap_factor * p_gap);
}

double Column::change_in_expected_score (Seq_pos seq_pos, const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, double gap_factor, int num_seqs) const {

  // sequence and position of the character to be aligned    
  int i = seq_pos.first;
  int ii = seq_pos.second;

  double p_match = 0;
  double p_gap = 0;
  for (int j = 0; j < num_seqs; j++) {
      
    // make sure that sequence i doesn't already have a character in this column
    if (i == j) {
      if (seq_pos_map.find (j) == seq_pos_map.end())
	continue;
      else
	return INVALID_EDGE;
    }
      
    // if not, then calculate the change in expected AMA associated with aligning it to this column
    SparseMatrix* ijMatrix = sparse_matrices[i][j];
    // do we have the (i,j) posterior probability matrix available?
    // if not, go to the next matrix
    bool computed_transpose = false;
    if (ijMatrix == 0) {
      // see if transpose is available
      if (sparse_matrices[j][i] != 0) {
	ijMatrix = sparse_matrices[j][i]->ComputeTranspose();
	computed_transpose = true;
      }
      else
	continue;
    }

    // 2 cases for sequence j:
    // if gapped, then increment p_gap
    if (seq_pos_map.find (j) == seq_pos_map.end())
      p_gap += ijMatrix->GetGapPosterior (0, ii + 1);
    // if aligned, then increment p_match and decrement p_gap
    else {
      int jj = (seq_pos_map.find (j))->second;
      p_match += ijMatrix->GetValue (ii + 1, jj + 1);
      p_gap -= ijMatrix->GetGapPosterior (1, jj + 1);
    }

    // clean up
    if (computed_transpose)
      delete ijMatrix;

  }

  return (2 * p_match + gap_factor * p_gap);
}

double Edge::update_weight_tgf (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, bool update_weight /* = true */) {

  double p_match = 0;
  double p_gap = 0;
  while (source->get_merged_into() != source) // find current source column
    source = source->get_merged_into();
  while (dest->get_merged_into() != dest)     // find current dest column
    dest = dest->get_merged_into();
  // for all pairs of positions (i, ii) ~ (j, jj) in each column which will be aligned after the merge
  const Seq_pos_map& source_seq_pos_map = source->get_seq_pos_map();
  const Seq_pos_map& dest_seq_pos_map = dest->get_seq_pos_map();
  for (Seq_pos_map::const_iterator source_seq_pos = source_seq_pos_map.begin(); source_seq_pos != source_seq_pos_map.end(); ++source_seq_pos) { // loop over seqs i,j and associated seq positions ii,jj in columns joined by edge
    int i = source_seq_pos->first;     // sequence i
    int ii = source_seq_pos->second;   // position ii
    for (Seq_pos_map::const_iterator dest_seq_pos = dest_seq_pos_map.begin(); dest_seq_pos != dest_seq_pos_map.end(); ++dest_seq_pos) {
      int j = dest_seq_pos->first;   // sequence j
      if (i == j) // Cannot match two columns with the same sequence
	return INVALID_EDGE;
      int jj = dest_seq_pos->second; // position jj
      SparseMatrix* ijMatrix = sparse_matrices[i][j];
      // do we have the (i,j) posterior probability matrix available?
      // if not, go to the next matrix
      bool computed_transpose = false;
      if (ijMatrix == 0) {
	// see if transpose is available
	if (sparse_matrices[j][i] != 0) {
	  ijMatrix = sparse_matrices[j][i]->ComputeTranspose();
	  computed_transpose = true;
	}
	else
	  continue;
      }
      p_match += ijMatrix->GetValue (ii + 1, jj + 1);
      p_gap += ijMatrix->GetGapPosterior (0, ii + 1); // so p_gap gets incremented as:
      p_gap += ijMatrix->GetGapPosterior (1, jj + 1); // for each (seq,position) pair (i,ii) and (j,jj), 
      //  add P(position ii in seq i is gapped) and P(position jj in seq j is gapped)

      // Here's a long-winded explanation of p_match and p_gap:
      // Consider merging column 1 with n non-gap characters and column 2 with m non-gap characters.
      // P_match should have (n + m choose 2) terms, 
      // one for each pair of aligned characters in the newly-created column.  
      // P_gap should have 2 * (n + m choose 2) terms, 
      // two for each pair of aligned characters in the newly-created column.
      // Because P_gap is actually incremented at each merging operation rather than being calculated anew, 
      // the incremental increase in P_gap after a merge operation has (n * m + m * n) = (2 * n * m terms).

      // clean up
      if (computed_transpose)
	delete ijMatrix;
    }
  }

  // log if updating
  if (update_weight) {
    if (CTAGGING(3,ANNEALING_VERBOSE)) {
      CL << "Previous weight = " << weight
	 << " (p_match = " << p_match << "; p_gap = " << p_gap << "); ";
    }

    // update weight of edge:
    // calculated like eq (4) in the AMAP paper,
    // but gap factor scaled s.t. value of 1 (instead of 1/2) gives AMA
    weight = 2 * p_match / p_gap;

    if (CTAGGING(3,ANNEALING_VERBOSE)) {
      CL << "New weight = " << weight << "." << endl;
    }
  }

  // return the change in expected AMA after merging these columns
  return (2 * p_match - p_gap);
}

double Edge::update_weight_maxstep (const SafeVector<SafeVector<SparseMatrix *> > &sparse_matrices, double gap_factor, bool update_weight /* = true */) {

  double p_match = 0;
  double p_gap = 0;
  while (source->get_merged_into() != source) // find current source column
    source = source->get_merged_into();
  while (dest->get_merged_into() != dest)     // find current target column
    dest = dest->get_merged_into();
  const Seq_pos_map& source_seq_pos_map = source->get_seq_pos_map();
  const Seq_pos_map& dest_seq_pos_map = dest->get_seq_pos_map();
  for (Seq_pos_map::const_iterator source_seq_pos = source_seq_pos_map.begin(); source_seq_pos != source_seq_pos_map.end(); ++source_seq_pos) {
    int i = source_seq_pos->first;
    int ii = source_seq_pos->second;
    for (Seq_pos_map::const_iterator dest_seq_pos = dest_seq_pos_map.begin(); dest_seq_pos != dest_seq_pos_map.end(); ++dest_seq_pos) {
      int j = dest_seq_pos->first;
      if (i == j)    // Cannot match two columns with the same sequence
	return INVALID_EDGE;
      int jj = dest_seq_pos->second;
      SparseMatrix* ijMatrix = sparse_matrices[i][j];
      // do we have the (i,j) posterior probability matrix available?
      // if not, go to the next matrix
      bool computed_transpose = false;
      if (ijMatrix == 0) {
	// see if transpose is available
	if (sparse_matrices[j][i] != 0) {
	  ijMatrix = sparse_matrices[j][i]->ComputeTranspose();
	  computed_transpose = true;
	}
	else
	  continue;
      }
      p_match += ijMatrix->GetValue (ii + 1, jj + 1);
      p_gap += ijMatrix->GetGapPosterior (0, ii + 1);
      p_gap += ijMatrix->GetGapPosterior (1, jj + 1);

      // clean up
      if (computed_transpose)
	delete ijMatrix;
    }
  }

  // log
  if (update_weight) {
    if (CTAGGING(3,ANNEALING_VERBOSE)) {
      CL << "Previous weight = " << weight
	 << " (p_match = " << p_match << "; p_gap = " << p_gap << "); ";
    }

    // update weight of edge
    weight = (2 * p_match - gap_factor * p_gap) / (source_seq_pos_map.size() * dest_seq_pos_map.size());

    // log
    if (CTAGGING(3,ANNEALING_VERBOSE)) {
      CL << "New weight = " << weight << "." << endl;
    }
  }

  // return the change in expected AMA after merging these columns
  return (2 * p_match - p_gap);
}

Alignment_DAG::Alignment_DAG (FASTA_sequence_database& seq_db)
  : seq_db (seq_db),
    num_seqs ((int) seq_db.size()), num_columns (0),
    seq_pos_col_maps (num_seqs),
    expected_accuracy (0) {

  // get maximum sequence length
  int maxlen = 0;
  for (int seq = 0; seq < (int) seq_db.size(); ++seq) {
    const Named_profile& np = seq_db.get_seq (seq);
    maxlen = max (maxlen, np.size());
  }

  // initialize seq_pos_col_maps for sequences
  // use 0-based indexing
  for (int seq = 0; seq < num_seqs; ++seq)
    seq_pos_col_maps[seq].resize (seq_db.get_seq (seq).size(), NULL);

  // store sequence data
  num_columns = 0;
  for (int pos = 0; pos < maxlen; ++pos) {  // position within the sequences
    for (int seq = 0; seq < num_seqs; ++seq) {

      // are we done with this sequence?
      const Named_profile& np = seq_db.get_seq (seq);
      if (pos >= np.size())
	continue;

      // store character
      columns.push_back (new Column (num_columns++));  // 0-based indexing for Column::index
      Seq_pos seq_pos (seq, pos);
      (*(--columns.end()))->add_seq_pos (seq_pos);
      set_seq_pos_col (seq_pos, *(--columns.end()));
    }
  }

}


Alignment_DAG::Alignment_DAG (FASTA_sequence_database& seq_db, Stockholm& stock)
  : seq_db (seq_db),
    num_seqs ((int) seq_db.size()), num_columns (stock.columns()),
    seq_pos_col_maps (num_seqs),
    expected_accuracy (0) {

  // initialize seq_pos_col_maps for sequences
  // use 0-based indexing
  for (int seq = 0; seq < num_seqs; ++seq)
    seq_pos_col_maps[seq].resize (seq_db.get_seq (seq).size(), NULL);

  // create columns
  for (int c = 0; c < num_columns; ++c)
    columns.push_back (new Column (c));  // 0-based indexing for Column::index

  // store sequence data
  for (int seq = 0, pos = 0; seq < num_seqs; ++seq) { // pos is position within current sequence

    // iterate over columns, storing (seq, pos) information as we go
    for (vector<Column*>::iterator col = columns.begin(); col != columns.end(); ++col) {
	
      // if seq has a character in column col
      if (stock.path.row (seq)[(*col)->get_index()]) {
	Seq_pos seq_pos (seq, pos++);
	(*col)->add_seq_pos (seq_pos);
	set_seq_pos_col (seq_pos, *col);
      }

      // else seq must be gapped in column col, so store nothing

    }

  }

  // look for ACCURACY_ANNOT annotation line; store if present
  sstring annot = stock.get_gc_annot (ACCURACY_ANNOT);
  if (annot != "") {
    for (int c = 0; c < stock.columns(); ++c) {
      char ch = annot[c];
      int acc = atoi (&ch);
      if ((acc < 0) && (acc > 9))
	THROWEXPR ("Invalid Accuracy annotation line: " << annot);
      (*this).columns[c]->set_accuracy ((double) acc);
    }
  }

}

Alignment_DAG::~Alignment_DAG() {
  // columns
  for (vector<Column*>::iterator col = columns.begin(); col != columns.end(); ++col)
    (*col)->set_merged_into (NULL);
  for (vector<Column*>::iterator col = columns.begin(); col != columns.end(); ++col) {
    Column* colPtr = *col;
    *col = NULL;
    delete colPtr;
  }
  columns.clear();
}

void Alignment_DAG::dfs_topological_sort() {

  // unmark all nodes
  unmark (columns);

  // initialize stack of nodes by pushing on columns holding the first characters of all sequences
  stack<Column*> nodes;
  vector<bool> on_stack ((int) columns.size(), false);
  vector<int> finishing_times ((int) columns.size(), -1);
  vector<Column*> starting_cols;
  for (int s = 0; s < num_seqs; ++s) {
    Column* node = get_seq_pos_col (Seq_pos (s, 0)); // remember 0-based indexing
    assert (!node->is_dead());
    if (!on_stack[node->get_index()]) {
      starting_cols.push_back (node);
      on_stack[node->get_index()] = true;
    }
  }
  // now sort these starting columns (MUST preserve the partial order!)
  sort (starting_cols.begin(), starting_cols.end(), smaller_index());
  for (vector<Column*>::iterator col = starting_cols.begin(); col != starting_cols.end(); ++col)
    nodes.push (*col);

  // perform a postorder traversal to get finishing times for columns
  int time = 0;
  while (!nodes.empty()) {

    // get next node on stack
    Column* node = nodes.top();
    nodes.pop();
    assert (!node->is_dead());

    // if the node which we've just popped is marked, then we're finished with it
    if (node->is_marked()) {
      finishing_times[node->get_index()] = time++;
      continue;
    }

    // else mark the node and push it on the stack
    node->mark();
    nodes.push (node);

    // continue DFS: explore node's neighbors
    vector<Column*> neighbors;
    for (Seq_pos_map::const_iterator seq_pos_iter = node->get_seq_pos_map().begin(); seq_pos_iter != node->get_seq_pos_map().end(); ++seq_pos_iter) {

      // get the next position in this sequence
      const Seq_pos next_seq_pos = Seq_pos (seq_pos_iter->first, seq_pos_iter->second + 1);

      // have we reached the end of this sequence?
      if (next_seq_pos.second >= seq_db.get_seq (next_seq_pos.first).size())
	continue;

      // if not, then continue DFS on neighbors
      Column* w = get_seq_pos_col (next_seq_pos);

      // store the neighbors (if they're not already on the stack)
      if (!on_stack[w->get_index()]) {
	neighbors.push_back (w);
	on_stack[w->get_index()] = true;
      }

    }

    // now a *critical* step: use the current total order
    // to impose the correct partial order on the neighboring nodes
    // (otherwise we won't be doing a postorder traversal => things will break mysteriously)
    sort (neighbors.begin(), neighbors.end(), smaller_index()); // not doing this will MESS EVERYTHING UP!!

    // then store
    for (vector<Column*>::iterator iter = neighbors.begin(); iter != neighbors.end(); ++iter)
      nodes.push (*iter);

  } // end DFS loop

    // construct list of live columns for sorting
  vector<Column*> columns_tmp;
  for (vector<Column*>::iterator iter = columns.begin(); iter != columns.end(); ++iter) {
    if (!(*iter)->is_dead()) {
      columns_tmp.push_back (*iter);
      assert (finishing_times[(*iter)->get_index()] >= 0);        // assert node finished in postorder traversal
      (*iter)->set_index (finishing_times[(*iter)->get_index()]); // store finishing times as indices
    }
  }
  assert (num_columns == (int) columns_tmp.size());
    
  // now (reverse) sort according to finishing times;
  sort (columns_tmp.begin(), columns_tmp.end(), greater_index());

  // store and make indices sane as we go
  columns.clear();
  for (int idx = 0; idx < (int) columns_tmp.size(); ++idx) {
    columns.push_back (columns_tmp[idx]);
    columns[idx]->set_index (idx);
  }

}

Stockholm Alignment_DAG::get_stockholm() const {

  // store alignment as matrix of booleans
  vector<vector<bool> > align_matrix (num_seqs, vector<bool> (num_columns, false));
  for (vector<Column*>::const_iterator col = columns.begin(); col != columns.end(); ++col) {

    // skip dead columns
    if ((*col)->is_dead())
      continue;

    const Seq_pos_map seq_pos_map = (*col)->get_seq_pos_map();
    for (int seq = 0; seq < num_seqs; seq++) {
      if (seq_pos_map.find (seq) != seq_pos_map.end())
	align_matrix[seq][(*col)->get_index()] = true;
    }

  }

  // now add the sequence data
  Stockholm stock;
  for (int seq = 0; seq < num_seqs; ++seq) {
    stock.add_row (align_matrix[seq], seq_db.get_seq (seq).name, (Named_profile*) &seq_db.get_seq (seq)); // hacky cast away const
    stock.update_row_index();
  }

  // get per-column accuracy annotation
  pair<double, sstring> accuracy_pair = get_accuracy_annotation();
  sstring acc;
  acc << accuracy_pair.first;
  stock.add_gf_annot (ACCURACY_ANNOT, acc);
  stock.set_gc_annot (ACCURACY_ANNOT, accuracy_pair.second);

  stock.assert_flush();

  return stock;
}

Stockholm Alignment_DAG::get_stockholm (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices) const {
    
  // get the base alignment
  Stockholm stock = get_stockholm();

  // clear out the unnormalized accuracy annotations and 
  // store the properly normalized ones
  stock.clear_gf_annot();
  pair<double, sstring> accuracy_pair = get_accuracy_annotation_normalized (sparse_matrices);
  sstring acc;
  acc << accuracy_pair.first;
  stock.add_gf_annot (ACCURACY_ANNOT, acc);
  stock.set_gc_annot (ACCURACY_ANNOT, accuracy_pair.second);

  stock.assert_flush();

  return stock;
}

void Alignment_DAG::anneal (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices,
			    bool use_tgf,
			    double gap_factor, bool enable_dynamic_weights, double edge_weight_threshold,
			    int num_refinement_steps,
			    bool show_intermediates, bool output_for_gui, sstring gui_prefix, bool write_mfa) {
  
  // log
  CTAG(6,ANNEALING DAG ANNEALING_VERBOSE) << "Creating candidate edge list." << endl;

  // initialize column accuracy scores; add the alignment accuracy
  for (vector<Column*>::iterator iter = columns.begin(); iter != columns.end(); ++iter) {
    (*iter)->set_accuracy ((*iter)->expected_score (sparse_matrices, 1., num_seqs)); // use gap factor = 1 to get expected AMA
    expected_accuracy += (*iter)->get_accuracy();
  }

  // pre-count the number of sequence pairs which we have SparseMatrix entries for
  // as well as the maximum possible number of edges
  int seq_pairs = 0;
  int num_max_edges = 0;
  for (int i = 0; i < num_seqs; ++i)
    for (int j = i + 1; j < num_seqs; ++j) {
      if ((sparse_matrices[i][j] != 0) || (sparse_matrices[j][i] != 0)) {
	++seq_pairs;
	num_max_edges += min (seq_db.get_seq (i).size(), seq_db.get_seq (j).size());
      }
    }

  // gui output
  sstring gui_filename;
  gui_filename << gui_prefix << GUI_FILENAME_DAG_SUFFIX;
  ofstream gui_file;
  // show initial DAG
  if (output_for_gui) {
    gui_file.open (gui_filename.c_str());
    if (!gui_file.is_open())
      THROWEXPR ("Couldn't create file with name '" << gui_filename << "'.");
    (*this).write_gui_output (gui_file);
    gui_file << "; Merges (added edges)" << endl;
    gui_file << "; Format is:" << endl;
    gui_file << ";   source_column -> dest_column => accuracy_change" << endl;
    gui_file << "; (new accuracy is source_column_accuracy + dest_column_accuracy + accuracy_change)" << endl;
    gui_file << "; (note that all accuracies are unnormalized)" << endl;
    gui_file << endl;
  }

  // gui output: post prob matrices
  if (output_for_gui) {
    sstring prob_filename;
    prob_filename << gui_prefix << GUI_FILENAME_PROB_SUFFIX;
    ofstream prob_file;
    prob_file.open (prob_filename.c_str());
    if (!prob_file.is_open())
      THROWEXPR ("Couldn't create file with name '" << prob_filename << "'.");
    for (int i = 0; i < num_seqs; ++i)
      for (int j = i + 1; j < num_seqs; ++j) {
	if (sparse_matrices[i][j] != 0)
	  sparse_matrices[i][j]->write_gui_output (prob_file, i, j);
	else if (sparse_matrices[j][i] != 0)
	  sparse_matrices[j][i]->write_gui_output (prob_file, j, i);
      }
    prob_file.close();
    CTAG(9,ANNEALING ANNEALING_VERBOSE) << "Created GUI output file '" << prob_filename << "'." << endl;
  }



  // create priority queue of candidate edges
  priority_queue<Edge*, vector<Edge*>, smaller_weight> edges;
  // loop through upper-triangle of sequences:
  //  calculate weights (maxstep or tgf) for each potential edge;
  //  store edges whose weights meet edge_weight_threshold and
  //  have a weight >= the gap_factor (if using tgf)
  CTAG(8,ANNEALING DAG ANNEALING_VERBOSEs) << "Assembling list of candidate edges." << endl;
  int seq_pairs_processed = 0;
  for (int i = 0; i < num_seqs; ++i) {

    int xlen = seq_db.get_seq (i).size();

    for (int j = i + 1; j < num_seqs; ++j) {

      SparseMatrix* ijMatrix = sparse_matrices[i][j];
      // do we have the (i,j) posterior probability matrix available?
      // if not, go to the next matrix
      bool computed_transpose = false;
      if (ijMatrix == 0) {
	// see if transpose is available
	if (sparse_matrices[j][i] != 0) {
	  ijMatrix = sparse_matrices[j][i]->ComputeTranspose();
	  computed_transpose = true;
	}
	else
	  continue;
      }

      // for all entries in the SparseMatrix, calculate the corresponding weight
      // and store the edge
      for (int ii = 0; ii < xlen; ii++) { // note 0-based indexing for sequences
	double p_gap_ii = ijMatrix->GetGapPosterior (0, ii + 1);
	for (SafeVector<PIF>::iterator rowPtr = ijMatrix->GetRowPtr (ii + 1),
	       rowEnd = rowPtr + ijMatrix->GetRowSize (ii + 1); rowPtr != rowEnd; rowPtr++) {
	  int jj = rowPtr->first - 1; // convert from SparseMatrix's 1-based coords to the 0-based coords which we use here
	  double p_match = rowPtr->second;
	  if (!p_match)
	    continue;
	  double p_gap = p_gap_ii + ijMatrix->GetGapPosterior (1, jj + 1);
	  double weight = use_tgf ? (2 * p_match / p_gap) : (2 * p_match - gap_factor * p_gap);

	  // if the edge already scores too low to ever be accepted, then skip it
	  if ((weight < edge_weight_threshold) || (use_tgf && weight < gap_factor)) {
	    if (CTAGGING(-1,ANNEALING_VERBOSE)) {
	      CL << "Skipped low-weight edge in initialization." << endl;
	    }
	    continue;
	  }

	  // else create and store it
	  Edge* edge = new Edge (get_seq_pos_col (Seq_pos (i, ii)), get_seq_pos_col (Seq_pos (j, jj)), weight);
	  edges.push (edge);
	  if (CTAGGING(-1,ANNEALING_VERBOSE)) {
	    CL << "Stored candidate edge: " << *edge << "." << endl;
	    CL << "  p_match = " << p_match << "; p_gap = " << p_gap << endl;
	  }
	}
      }

      // clean up
      if (computed_transpose)
	delete ijMatrix;

      // log progress
      ++seq_pairs_processed;
      int percent_done = (int) floor ((100.0 * seq_pairs_processed / seq_pairs) + 0.5);
      if (CTAGGING(7,ANNEALING DAG ANNEALING_VERBOSE) && (seq_pairs_processed % 100 == 0)) {
	CTAG(7,ANNEALING DAG ANNEALING_VERBOSE) << "Stored candidate edges from " << seq_pairs_processed << "/" << seq_pairs << " sequence pairs (" << percent_done << "% done)." << endl;
      }

    }
  }

  // anneal:
  // loop through the priority queue of edges,
  // gredily adding edges based on their (updated) weights
  CTAG(8,ANNEALING DAG ANNEALING_VERBOSE) << "Annealing by adding edges to the DAG." << endl;
  int edges_annealed = 0; // for logging progress
  int num_orig_edges = (int) edges.size();
  int sequential_skips = 0; // number of sequential edges skipped because they created a cycle
  while (!edges.empty()) {

    // get candidate edge
    Edge* edge = edges.top();
    edges.pop();

    // calculate the change in expected AMA from adding the edge
    // recalculate edge weight if using dynamic edge weights
    double delta = use_tgf ? (edge->update_weight_tgf) (sparse_matrices, enable_dynamic_weights) : (edge->update_weight_maxstep) (sparse_matrices, gap_factor, enable_dynamic_weights);

    // if edge is now invalid, go on to the next
    if (delta == INVALID_EDGE) {
      delete edge;
      continue;
    }

    // if priority queue sorting is wrong, then push and go to the next
    if (edge->weight < edges.top()->weight) {
      edges.push (edge);
      if (CTAGGING(3,ANNEALING_VERBOSE)) {
	CL << "Wrong edge order on priority queue:" << endl << *edge << endl;
      }
      continue;
    }

    // if best edge has weight < edge_weight_threshold or has
    // a weight < gap_factor (if using tgf), then we're done with sequence annealing
    if ((edge->weight < edge_weight_threshold) || (use_tgf && edge->weight < gap_factor)) {
      while (!edges.empty()) {
	edge = edges.top();
	edges.pop();
	delete edge;
      }
      break;
    }

    // attempt to add edge with the Pearce-Kelly algorithm
    if (CTAGGING(3,ANNEALING DAG ANNEALING_VERBOSE)) {
      CL << "Adding edge: " << *edge;
    }
    int result = add_edge (edge, delta);

    // if failed to add edge
    // if failed to add edge
    if (result) {
      // increment counter
      ++sequential_skips;
      if (CTAGGING(3,ANNEALING_VERBOSE)) {
	// log
	CL << "Failed to add edge with error code: " << result << endl;
      }
    }
    // if successfully added edge,
    // then write intermediate alignment if requested
    else {
      // log
      if (CTAGGING(4,ANNEALING DAG ANNEALING_VERBOSE)) {
	CL << "Edge added successfully (expected accuracy increase = " << delta << ")." << endl;
      }
      if (CTAGGING(-1,DAG)) {
	CL << "DAG after annealing " << edges_annealed << "/" << num_orig_edges << " candidate edges." << endl;
	(*this).show (CL, true);
      }

      expected_accuracy += delta;

      ++edges_annealed;     // increment counter
      sequential_skips = 0; // reset counter


      // write gui output if requested
      if (output_for_gui) {
	edge->write_gui_output (gui_file, delta);
      }

      // write intermediates if requested
      if (show_intermediates && !output_for_gui) {
	Stockholm stock = (*this).get_stockholm (false);  //no Dilworth resorting for intermediates
	sstring comment;
	comment << edge->weight;
	stock.add_gf_annot ("Edge_weight", comment);
	comment.clear();
	comment << delta;
	stock.add_gf_annot ("Accuracy_change", comment);
	
	if (write_mfa)
	  stock.write_MFA (cout);
	else
	  stock.write_Stockholm (cout);
      }

    }

    // check if we've skipped more than 10 * (maximum possible number of remaining edges to anneal) edges;
    // if so, then stop annealing
    if (sequential_skips >= 10 * (num_max_edges - edges_annealed)) {
      CTAG(7,ANNEALING ANNEALING_VERBOSE) << "Skipped more than 10 * (maximum possible number of remaining edges to anneal) sequential edges; breaking." << endl;
      while (!edges.empty()) {
	edge = edges.top();
	edges.pop();
	delete edge;
      }
      break;
    }

    // log progress
    if (CTAGGING(7,ANNEALING ANNEALING_VERBOSE) && (((edges_annealed % 10000) == 0) || (((num_orig_edges - (int) edges.size()) % 10000) == 0))) {
      int percent_done = (int) floor ((100.0 * edges_annealed / num_orig_edges) + 0.5);
      int percent_remaining = (int) floor ((100.0 * (int) edges.size() / num_orig_edges) + 0.5);
      CTAG(7,ANNEALING ANNEALING_VERBOSE) << "Annealed " << edges_annealed << "/" << num_orig_edges << " (" << percent_done << "%) candidate edges;"
					  << " " << edges.size() << "/" << num_orig_edges << " (" << percent_remaining << "%) remaining candidate edges to process." << endl;
    }

    // clean up
    delete edge;
  }

  // we're done with annealing!
  CTAG(8,ANNEALING DAG ANNEALING_VERBOSE) << "Finished adding edges to the DAG." << endl;

  // perform iterative refinement if requested
  // use "lateral shift"
  if (num_refinement_steps > 0) {

    CTAG(8,ANNEALING REFINEMENT) << "Beginning iterative refinement." << endl;

    // do hill-climbing refinement
    double curr_score = expected_score (sparse_matrices, gap_factor);
    int step = 0;
    for (step = 0; step < num_refinement_steps; ++step) {

      // refine
      do_lateral_refinement (sparse_matrices, gap_factor);

      // log
      if (CTAGGING(7,ANNEALING REFINEMENT) && ((step % 5) == 0)) {
	CTAG(7,ANNEALING REFINEMENT) << "Completed " << step + 1 << " iterative refinement steps." << endl;
      }
	
      // did we improve?
      // if not, then stop iterative refinement
      double score = expected_score (sparse_matrices, gap_factor);
      if (score > curr_score)
	curr_score = score;
      else {
	if (score + DOUBLE_TINY < curr_score) // warn if score has decreased (shouldn't be able to!)
	  CTAG(7,ANNEALING REFINEMENT) << "Warning: Expected score dropped from " << curr_score << " to " << score << " during iterative refinement!" << endl;
	break;
      }

    }

    // log (if didn't just do so)
    if (CTAGGING(7,ANNEALING REFINEMENT) && ((step % 5) != 0)) {
      CTAG(7,ANNEALING REFINEMENT) << "Finished iterative refinement (" << step + 1 << " steps)." << endl;
    }

  }

  // close gui file
  if (output_for_gui) {
    gui_file.close();
    CTAG(9,ANNEALING) << "Created GUI output file '" << gui_filename << "'." << endl;
  }

}


void Alignment_DAG::show (ostream& o, bool aligned_only /* = false */) {

  for (vector<Column*>::const_iterator col = columns.begin(); col != columns.end(); ++col) {

    if ((*col)->is_dead())
      continue;
    if (aligned_only && ((*col)->get_seq_pos_map().size() < 2))
      continue;

    // show the column and its forward and back edges
    o << **col << endl;
    // incoming cols
    for (Seq_pos_map::const_iterator seq_pos_iter = (*col)->get_seq_pos_map().begin(); seq_pos_iter != (*col)->get_seq_pos_map().end(); ++seq_pos_iter) {

      // get the previous position in this sequence
      Seq_pos prev_seq_pos = Seq_pos (seq_pos_iter->first, seq_pos_iter->second - 1);

      // have we reached the beginning of this sequence?
      // (remember that sequence coordinates are 0-based)
      if (prev_seq_pos.second < 0)
	continue;

      // show this column
      Column* w = get_seq_pos_col (prev_seq_pos);
      o << " <- " << *w << endl;

    }

    // check outgoing cols
    for (Seq_pos_map::const_iterator seq_pos_iter = (*col)->get_seq_pos_map().begin(); seq_pos_iter != (*col)->get_seq_pos_map().end(); ++seq_pos_iter) {

      // get the next position in this sequence
      const Seq_pos next_seq_pos = Seq_pos (seq_pos_iter->first, seq_pos_iter->second + 1);

      // have we reached the end of this sequence?
      if (next_seq_pos.second >= seq_db.get_seq (next_seq_pos.first).size())
	continue;

      // show this column
      Column* w = get_seq_pos_col (next_seq_pos);
      o << " -> " << *w << endl;

    }

  }

}

void Alignment_DAG::write_gui_output (ostream& o, bool show_edges /* = false */) {

  o << "; Initial DAG" << endl
    << "; Format is:" << endl
    << ";   column: (sequence, position) => initial_accuracy" << endl
    << "; sequence is 0-based and position is 0-based" << endl
    << endl;

  // first show column indices and the corresponding sequence positions, as well as initial accuracies
  for (vector<Column*>::const_iterator col = columns.begin(); col != columns.end(); ++col) {

    assert (!(*col)->is_dead());

    // show the column and its forward and back edges
    Seq_pos_map seq_pos_map = (*col)->get_seq_pos_map();
    assert (seq_pos_map.size() == 1);

    o << (*col)->get_orig_index() << ": (" << seq_pos_map.begin()->first << ", " << seq_pos_map.begin()->second << ")" << " => " << (*col)->get_accuracy() << endl;
  }

  o << endl;

  // show edges if requested
  if (show_edges) {

    o << "; Initial edges" << endl;
    o << "; Format is:" << endl;
    o << ";   source_column -> dest_column" << endl;
    o << endl;

    // now show forward edges
    for (vector<Column*>::const_iterator col = columns.begin(); col != columns.end(); ++col) {

      Seq_pos_map seq_pos_map = (*col)->get_seq_pos_map();

      // get the next position in this sequence
      const Seq_pos next_seq_pos = Seq_pos (seq_pos_map.begin()->first, seq_pos_map.begin()->second + 1);

      // have we reached the end of this sequence?
      if (next_seq_pos.second >= seq_db.get_seq (next_seq_pos.first).size())
	continue;

      // else show this edge
      Column* w = get_seq_pos_col (next_seq_pos);
      o << (*col)->get_orig_index() << " -> " << w->get_orig_index() << endl;

    }

    o << endl;
  }

}

bool Alignment_DAG::dfs_f (Column* l_bound, Column* u_bound, vector<Column*>& R_forward) {

  // init stack of nodes with the start node l_bound
  stack<Column*> nodes;
  int offset = l_bound->get_index();
  vector<bool> on_stack ((int) (u_bound->get_index() - offset + 1), false);

  nodes.push (l_bound);
  on_stack[l_bound->get_index() - offset] = true;

  while (!nodes.empty()) {

    // get next node on stack
    Column* node = nodes.top();
    nodes.pop();

    // if we've already seen node, then continue with the next
    if (node->is_marked())
      continue;

    // else mark as visited and store it
    node->mark();
    R_forward.push_back (node);

    // continue DFS: explore node's neighbors
    for (Seq_pos_map::const_iterator seq_pos_iter = node->get_seq_pos_map().begin(); seq_pos_iter != node->get_seq_pos_map().end(); ++seq_pos_iter) {

      // get the next position in this sequence
      Seq_pos next_seq_pos = Seq_pos (seq_pos_iter->first, seq_pos_iter->second + 1);

      // have we reached the end of this sequence?
      if (next_seq_pos.second >= seq_db.get_seq (next_seq_pos.first).size())
	continue;

      // if not, then continue DFS on neighbors
      Column* w = get_seq_pos_col (next_seq_pos);

      // have we found a cycle?
      if (*w == *u_bound)
	return true;

      // if not, then continue DFS
      // it's critical that the conditional is ordered like this to prevent overflowing on_stack
      // if *w > *u_bound!
      else if (!(w->is_marked()) && (*w < *u_bound) && !on_stack[w->get_index() - offset]) {
	nodes.push (w);
	on_stack[w->get_index() - offset] = true;
      }

    }

  }

  // DFS terminated successfully, so no cycles found!
  return false;
}

void Alignment_DAG::dfs_b (Column* u_bound, Column* l_bound, vector<Column*>& R_backward) {

  // init stack of nodes with the start node u_bound
  stack<Column*> nodes;
  int offset = l_bound->get_index();
  vector<bool> on_stack ((int) (u_bound->get_index() - offset + 1), false);
  
  nodes.push (u_bound);
  on_stack[l_bound->get_index() - offset] = true;

  while (!nodes.empty()) {

    // get next node on stack
    Column* node = nodes.top();
    nodes.pop();

    // if we've already seen node, then continue with the next
    if (node->is_marked())
      continue;

    // else mark as visited and store it
    node->mark();
    R_backward.push_back (node);

    // continue DFS: explore node's neighbors
    for (Seq_pos_map::const_iterator seq_pos_iter = node->get_seq_pos_map().begin(); seq_pos_iter != node->get_seq_pos_map().end(); ++seq_pos_iter) {

      // get the previous position in this sequence (remember that we're searching backwards)
      Seq_pos prev_seq_pos = Seq_pos (seq_pos_iter->first, seq_pos_iter->second - 1);

      // have we reached the beginning of this sequence?
      // (remember that sequence coordinates are 0-based)
      if (prev_seq_pos.second < 0)
	continue;

      // if not, then continue DFS on neighbors
      Column* w = get_seq_pos_col (prev_seq_pos);

      // note that there's no need to check for cycles here,
      // since we've already done so in the dfs_f() call

      // continue DFS
      if (!(w->is_marked()) && (*l_bound < *w) && !on_stack[w->get_index() - offset]) {
	nodes.push (w);
	on_stack[w->get_index() - offset] = true;
      }
    }

  }

}

void Alignment_DAG::reorder (vector<Column*>& R_forward, vector<Column*>& R_backward) {

  // sort nodes in deltaB and deltaF
  sort (R_backward.begin(), R_backward.end(), smaller_index());
  sort (R_forward.begin(), R_forward.end(), smaller_index());

  // assemble list of indices from nodes in deltaB and deltaF
  // R_indices is R, the pool of available indices, in the Pearce and Kelly paper
  vector<int> R_indices;
  vector<Column*> L_columns;
  // deltaB
  for (vector<Column*>::const_iterator iter = R_backward.begin(); iter != R_backward.end(); ++iter) {
    L_columns.push_back (*iter);
    R_indices.push_back ((*iter)->get_index());
  }
  // deltaF
  for (vector<Column*>::const_iterator iter = R_forward.begin(); iter != R_forward.end(); ++iter) {
    L_columns.push_back (*iter);
    R_indices.push_back ((*iter)->get_index());
  }
  // sort indices
  sort (R_indices.begin(), R_indices.end());

  // allocate indices to nodes in deltaB and deltaF
  for (int i = 0; i < (int) R_indices.size(); ++i) {
    Column* col = L_columns[i];
    int index = R_indices[i];
    assert (index < (int) (*this).columns.size()); // remember 0-based indexing for Column::index
    col->set_index (index);
    (*this).columns[index] = col;
  }

}

void Alignment_DAG::unmark (vector<Column*>& cols) {
  for (vector<Column*>::iterator iter = cols.begin(); iter != cols.end(); ++iter)
    (*iter)->unmark();
}

void Alignment_DAG::merge (Edge* edge, double delta) {
  Column* source = edge->source;
  Column* dest = edge->dest;

  // add dest sequence positions to source
  const Seq_pos_map dest_seq_pos_map = dest->get_seq_pos_map();
  for (Seq_pos_map::const_iterator seq_pos = dest_seq_pos_map.begin(); seq_pos != dest_seq_pos_map.end(); ++seq_pos) {
    source->add_seq_pos (*seq_pos);
    set_seq_pos_col (*seq_pos, source);
  }

  // merge dest into source
  dest->set_merged_into (source);

  // update the expected accuracy for merged column
  // sum of expected accuracy for source and dest columns plus change delta
  source->set_accuracy (source->get_accuracy() + dest->get_accuracy() + delta);
}

int Alignment_DAG::add_edge (Edge* edge, double delta) {

  // get the current (after merges) source and dest columns
  Column* source = edge->source;
  Column* dest = edge->dest;
  while (source->get_merged_into() != source)
    source = source->get_merged_into();
  while (dest->get_merged_into() != dest)
    dest = dest->get_merged_into();

  // make sure that source and dest don't contain positions from the same sequence
  // (if so, then they can't be merged)
  const Seq_pos_map source_seq_pos_map = source->get_seq_pos_map();
  const Seq_pos_map dest_seq_pos_map = dest->get_seq_pos_map();
  for (Seq_pos_map::const_iterator source_seq_pos = source_seq_pos_map.begin(); source_seq_pos != source_seq_pos_map.end(); ++source_seq_pos) {
    for (Seq_pos_map::const_iterator dest_seq_pos = dest_seq_pos_map.begin(); dest_seq_pos != dest_seq_pos_map.end(); ++dest_seq_pos) {
      if (source_seq_pos->first == dest_seq_pos->first)
	return 1;
    }
  }
    
  // get the lower and upper bounds of the depth-first searches
  // (we have already imposed a total order on columns)
  Column *l_bound, *u_bound;
  if (*source < *dest) {
    l_bound = source;
    u_bound = dest;
  } else {
    l_bound = dest;
    u_bound = source;
  }

  // perform the depth-first searches, storing nodes as the searches proceed
  vector<Column*> R_forward, R_backward;

  // does the new edge induce a cycle in the graph?
  if (dfs_f (l_bound, u_bound, R_forward)) {
    unmark (R_forward);
    return 2;
  }
  // else continue on to DFS-B search
  dfs_b (u_bound, l_bound, R_backward);

  // unmark visited nodes    
  unmark (R_forward);
  unmark (R_backward);

  // impose a new total order via the Pearce-Kelly Reorder() procedure
  if (R_forward.size() == 1) {    // catch edge cases
    source = u_bound;
    dest = l_bound;
  } else if (R_backward.size() == 1) {
    source = l_bound;
    dest = u_bound;
  } else {
    reorder (R_forward, R_backward);
  }

  // modify the DAG: merge the (current) source and dest columns
  edge->source = source;
  edge->dest = dest;
  merge (edge, delta);

  // mark the dest column as dead
  // (note that this is /much/ faster than erasing it!)
  dest->set_dead();

  // decrement the number of columns in the alignment accordingly
  --num_columns;

  return 0;
}

void Alignment_DAG::do_lateral_refinement (const SafeVector<SafeVector<SparseMatrix *> >& sparse_matrices, double gap_factor) {

  // create priority queue of sequence positions to shift
  priority_queue<pair<double, Shift > > shifts;

  // create vector of (non-dead) columns
  vector<Column*> tmp_columns;
  for (vector<Column*>::iterator col = columns.begin(); col != columns.end(); ++col) {
    if (!(*col)->is_dead())
      tmp_columns.push_back (*col);
  }

  // for each column
  //   for each (seq, pos) in the column, consider shifting it
  //   left or right
  for (int i = 0; i < (int) tmp_columns.size(); i++) {
      
    Column* curr_col = tmp_columns[i];

    // consider shifting each character
    const Seq_pos_map seq_pos_map = curr_col->get_seq_pos_map();
    for (Seq_pos_map::const_iterator seq_pos = seq_pos_map.begin(); seq_pos != seq_pos_map.end(); ++seq_pos) {
       
      // column with the greatest change in expected AMA from adding *seq_pos
      // initialize to the original column holding this Seq_pos
      int best_j = i;
      // best change in expected AMA from adding *seq_pos to another column
      double best_score_change;

      // initialize best_score_change to change in score corresponding to current column
      // remove *seq_pos from curr_col, calculated expected change and re-add
      curr_col->erase_seq_pos ((*seq_pos).first);
      best_score_change = curr_col->change_in_expected_score (*seq_pos, sparse_matrices, gap_factor, num_seqs) ;
      curr_col->add_seq_pos (*seq_pos);

      // now search over other columns: search right
      for (int j = i + 1; j < (int) tmp_columns.size(); ++j) {

	// get the column
	Column* col = tmp_columns[j];
	assert (!col->is_dead());
	while (col != col->get_merged_into())
	  col = col->get_merged_into();
	    
	// if col contains the a character from the sequence in *seq_pos, then break
	// (can't slide it over)
	double change = col->change_in_expected_score (*seq_pos, sparse_matrices, gap_factor, num_seqs);
	if (change == INVALID_EDGE)
	  break;

	// if an improvement, then record it
	if (change > best_score_change) {
	  best_score_change = change;
	  best_j = j;
	}

      }
	
      // search left
      for (int j = i - 1; j >= 0; --j) {

	// get the column
	Column* col = tmp_columns[j];
	assert (!col->is_dead());
	while (col != col->get_merged_into())
	  col = col->get_merged_into();
	  
	// if col contains the a character from the sequence in *seq_pos, then break
	// (can't slide it over)
	double change = col->change_in_expected_score (*seq_pos, sparse_matrices, gap_factor, num_seqs);
	if (change == INVALID_EDGE)
	  break;
	    
	if (change > best_score_change) {
	  best_score_change = change;
	  best_j = j;
	}

      }

      // if we've found a better position, then record it
      if (best_j != i) {
	Shift shift (*seq_pos, pair<int, int> (i, best_j));
	shifts.push (pair<double, Shift> (best_score_change, shift));
      }
	 
    }
  }

  // now shift the (seq, pos) according to the corresponding
  // change in expected score
  // for each candidate shift, check that it's still a valid shift; 
  // also check whether there's a new, better shift
  pair<double, Shift> score_shift;
  while (!shifts.empty()) {

    // get the top candidate shift
    score_shift = shifts.top();
    shifts.pop();
    Shift shift = score_shift.second;
    Seq_pos seq_pos = shift.first;

    // get the original column holding seq_pos
    int orig_j = (shift.second).first;

    // initialize best column to original column
    int best_j = orig_j;
    // best change in expected AMA from adding *seq_pos to another column
    double best_score_change;

    // initialize best_score_change to change in score corresponding to original column
    // remove *seq_pos from curr_col, calculated expected change and re-add
    // Note that this is different from Sudeep's original method,
    // which initialized the scores to 0 rather than the score associated with
    // the current column (and so, I believe, was biased towards shifting)
    tmp_columns[orig_j]->erase_seq_pos (seq_pos.first);
    best_score_change = tmp_columns[orig_j]->change_in_expected_score (seq_pos, sparse_matrices, gap_factor, num_seqs) ;
    tmp_columns[orig_j]->add_seq_pos (seq_pos);

    // search right
    for (int j = orig_j + 1; j < (int) tmp_columns.size(); ++j) {
       
      // get the column
      Column* col = tmp_columns[j];
      assert (!col->is_dead());
      while (col != col->get_merged_into())
	col = col->get_merged_into();
	 
      // if col contains the a character from the sequence in *seq_pos, then break
      // (can't slide it over)
      double change = col->change_in_expected_score (seq_pos, sparse_matrices, gap_factor, num_seqs);
      if (change == INVALID_EDGE)
	break;

      // if an improvement, then record it
      if (change > best_score_change) {
	best_score_change = change;
	best_j = j;
      }

    }

    // search left
    for (int j = orig_j - 1; j >= 0; --j) {

      // get the column
      Column* col = tmp_columns[j];
      assert (!col->is_dead());
      while (col != col->get_merged_into())
	col = col->get_merged_into();
	 
      // if col contains the a character from the sequence in *seq_pos, then break
      // (can't slide it over)
      double change = col->change_in_expected_score (seq_pos, sparse_matrices, gap_factor, num_seqs);
      if (change == INVALID_EDGE)
	break;

      // if an improvement, then record it
      if (change > best_score_change) {
	best_score_change = change;
	best_j = j;
      }

    }
      
    // if wrong order on priority queue (if lower expected change in score than next shift on queue)
    if (best_score_change < (shifts.top()).first) {
      shifts.push (pair<double, Shift> (best_score_change, shift));
      continue;
    }
      
    // if we've found an improvement, then make the change and move seq_pos!
    if (best_j != orig_j) {
      if (CTAGGING(-1,REFINEMENT)) {
	CL << "Converting " << endl
	   << "  " << *tmp_columns[orig_j] << endl
	   << "  " << *tmp_columns[best_j] << endl;
      }
      tmp_columns[orig_j]->erase_seq_pos (seq_pos.first);
      tmp_columns[best_j]->add_seq_pos (seq_pos);
      set_seq_pos_col (seq_pos, tmp_columns[best_j]);
      if (CTAGGING(-1,REFINEMENT)) {
	CL << "to " << endl
	   << "  " << *tmp_columns[orig_j] << endl
	   << "  " << *tmp_columns[best_j] << endl;
      }
    }

  }

  // we're done, so create new columns object
  columns.clear();
  int idx = 0;
  for (int i = 0; i < (int) tmp_columns.size(); ++i) {
    Column* col = tmp_columns[i];
    // if empty, then skip
    if (col->get_seq_pos_map().empty())
      continue;
    // else store
    columns.push_back (col);                                                    // store
    col->set_index (idx++);                                                     // update index
    col->set_accuracy (col->expected_score (sparse_matrices, 1.0, num_seqs));   // update accuracy
  }
  num_columns = (int) columns.size();

}

pair<double, sstring> Alignment_DAG::get_accuracy_annotation() const {

  double overall_accuracy = 0.;
  sstring annot;
  for (vector<Column*>::const_iterator iter = columns.begin(); iter != columns.end(); ++iter) {

    // skip dead columns
    if ((*iter)->is_dead())
      continue;

    // # of non-gap chars in column
    double accuracy = (*iter)->get_accuracy();
    overall_accuracy += accuracy;
    annot << (char) ((accuracy > 0) ? "0123456789"[ min ((int) floor (accuracy), 9) ] : '0'); // normalize to 0-9 (0 if expected accuracy < 0)

  }

  return make_pair (overall_accuracy, annot);
}

pair<double, sstring> Alignment_DAG::get_accuracy_annotation_normalized (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices) const {

  double overall_acc = 0.;
  double overall_denom = 0.;
  sstring annot;
  for (vector<Column*>::const_iterator iter = columns.begin(); iter != columns.end(); ++iter) {

    // skip dead columns
    if ((*iter)->is_dead())
      continue;

    // If normalizing, then convert to per-pair accuracy as:
    // Divide by 2 * (n choose 2 = 1/2*n*(n-1)) + ((num_seqs - n) * n),
    // where the first part is the (sum-of-pairs) number of matched characters
    // and the second part the number of characters aligned to gaps.
    // The factor of 10.0 here is because accuracy as calculated during annealing is <= 1,
    // and we want to map it to the interval [0-10].
    int acc_denom = (*iter)->get_accuracy_denominator (sparse_matrices, num_seqs);
    double acc_norm = (*iter)->get_accuracy() / acc_denom;
    assert ((acc_norm >= 0.) && (acc_norm <= 1.00001)); // prevent rounding error for the case of 1.0 (yes, it happens!)
    annot << (char) ((acc_norm > 0) ? "0123456789"[ min ((int) floor (acc_norm * 10.0), 9) ] : '0'); // normalize to 0-9 (0 if expected accuracy < 0)

    // increment for overall calculation
    overall_acc += (*iter)->get_accuracy();
    overall_denom += acc_denom;

  }

  // normalize by number of (non-dead) columns
  overall_acc /= overall_denom;
  assert ((overall_acc >= 0.) && (overall_acc <= 1.));

  return make_pair (overall_acc, annot);
}

double Alignment_DAG::expected_score (const SafeVector<SafeVector<SparseMatrix*> >& sparse_matrices, double gap_factor) const {

  double score = 0;
  for(vector<Column*>::const_iterator col = columns.begin(); col != columns.end(); ++col) {
    if ((*col)->is_dead())
      continue;
    score += (*col)->expected_score (sparse_matrices, gap_factor, num_seqs);
  }

  return score;
}

