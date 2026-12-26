
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Chuong Do.
 *  Robert Bradley wrote the Post_probs struct, corresponding
 *  SparseMatrix constructor and write_gui_output.
 */

#ifndef SPARSEMATRIX_H
#define SPARSEMATRIX_H

// Note that the SparseMatrix class uses 1-based indexing for positions in sequences.
// This is IN CONTRAST to the rest of FSA, which uses 0-based indexing.

#define POSTERIOR_PROB_CUTOFF 0.01          // minimum posterior probability value that is maintained in the
                                            // sparse matrix representation

#define DOUBLE_TINY 0.001
#define DOUBLE_VERY_TINY 0.000001
#define PRECISION_DEFAULT 5

#include <iostream>
#include <iomanip>

#include "annealing/SafeVector.h"
#include "util/logfile.h"

typedef pair<int,float> PIF;                 // Sparse matrix entry type
                                             //   first --> column
                                             //   second --> value

/// Representation of a single posterior probability.
struct Post_prob {

  int   x;     /// coordinate in first sequence
  int   y;     /// coordinate in second sequence
  float prob;  /// posterior probability entry

  /// constructor
  Post_prob (int x, int y, float prob): x (x), y (y), prob (prob) { }

  /// Lexical order on the coordinates x and y.
  bool operator<(const Post_prob& r) const {
    if (x == r.x)
      return y < r.y;
    else
      return x < r.x;
  }

  /// Output operator.
  /*
   * Output in 0-based coordinates (which Post_probs uses).
   */
  friend ostream& operator<< (ostream& o, const Post_prob& post_prob)  {
    o << "[" << post_prob.x << ", " << post_prob.x << "] ~ [" << post_prob.y << ", " << post_prob.y << "]" << " => "
      << setprecision (PRECISION_DEFAULT) << post_prob.prob;
    return o;
  }


};

typedef vector<Post_prob> Post_probs;            /// Sparse representation of a set of posterior probabilities.


/////////////////////////////////////////////////////////////////
// SparseMatrix
//
// Class for sparse matrix computations
/////////////////////////////////////////////////////////////////

class SparseMatrix {

  int seq1Length, seq2Length;                     // dimensions of matrix
  VI rowSize;                                     // rowSize[i] = # of cells in row i
  SafeVector<PIF> data;                           // data values
  SafeVector<SafeVector<PIF>::iterator> rowPtrs;  // pointers to the beginning of each row

  VF gapPosteriors;                               // gap posteriors (sum of pairs) for first and second sequences
  int gapPostBase;                                // offset to begining of gapPosteriors

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::SparseMatrix()
  //
  // Private constructor.
  /////////////////////////////////////////////////////////////////

  SparseMatrix (){}

 public:


  /////////////////////////////////////////////////////////////////
  // SparseMatrix::SparseMatrix()
  //
  // Constructor.  Builds a sparse matrix from a posterior matrix.
  // Note that the expected format for the posterior matrix is as
  // a (seq1Length+1) x (seq2Length+1) matrix where the 0th row
  // and 0th column are ignored (they should contain all zeroes).
  // Enforces POSTERIOR_PROB_CUTOFF.
  /////////////////////////////////////////////////////////////////

  SparseMatrix (int seq1Length, int seq2Length, const VF &posterior) :
  seq1Length (seq1Length), seq2Length (seq2Length), gapPostBase ((seq1Length + 1) * (seq2Length + 1)) {

    int numCells = 0;

    assert (seq1Length > 0);
    assert (seq2Length > 0);

    // calculate memory required; count the number of cells in the
    // posterior matrix above the threshold
    VF::const_iterator postPtr = posterior.begin();
    for (int i = 0; i <= seq1Length; i++){
      for (int j = 0; j <= seq2Length; j++){
        if (*(postPtr++) >= POSTERIOR_PROB_CUTOFF){
          assert (i != 0 && j != 0);
          numCells++;
        }
      }
    }

    // allocate memory
    data.resize(numCells);
    rowSize.resize (seq1Length + 1); rowSize[0] = -1;
    rowPtrs.resize (seq1Length + 1); rowPtrs[0] = data.end();
    gapPosteriors.resize(seq1Length + seq2Length + 2);


    // build sparse matrix
    for (int i = 0; i < seq2Length + 1; i++) 
      gapPosteriors[seq1Length + i + 1] = 1;
    postPtr = posterior.begin() + seq2Length + 1;           // note that we're skipping the first row here
    SafeVector<PIF>::iterator dataPtr = data.begin();
    for (int i = 1; i <= seq1Length; i++){
      gapPosteriors[i] = 1;
      postPtr++;                                            // and skipping the first column of each row
      rowPtrs[i] = dataPtr;
      for (int j = 1; j <= seq2Length; j++){
        if (*postPtr >= POSTERIOR_PROB_CUTOFF){
	  double prob = (*postPtr <= 1.0) ? (*postPtr) : 1.0;  // don't allow unnormalized probabilities!
          dataPtr->first = j;                                  // they will mess up the (weight < edgeWeightThreshold)
          dataPtr->second = prob;                              // cutoff when adding edges
	  gapPosteriors[i] -= prob;
	  gapPosteriors[seq1Length + j + 1] -= prob;
          dataPtr++;
	  if (gapPosteriors[i] < 1e-4)
	    gapPosteriors[i] = 1e-4;
	  if (gapPosteriors[seq1Length + j + 1] < 1e-4)
	    gapPosteriors[seq1Length + j + 1] = 1e-4;
        }
        postPtr++;
      }
      rowSize[i] = dataPtr - rowPtrs[i];
    }
    
    //    for (int i = 0; i < seq1Length + seq2Length + 2; i++)
    //      gapPosteriors[i] = *(postPtr++);
  }



  /////////////////////////////////////////////////////////////////
  // SparseMatrix::SparseMatrix()
  //
  // Constructor.  Builds a sparse matrix from a Post_probs representation
  // of a posterior matrix.  The coordinates stored in the Post_prob entries
  // are assumed to be 0-based; note that this is in contrast to the 1-based coordinates
  // used internally by the SparseMatrix class.
  // The entries Post_prob must be in lexical order, ie
  // sorted by first coordinate (x), then second (y).
  // DOES NOT enforce POSTERIOR_PROB_CUTOFF; because the input is sparse, assumes that 
  // all entries should be kept.
  /////////////////////////////////////////////////////////////////

  SparseMatrix (int xlen, int ylen, const Post_probs& post_probs) :
  seq1Length (xlen), seq2Length (ylen), gapPostBase ((xlen + 1) * (ylen + 1)) {

    // ensure sane
    assert (xlen > 0);
    assert (ylen > 0);

    // calculate memory required; count the number of cells in the posterior matrix
    int num_cells = (int) post_probs.size();
    
    // allocate memory
    data.resize (num_cells);
    rowSize.assign (xlen + 1, 0); rowSize[0] = -1;       // catch case of no entry!
    rowPtrs.resize (xlen + 1); rowPtrs[0] = data.end();
    gapPosteriors.resize (xlen + ylen + 2, 1.0);   // initialize the gap posteriors
    
    if (CTAGGING(-1, SPARSEMATRIX)) {
      CTAG(-1, SPARSEMATRIX) << "Initializing SparseMatrix:" << endl;
    }

    // read the data
    int xprev = -1; // the previous x-coordinate
    int xcurr = -1; // the current x-coordinate
    int yprev = -1; // the previous y-coordinate
    SafeVector<PIF>::iterator dataPtr = data.begin(); // iterator through SparseMatrix::data
    // Note: When initializing the SparseMatrix like this, it's crucial that we iterate through the x-coordinate 
    // in increasing order => Post_probs must be sorted properly.  If we don't do it in order
    // then the pointers will get messed up.  Which is Very Bad.
    for (Post_probs::const_iterator iter = post_probs.begin(); iter != post_probs.end(); ++iter) {

      if (CTAGGING(-1, SPARSEMATRIX)) {
	CL << " " << *iter << endl;
      }

      // pull out coordinates and convert to 1-based coordinates
      int x = (*iter).x + 1;
      int y = (*iter).y + 1;
      float prob = (*iter).prob;

      // check sane (now we're in 1-based coordinates)
      assert ((x >= 1) && (x <= xlen));
      assert ((y >= 1) && (y <= ylen));

      // don't allow prob to overflow (results in negative gap posteriors => negative weights => very bad)
      prob = (prob > 1.) ? 1. : prob;

      // if we just changed x coordinate
      if (x != xprev) {

	// store the row size for the previous x coordinate
        if (xprev != -1) // catch case of first row
          rowSize[xprev] = dataPtr - rowPtrs[xprev];

	// then continue on to the new x coordinate
        xcurr = x;
        rowPtrs[x] = dataPtr;
        yprev = -1; // reset

      }

      // ensure that entries are ordered properly (we require lexical ordering)
      assert (xprev <= xcurr);
      // ensure no duplicate entries
      assert (yprev < y);

      // store this entry
      dataPtr->first = y;
      dataPtr->second = prob;
      ++dataPtr;

      // decrement gap posteriors accordingly
      gapPosteriors[x] -= prob;
      gapPosteriors[xlen + y + 1] -= prob;

      // sanity checks: gap posteriors can't be negative beyond roundoff error
      // (ensure that we're actually storing a probability distribution)
      if (gapPosteriors[x] < -DOUBLE_TINY) {
	(*this).Print (CL, true);
	THROWEXPR ("Negative gap posterior: gapPosteriors[" << x << "] = " << gapPosteriors[x]);
      }
      if (gapPosteriors[xlen + y + 1] < -DOUBLE_TINY) {
	(*this).Print (CL, true);
	THROWEXPR ("Negative gap posterior: gapPosteriors[" << y << "] = " << gapPosteriors[xlen + y + 1]);
      }
      // if acceptable roundoff error, then round up to zero
      if (gapPosteriors[x] < 0.)
	gapPosteriors[x] = 0.;
      if (gapPosteriors[xlen + y + 1] < 0.)
	gapPosteriors[xlen + y + 1] = 0.;

      // prevent overflow
      if (gapPosteriors[x] < 1e-4)
	gapPosteriors[x] = 1e-4;
      if (gapPosteriors[xlen + y + 1] < 1e-4)
	gapPosteriors[xlen + y + 1] = 1e-4;

      // increment our indices
      xprev = xcurr;
      yprev = y;
    }

    // catch edge case of the last row
    if (xcurr != -1)
      rowSize[xcurr] = dataPtr - rowPtrs[xcurr];

  }


  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetRowPtr()
  //
  // Returns the pointer to a particular row in the sparse matrix.
  /////////////////////////////////////////////////////////////////

  SafeVector<PIF>::iterator GetRowPtr (int row) const {
    assert (row >= 1 && row <= seq1Length);
    return rowPtrs[row];
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetValue()
  //
  // Returns value at a particular row, column.
  /////////////////////////////////////////////////////////////////

  float GetValue (int row, int col){
    assert (row >= 1 && row <= seq1Length);
    assert (col >= 1 && col <= seq2Length);
    for (int i = 0; i < rowSize[row]; i++){
      if (rowPtrs[row][i].first == col) 
	return rowPtrs[row][i].second;
    }
    return 0;
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetRowSize()
  //
  // Returns the number of entries in a particular row.
  /////////////////////////////////////////////////////////////////

  int GetRowSize (int row) const {
    assert (row >= 1 && row <= seq1Length);
    return rowSize[row];
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetSeq1Length()
  //
  // Returns the first dimension of the matrix.
  /////////////////////////////////////////////////////////////////

  int GetSeq1Length () const {
    return seq1Length;
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetSeq2Length()
  //
  // Returns the second dimension of the matrix.
  /////////////////////////////////////////////////////////////////

  int GetSeq2Length () const {
    return seq2Length;
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetRowPtr
  //
  // Returns the pointer to a particular row in the sparse matrix.
  /////////////////////////////////////////////////////////////////

  int GetNumCells () const {
    return data.size();
  }

  /// Write contents of object.
  /*
   * Position indices are 0-based in output.
   * The SparseMatrix class uses 1-based sequence indexing internally;
   * this is converted to 0-based indexing when formatting output.
   */
  void Print (ostream &outfile, bool show_gaps = false) const {
    outfile << "Sparse match posteriors (0-based coords):" << endl;
    for (int i = 1; i <= seq1Length; i++) {
      // skip zero entries
      if (rowSize[i] == 0)
	continue;
      outfile << "  " << i - 1 << ":"; // convert to 0-based indexing
      for (int j = 0; j < rowSize[i]; j++) {
        outfile << " (" << rowPtrs[i][j].first - 1 << "," << rowPtrs[i][j].second << ")"; // convert to 0-based indexing
      }
      outfile << endl;
    }
    if (show_gaps) {
      outfile << "Gap posteriors 0 (0-based coords): ";
      for (int i = 1; i <= seq1Length; i++){
	outfile << " (" << i - 1 << "," << gapPosteriors[i] << ")";                  // convert to 0-based indexing
      }
      outfile << endl << "Gap posteriors 1 (0-based coords): ";
      for (int i = 1; i <= seq2Length; i++){
	outfile << " (" << i - 1 << "," << gapPosteriors[i + seq1Length + 1] << ")"; // convert to 0-based indexing
      }
      outfile << endl;
    }
  }

  /// Write output formatted for GUI.
  /*
   * Sequence and position indices are both 0-based in output.
   * The SparseMatrix class uses 1-based sequence indexing internally;
   * this is converted to 0-based indexing when formatting output.
   */
  void write_gui_output (ostream& o, int xidx, int yidx) {
    
    o << "; Sparse posterior probability matrix for sequences " << xidx << " and " << yidx << endl
      << "; Format is:" << endl
      << ";   (sequence_1, position_1) ~ (sequence_2, position_2) => prob" << endl
      << "; which means that (sequence_1, position_1) is aligned to (sequence_2, position_2) with probability prob." << endl
      << ";   (sequence_1, position_1) ~ (sequence_2, -1) => prob" << endl
      << "; means that (sequence_1, position_1) is aligned to a gap in sequence_2 with probability prob." << endl
      << "; sequence is 0-based and position is 0-based" << endl
      << endl;

    o << "; match posteriors" << endl;
    for (int i = 1; i <= seq1Length; i++) {
      // skip zero entries
      if (rowSize[i] == 0)
	continue;
      for (int j = 0; j < rowSize[i]; j++) {
	o << "(" << xidx << ", " << i - 1 << ") ~ (" << yidx << ", " << rowPtrs[i][j].first - 1 << ") => " << rowPtrs[i][j].second << endl; // convert to 0-based indexing
      }
    }
    o << endl;

    o << "; gap posteriors" << endl;
    for (int i = 1; i <= seq1Length; i++)
      o << "(" << xidx << ", " << i - 1 << ") ~ (" << yidx << ", " << "-1" << ") => " << gapPosteriors[i] << endl; // convert to 0-based indexing
    o << endl;
    for (int j = 1; j <= seq2Length; j++)
      o << "(" << xidx << ", " << "-1" << ") ~ (" << yidx << ", " << j - 1 << ") => " << gapPosteriors[seq1Length + j + 1] << endl; // convert to 0-based indexing

    o << endl;
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::ComputeTranspose()
  //
  // Returns a new sparse matrix containing the transpose of the
  // current matrix.
  /////////////////////////////////////////////////////////////////

  SparseMatrix* ComputeTranspose () const {

    // create a new sparse matrix
    SparseMatrix *transpose = new SparseMatrix();
    int numCells = data.size();

    // gapPostBase must be set properly!
    // (otherwise causes an obscure error with ComputeTranspose()->GetPosterior())
    // RKB -- 2/27/08
    transpose->gapPostBase = (*this).gapPostBase;

    transpose->seq1Length = seq2Length;
    transpose->seq2Length = seq1Length;

    // allocate memory
    transpose->data.resize (numCells);
    transpose->rowSize.resize (seq2Length + 1); transpose->rowSize[0] = -1;
    transpose->rowPtrs.resize (seq2Length + 1); transpose->rowPtrs[0] = transpose->data.end();
    transpose->gapPosteriors.resize(seq1Length + seq2Length + 2);

    // compute row sizes
    for (int i = 1; i <= seq2Length; i++) transpose->rowSize[i] = 0;
    for (int i = 0; i < numCells; i++)
      transpose->rowSize[data[i].first]++;

    // compute row ptrs
    for (int i = 1; i <= seq2Length; i++){
      transpose->rowPtrs[i] = (i == 1) ? transpose->data.begin() : transpose->rowPtrs[i-1] + transpose->rowSize[i-1];
    }

    // now fill in data
    SafeVector<SafeVector<PIF>::iterator> currPtrs = transpose->rowPtrs;

    for (int i = 1; i <= seq1Length; i++){
      SafeVector<PIF>::iterator row = rowPtrs[i];
      for (int j = 0; j < rowSize[i]; j++){
        currPtrs[row[j].first]->first = i;
        currPtrs[row[j].first]->second = row[j].second;
        currPtrs[row[j].first]++;
      }
    }

    for (int i = 0; i <= seq1Length; i++) {
      transpose->gapPosteriors[i + seq2Length + 1] = gapPosteriors[i];
    }
    for (int i = 0; i <= seq2Length; i++) {
      transpose->gapPosteriors[i] = gapPosteriors[i + seq1Length + 1];
    }

    return transpose;
  }

  /////////////////////////////////////////////////////////////////
  // SparseMatrix::GetPosterior()
  //
  // Return the posterior representation of the sparse matrix.
  /////////////////////////////////////////////////////////////////

  VF* GetPosterior () const {

    // create a new posterior matrix
    VF *posteriorPtr = new VF((seq1Length+1) * (seq2Length+1) + seq1Length + seq2Length + 2,0); assert (posteriorPtr);
    VF &posterior = *posteriorPtr;

    // build the posterior matrix
    for (int i = 0; i < (seq1Length+1) * (seq2Length+1); i++) posterior[i] = 0;
    for (int i = 1; i <= seq1Length; i++){
      VF::iterator postPtr = posterior.begin() + i * (seq2Length+1);
      for (int j = 0; j < rowSize[i]; j++){
        postPtr[rowPtrs[i][j].first] = rowPtrs[i][j].second;
      }
    }
    for (int i = 0; i < seq1Length + seq2Length + 2; i++)
      posterior[gapPostBase + i] = gapPosteriors[i];

    return posteriorPtr;
  }

  float GetGapPosterior(int seqNum, int position) const {
    if ((seqNum == 0 && !(position <= seq1Length)) || (seqNum == 1 && !(position <= seq2Length)))
      cerr << "trying GetGapPosterior (" << seqNum << ", " << position << "), but " << ((seqNum == 0) ? seq1Length : seq2Length) << endl;

    assert(seqNum == 0 && position <= seq1Length || seqNum == 1 && position <= seq2Length);
    return gapPosteriors[position + seqNum * (seq1Length + 1)];
  }

};

#endif
