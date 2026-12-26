
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Robert Bradley.
 */

#include <stdio.h>
#include <iostream>
#include <sys/types.h>
#include <sys/wait.h>

#include <algorithm>

#include "seq/stockholm.h"

#include "fsa/anchors.h"


#define FILENAME_PREFIX "fsa_tmp_seq"
#define TMP_DIR "/tmp"

#define GUI_FILENAME_ANCHORS_SUFFIX ".anchors"

// Note that unless specified otherwise, we use a 0-based coordinate system.
// The SparseMatrix code uses a 1-based system, but its constructor expects
// 0-based coordinates as input and the conversion happens behind the scenes.

// constructor
Anchor::Anchor (pair<int, int> xcoords, pair<int, int> ycoords)
  : xcoords (xcoords), ycoords (ycoords), score (-1) {

  update();

}

// constructor
Anchor::Anchor (pair<int, int> xcoords, pair<int, int> ycoords, double score)
  : xcoords (xcoords), ycoords (ycoords), score (score) {

  update();

}

void Anchor::update() {

  // ensure valid coordinates
  assert ((xcoords.first >= 0) && (xcoords.second >= xcoords.first));
  assert ((ycoords.first >= 0) && (ycoords.second >= ycoords.first));
  assert ((xcoords.second - xcoords.first) == (ycoords.second - ycoords.first));

  x = (int) floor (0.5 * (xcoords.second + xcoords.first));
  y = (int) floor (0.5 * (ycoords.second + ycoords.first));

  assert (x - y == xcoords.second - ycoords.second);

  length = xcoords.second - xcoords.first + 1;
  assert (length > 0);

}

double Anchor::p_value (const Biosequence& xseq, const Biosequence& yseq) const {

  // extract anchored subseqs
  const Biosequence xsubseq = xseq.substr (xcoords.first, length);
  const Biosequence ysubseq = yseq.substr (ycoords.first, length);

  // calculate hamming distance (# of mismatches)
  int h = 0;
  for (int i = 0; i < length; ++i) {
    if (xsubseq[i] != ysubseq[i])
      ++h;
  }

  // get p-value (normalize to [0,1])
  double pval =  1.0 - (double) length / ((double) max (xseq.length(), yseq.length()));
  assert ((pval >= 0.) && (pval <= 1.0));

  return pval;
}

void Anchors::show (ostream& o) const {
  for (int i = 0; i < (int) (*this).size(); ++i)
    o << (*this)[i] << endl;
}

void Anchors::write_gui_output (ostream& o, int xidx, int yidx) const {
  for (int i = 0; i < (int) (*this).size(); ++i) {
    o << "(" << xidx << " ~ " << yidx << ") == "
      << (*this)[i] << endl;
  }
}


const Post_probs Anchors::convert_to_post_probs() const {

  // store each Anchor as an entry
  Post_probs post_probs;
  for (int i = 0; i < (int) (*this).size(); ++i) {

    // get Anchor coordinates
    int x = (*this)[i].x;
    int y = (*this)[i].y;

    post_probs.push_back (Post_prob (x, y, (*this)[i].score));

  }

  // now enforce lexical ordering on centroids
  // (required by SparseMatrix constructor)
  // forgetting this step caused me BIG PAIN!
  sort (post_probs.begin(), post_probs.end());

  return post_probs;
}

bool Anchors::create_spanning_map() {

  spanning_map.clear();

  bool nondegen = true;
  for (int i = 0; i < (int) (*this).size(); ++i) {
    Anchor anchor = (*this)[i];
    for (int s = 0; s < (int) anchor.length; ++s) {
      int x = anchor.xcoords.first + s;
      int y = anchor.ycoords.first + s;
      nondegen = spanning_map.insert (make_pair (make_pair (x, y), i)).second;
    }
  }

  return nondegen;
}

int Anchors::exists_spanning_anchor (int x, int y) const {

  if (spanning_map.find (make_pair (x, y)) != spanning_map.end())
    return (*spanning_map.find (make_pair (x, y))).second;

  return -1;

}

const Anchor Anchors::get_spanning_anchor (int x, int y) {

  int idx = exists_spanning_anchor (x, y);
  assert ((idx >= 0) && (idx < (int) (*this).size()));
  assert (((*this)[idx].xcoords.first <= x) && ((*this)[idx].xcoords.second >= x));
  assert (((*this)[idx].ycoords.first <= y) && ((*this)[idx].ycoords.second >= y));
  return (*this)[idx];

}


bool Anchors::resolve_parallel (int max_join_distance /* = 0 */) {

  CTAG(6,ANCHORING) << "Resolving parallel anchors." << endl;

  // catch case of no anchors (very important!)
  if ((int) (*this).size() == 0)
    return true;

  // lexical sort in x coordinate (essential)
  // we get this automatically from MUMmer if not using translated anchors,
  // but must do it by hand if using translated anchors
  sort ((*this).begin(), (*this).end(), Anchor::lexical_comparison_x);

  // first deal with overlapping degenerate parallel anchors
  Anchors resolved ((*this).xseq, (*this).yseq);
  vector<bool> processed ((*this).size(), false);
  for (int i = 0; i < (int) (*this).size(); ++i) {

    // if we've already dealt with this anchor, ignore it and go to the next
    if (processed[i])
      continue;
    // else mark as processed
    else
      processed[i] = true;   // this actually isn't necessary but it makes me happy

    Anchor& curr = (*this)[i];

    // right-hand x boundary of the current anchor
    int currright = curr.xcoords.second;

    // look for overlapping parallel anchors
    for (int j = i + 1; j < (int) (*this).size(); ++j) { // i + 1 because lexical sorting

      Anchor& overlap = (*this)[j];

      // does this anchor overlap or is it within max_join_distance of the previous?
      int overlapleft = overlap.xcoords.first;
      int overlapright = overlap.xcoords.second;
      if (overlapleft - currright > max_join_distance) // if not, then stop;
	break;                                         // lexical ordering means there can be no other overlaps or acceptably adjacent anchors

      // is this anchor parallel with the current anchor?
      if (!curr.is_parallel (overlap))  // if not, then go on to the next
	continue;
      else
	processed[j] = true;            // else mark as processed and deal with it

      // if this overlapping anchor is completely degenerate (contained within anchor curr),
      // then just ignore it (conveys no new information)
      if (overlapright <= currright) {
	// log
	if (CTAGGING(-1,ANCHORING)) {
	  CL << "Dropping degenerate first anchor in favor of second:" << endl
	     << overlap << endl
	     << curr << endl;
	}
	continue;
      }

      // else increment boundaries of current anchor as appropriate
      else {
	// log
	if (CTAGGING(-1,ANCHORING)) {
	  CL << "Concatenating these two parallel anchors:" << endl
	     << curr << endl
	     << overlap << endl;
	}
	curr.xcoords.second = overlap.xcoords.second;
	curr.ycoords.second = overlap.ycoords.second;
	currright = curr.xcoords.second;
      }

    }

    // update and store current anchor
    curr.update();
    resolved.push_back (curr);
    resolved.update_score ((int) resolved.size() - 1);

  }

  // store the results
  (*this).assign (resolved.begin(), resolved.end());

  // now create the spanning map (note that this asserts nondegenerate)
  return create_spanning_map();

}

void Anchors::remove_overlaps (int minlen /* = ANCHOR_NUC_MINLEN_DEFAULT */) {

  // loop over all anchors:
  // for each anchor i
  //   find all overlapping anchors
  //   for each overlapping anchor j
  //      if anchor j scores below the current anchor i, then prune the left-hand boundary of j
  //      if anchor j scores above the current anchor i, then prune the right-hand boundary of i; break
  //       (break because the lexical sorting means that anchor j will be the lefthand-most overlapping anchor)

  // We require both lexical ordering and consistency of anchors.
  // Lexical ordering guarantees that the anchors are sorted by increasing left-hand x coordinate.
  // When combined with anchor consistency, lexical ordering further guarantees that, for a particular x coordinate,
  // the anchors are sorted by increasing left-hand y coordinate.
  // This generically isn't true for inconsistent anchors.

  // the x and y coordinates are handled separately in the hope of greater efficiency
  // (since pruning x means pruning y as well => fewer possiblities for overlapping anchors)

  // for x coordinate
  vector<bool> is_dead ((*this).size(), false);
  sort ((*this).begin(), (*this).end(), Anchor::lexical_comparison_x); // enforce lexical ordering on x interval
  for (int i = 0; i < (int) (*this).size(); ++i) {

    // skip if dead
    if (is_dead[i])
      continue;

    Anchor& curr = (*this)[i]; // must be a reference so that we aren't just modifying a copy!

    // right-hand x boundary of the current anchor
    int xright = curr.xcoords.second;

    // assemble list of overlapping anchors
    list<int> xoverlaps;
    int xleftmost = xright;  // leftmost boundary of overlaps
    for (int j = i + 1; j < (int) (*this).size(); ++j) { // i + 1 because lexical sorting

      // ignore dead anchors
      if (is_dead[j])
	continue;

      // does this anchor overlap with the previous?
      int jxleft = (*this)[j].xcoords.first;
      if (jxleft > xright) // if it doesn't overlap, then stop;
	break;             // lexical ordering means there can be no other overlaps

      // store and increment boundaries
      xoverlaps.push_back (j);
      if (jxleft < xleftmost)
	xleftmost = jxleft;

    }

    // if there are overlaps, make sure that coordinate boundaries are sane
    if (xoverlaps.size())
      assert (xleftmost <= xright);
    // if no overlaps, go to the next anchor
    else
      continue;

    // go through the list of overlapping coordinates:
    //  at each overlapping anchor, choose in favor of either current anchor i or overlapping anchor *overlap
    //  prune anchors as appropriate
    for (int s = 0; s <= xright - xleftmost; ++s) { // s is the distance "within" anchor i
      int x = xleftmost + s;                        // x is the actual x coordinate
      assert (x <= curr.xcoords.second);

      list<int>::iterator overlapidx = xoverlaps.begin(); // use STL erase-remove idiom
      while (overlapidx != xoverlaps.end()) { // *overlapidx is index of overlapping anchor in (*this)


	Anchor& overlap = (*this)[*overlapidx]; // must be a reference so that we aren't just modifying a copy!

	// does this anchor overlap at coordinate x?
	// if not, then go on to the next
	if (overlap.xcoords.first > x) {
	  ++overlapidx;
	  continue;
	}

	// log before
	if (CTAGGING(4,ANCHORING)) {
	  CL << "Overlapping anchors (x = " << x << "):" << endl
	     << curr << endl
	     << overlap << endl;
	}

	// if anchor overlap is a new best, 
	// then prune the right-hand boundary of current anchor i here
	// and end loop over coordinates (because we're done with anchor i)
	if (overlap.score > curr.score) {

	  // calculate distance to prune anchor
	  int delta = curr.xcoords.second - (x - 1);
	  // catch case of current anchor being shorter than the distance to prune
	  // or new length shorter than minlen
	  // (note that this always includes the case of length-1 (transitive) anchors)
	  // if so, then mark it as dead
	  if ((curr.length <= delta) || ((curr.length - delta) < minlen)) {
	    is_dead[i] = true;
	    if (CTAGGING(4,ANCHORING))
	      CL << "Resolved by removing first anchor." << endl;
	  }
	  // else prune the current anchor *iter
	  else {
	    curr.xcoords.second -= delta;
	    curr.ycoords.second -= delta;
	    curr.update();
	    (*this).update_score (i);
	    // log after
	    if (CTAGGING(4,ANCHORING)) {
	      CL << "Resolved as:" << endl
		 << curr << endl
		 << overlap << endl;
	    }
	  }
	  // if we found a better overlapping anchor, then stop the loop over overlaps
	  // as well as coordinates
	  // (because we've already pruned and are done with the current anchor)
	  goto FOUND_BETTERX;

	}

	// otherwise overlapping anchor overlap isn't as good,
	// so prune its left-hand boundary and drop it from the list of overlaps
	else {

	  // calculate distance to prune anchor
	  int delta = (curr.xcoords.second + 1) - overlap.xcoords.first;
	  // catch case of *overlap being shorter than the distance to prune
	  // or new length shorter than minlen
	  // (note that this always includes the case of length-1 (transitive) anchors)
	  // if so, then erase *overlap entirely
	  if ((overlap.length <= delta) || ((overlap.length - delta) < minlen)) {
	    is_dead[*overlapidx] = true;
	    if (CTAGGING(4,ANCHORING))
	      CL << "Resolved by removing second anchor." << endl;
	  }
	  // else prune overlap
	  else {
	    overlap.ycoords.first += delta;
	    overlap.xcoords.first += delta;
	    overlap.update();
	    (*this).update_score (*overlapidx);
	    // log after
	    if (CTAGGING(4,ANCHORING)) {
	      CL << "Resolved as:" << endl
		 << curr << endl
		 << overlap << endl;
	    }
	  }
	  // we're done with anchor *overlap; drop it from the list
	  overlapidx = xoverlaps.erase (overlapidx);

	}

	// Note that we don't need to explicitly increment overlapidx here at all:
	// If *overlap is better than the curren anchor *iter, then we break out of
	// the overlapidx loop with an explicit goto FOUND_BETTERX.
	// If *overlap is worse, then we prune it, remove it from the list of overlaps
	// and reset overlapidx when using erase.

      } // end loop over overlapping anchors

    } // end loop over coordinates

  FOUND_BETTERX:
    1; // hack to get around requirement of a statement post-label

  }


  // assemble and store list of resolved anchors (resolved w.r.t. sequence X)
  Anchors resolved ((*this).xseq, (*this).yseq);
  for (int i = 0; i < (int) (*this).size(); ++i) {
    if (!is_dead[i])
      resolved.push_back ((*this)[i]);
  }


  // now exactly as above, but for y coordinate
  // loop over anchors 'resolved' which have been resolved w.r.t. sequence X
  is_dead.assign (resolved.size(), false);
  sort (resolved.begin(), resolved.end(), Anchor::lexical_comparison_y); // enforce lexical ordering on y interval
  for (int i = 0; i < (int) resolved.size(); ++i) {

    // skip if dead
    if (is_dead[i])
      continue;

    Anchor& curr = resolved[i]; // must be a reference so that we aren't just modifying a copy!

    // right-hand y boundary of the current anchor
    int yright = curr.ycoords.second;

    // assemble list of overlapping anchors
    list<int> yoverlaps;
    int yleftmost = yright;  // leftmost boundary of overlaps
    for (int j = i + 1; j < (int) resolved.size(); ++j) { // i + 1 because lexical sorting

      // ignore dead anchors
      if (is_dead[j])
	continue;

      // does this anchor overlap with the previous?
      int jyleft = resolved[j].ycoords.first;
      if (jyleft > yright) // if it doesn't overlap, then stop;
	break;             // lexical ordering means there can be no other overlaps

      // store and increment boundaries
      yoverlaps.push_back (j);
      if (jyleft < yleftmost)
	yleftmost = jyleft;

    }

    // if there are overlaps, make sure that coordinate boundaries are sane
    if (yoverlaps.size())
      assert (yleftmost <= yright);
    // if no overlaps, go to the next anchor
    else
      continue;

    // go through the list of overlapping coordinates:
    //  at each overlapping anchor, choose in favor of either current anchor i or overlapping anchor *overlap
    //  prune anchors as appropriate
    for (int s = 0; s <= yright - yleftmost; ++s) { // s is the distance "within" anchor i
      int y = yleftmost + s;                        // y is the actual y coordinate
      assert (y <= curr.ycoords.second);

      list<int>::iterator overlapidx = yoverlaps.begin(); // use STL erase-remove idiom
      while (overlapidx != yoverlaps.end()) { // *overlapidx is index of overlapping anchor in resolved


	Anchor& overlap = resolved[*overlapidx]; // must be a reference so that we aren't just modifying a copy!

	// does this anchor overlap at coordinate y?
	// if not, then go on to the next
	if (overlap.ycoords.first > y) {
	  ++overlapidx;
	  continue;
	}

	// log before
	if (CTAGGING(4,ANCHORING)) {
	  CL << "Overlapping anchors (y = " << y << "):" << endl
	     << curr << endl
	     << overlap << endl;
	}

	// if anchor overlap is a new best, 
	// then prune the right-hand boundary of current anchor i here
	// and end loop over coordinates (because we're done with anchor i)
	if (overlap.score > curr.score) {

	  // calculate distance to prune anchor
	  int delta = curr.ycoords.second - (y - 1);
	  // catch case of current anchor being shorter than the distance to prune
	  // or new length shorter than minlen
	  // (note that this always includes the case of length-1 (transitive) anchors)
	  // if so, then mark it as dead
	  if ((curr.length <= delta) || ((curr.length - delta) < minlen)) {
	    is_dead[i] = true;
	    if (CTAGGING(4,ANCHORING))
	      CL << "Resolved by removing first anchor." << endl;
	  }
	  // else prune the current anchor *iter
	  else {
	    curr.ycoords.second -= delta;
	    curr.xcoords.second -= delta;
	    curr.update();
	    resolved.update_score (i);
	    // log after
	    if (CTAGGING(4,ANCHORING)) {
	      CL << "Resolved as:" << endl
		 << curr << endl
		 << overlap << endl;
	    }
	  }
	  // if we found a better overlapping anchor, then stop the loop over overlaps
	  // as well as coordinates
	  // (because we've already pruned and are done with the current anchor)
	  goto FOUND_BETTERY;

	}

	// otherwise overlapping anchor overlap isn't as good,
	// so prune its left-hand boundary and drop it from the list of overlaps
	else {

	  // calculate distance to prune anchor
	  int delta = (curr.ycoords.second + 1) - overlap.ycoords.first;
	  // catch case of *overlap being shorter than the distance to prune
	  // or new length shorter than minlen
	  // (note that this always includes the case of length-1 (transitive) anchors)
	  // if so, then erase *overlap entirely
	  if ((overlap.length <= delta) || ((overlap.length - delta) < minlen)) {
	    is_dead[*overlapidx] = true;
	    if (CTAGGING(4,ANCHORING))
	      CL << "Resolved by removing second anchor." << endl;
	  }
	  // else prune overlap
	  else {
	    overlap.xcoords.first += delta;
	    overlap.ycoords.first += delta;
	    overlap.update();
	    resolved.update_score (*overlapidx);
	    // log after
	    if (CTAGGING(4,ANCHORING)) {
	      CL << "Resolved as:" << endl
		 << curr << endl
		 << overlap << endl;
	    }
	  }
	  // we're done with anchor *overlap; drop it from the list
	  overlapidx = yoverlaps.erase (overlapidx);

	}

	// Note that we don't need to explicitly increment overlapidx here at all:
	// If *overlap is better than the curren anchor *iter, then we break out of
	// the overlapidx loop with an explicit goto FOUND_BETTERY.
	// If *overlap is worse, then we prune it, remove it from the list of overlaps
	// and reset overlapidx when using erase.

      } // end loop over overlapping anchors

    } // end loop over coordinates

  FOUND_BETTERY:
    1; // hack to get around requirement of a statement post-label

  }


  // we're done with both X and Y!
  // store list of resolved anchors (resolved w.r.t. sequence X)
  (*this).clear();
  for (int i = 0; i < (int) resolved.size(); ++i) {
    if (!is_dead[i])
      (*this).push_back (resolved[i]);
  }

}

// to do: fix this for proper scoring
// pull out the anchored subseqs, get hamming distance (mismatches)
// and use BLAST theory / forward approximation
void Anchors::update_score (int idx) {

  assert ((idx >= 0) && (idx < (int) (*this).size()));

  Anchor& anchor = (*this)[idx];

  // compute anchor score as (1 - p_value)
  anchor.score = 1.0 - anchor.p_value ((*this).xseq, (*this).yseq);
  assert ((anchor.score >= 0.0) && (anchor.score <= 1.0));

}

void Anchors::impose_normalized_probability_distribution() {

  // normalization constants
  vector<double> cntx (xlen, 0.);
  vector<double> cnty (ylen, 0.);
  double max_sc = -1.; // maximum score

  // score each anchor according to its p-value
  for (int i = 0; i < (int) (*this).size(); ++i) {

    // update score
    update_score (i);

    Anchor& anchor = (*this)[i];

    // accumulate counts for normalization
    ++cntx[anchor.x];
    ++cnty[anchor.y];
    max_sc = max (max_sc, anchor.score);

  }

  // now "normalize" anchor scores to get a distribution
  // which can be interpreted as a probability distribution:
  // divide by the total number of distinct anchors sharing the x or y coordinate
  for (int i = 0; i < (int) (*this).size(); ++i) {

    Anchor& anchor = (*this)[i];

    assert ((cntx[anchor.x] > 0) && (cnty[anchor.y] > 0));

    // if more than one anchor has a centroid x in sequence X
    if ((cntx[anchor.x] > 1) || (cnty[anchor.y] > 1)) {
      anchor.score /= cntx[anchor.x];
      anchor.score /= cnty[anchor.y];
    }

  }

}

Anchors Cabbage_adapter::get_candidate_anchors() const {

  CTAG(6,ANCHORING) << "Getting candidate anchors for sequence pair '" << xseq.first << "' and '" << yseq.first << "'." << endl;

  Anchors anchors (xseq.second, yseq.second);
  
  // (90,110)  -- (190,210) => 100 -- 200; 0.1
  // (140,160) -- (170,190) => 150 -- 180; 0.2
  // (240,260) -- (290,310) => 250 -- 300; 0.3
  // Because we use a 0-based coordinate system,
  // these anchor the first "different" nucleotides starting a new sequence
  // (rather than the last "same" ending the old sequence).

  Anchor one (make_pair (90, 110), make_pair (190, 210), .1);
  Anchor two (make_pair (140, 160), make_pair (170, 190), .2);
  Anchor three (make_pair (240, 260), make_pair (290, 310), .3);

  anchors.push_back (one);
  anchors.push_back (two);
  anchors.push_back (three);

  if (!anchors.create_spanning_map())
    THROWEXPR ("Degenerate anchors.");

  return anchors;
}

// Wrapper for call_mummer.
Anchors Mummer_adapter::get_candidate_anchors (int minlen /* = ANCHOR_NUC_MINLEN_DEFAULT */) const {

  CTAG(8,ANCHORING) << "Getting candidate anchors for sequence pair '" << xseq.first << "' and '" << yseq.first << "'." << endl;

  Anchors anchors (xseq.second, yseq.second);

  // anchoring on translated sequences in protein space
  if (use_translated) {

    // get translated sequences
    Translated_sequence tr_x (xseq.second);
    Translated_sequence tr_y (yseq.second);
    
    // forward strand for all frame combinations
    Anchors tr_anchors;
    for (int fx = 0; fx < 3; ++fx) {
      for (int fy = 0; fy < 3; ++fy) {

	// get anchors
	tr_anchors = call_mummer (tr_x.forward[fx], tr_y.forward[fy], minlen);

	// map anchor coordinates back to nucleotide sequence
	for (Anchors::iterator anchor = tr_anchors.begin(); anchor != tr_anchors.end(); ++anchor) {
	  (*anchor).xcoords = tr_x.map_interval_to_orig (true, fx, (*anchor).xcoords);
	  (*anchor).ycoords = tr_y.map_interval_to_orig (true, fy, (*anchor).ycoords);
	  (*anchor).update();
	  // store anchor
	  anchors.push_back (*anchor);
	  anchors.update_score ((int) anchors.size() - 1);
	}

      }
    }

    // reverse strand for all frame combinations
    for (int fx = 0; fx < 3; ++fx) {
      for (int fy = 0; fy < 3; ++fy) {

	// get anchors
	tr_anchors = call_mummer (tr_x.reverse[fx], tr_y.reverse[fy], minlen);

	// map anchor coordinates back to nucleotide sequence
	for (Anchors::iterator anchor = tr_anchors.begin(); anchor != tr_anchors.end(); ++anchor) {
	  (*anchor).xcoords = tr_x.map_interval_to_orig (false, fx, (*anchor).xcoords);
	  (*anchor).ycoords = tr_y.map_interval_to_orig (false, fy, (*anchor).ycoords);
	  (*anchor).update();
	  // store anchor
	  anchors.push_back (*anchor);
	  anchors.update_score ((int) anchors.size() - 1);
	}

      }
    }

  }

  // anchoring on nucleotide sequence
  else {
    anchors = call_mummer (xseq.second, yseq.second, minlen);
  }

  return anchors;

}


// I originally wrote this function uses pipes to redirect the child process (mummer) stdout
// to the parent process stdin.  For some inscrutable reason, it only worked the first
// time it was called; subsequent calls had nothing in cin.
// This was very weird; I was saving and restoring the original stdin and stdout, but
// it happened anyways.
// Hence the current way, where I redirect stdout of the child process to a file.
Anchors Mummer_adapter::call_mummer (const Biosequence& xseq, const Biosequence& yseq, int minlen /* = ANCHOR_NUC_MINLEN_DEFAULT */) const {

  // check that MUMmer executable is properly defined;
  // if not, then die
#ifndef MUMMER_EXEC
  THROWEXPR ("MUMmer executable isn't defined; try recompiling and specifying the MUMmer path.");
  // else call MUMmer!
#else

  // get pid of current process for unique filenames
  pid_t curr_pid = getpid();

  // write sequence files to scratch directory
  sstring xfile, yfile, outfile;
  xfile << TMP_DIR << "/" << FILENAME_PREFIX << "_" << curr_pid << "_x.fa";
  yfile << TMP_DIR << "/" << FILENAME_PREFIX << "_" << curr_pid << "_y.fa";
  // X
  ofstream filestream;
  filestream.open (xfile.c_str());
  if (!filestream.is_open())
      THROWEXPR ("Couldn't create file with name '" << xfile << "'.");
  filestream << ">X" << endl;
  filestream << xseq << endl;
  filestream.close();
  // Y
  filestream.open (yfile.c_str());
  if (!filestream.is_open())
      THROWEXPR ("Couldn't create file with name '" << yfile << "'.");
  filestream << ">Y" << endl;
  filestream << yseq << endl;
  filestream.close();

  // create mummer executable string
  // prepare for use with execv()
  // (which requires null-terminated string)
  sstring exec;
  exec << MUMMER_EXEC
       << " -mum -l " << minlen
       << " " << xfile << " " << yfile;
  const vector<sstring> mummer_args = exec.split();
  char* mummer_argv [(int) mummer_args.size() + 1];
  for (int i = 0; i < (int) mummer_args.size(); ++i)
    mummer_argv[i] = (char*) mummer_args[i].c_str();
  mummer_argv[(int) mummer_args.size()] = (char*) 0;
  if (CTAGGING(6,ANCHORING))
    CTAG(6,ANCHORING) << "Calling MUMmer as '" << exec << "'" << endl;
  
  // run mummer
  pid_t mummer_pid;

  // clear cin
  cin.clear();

  // tmp file to hold mummer output
  sstring output_file;
  output_file << TMP_DIR << "/" << FILENAME_PREFIX << "_" << curr_pid << "_output";

  // fork and call mummer
  int mummer_status = 0;
  if ((mummer_pid = fork()) < 0) {  // a negative PID indicates failure
    THROWEXPR ("Couldn't start fork; exiting.");
  }
  else if (mummer_pid == 0) {       // a 0 PID indicates the child process
    freopen (output_file.c_str(), "w", stdout);    // capture stdout (send to file output_file) to store mummer results
    freopen ("/dev/null", "a", stderr);            // capture stderr (send to trash) so that it doesn't mess up our logging
    if (execv (mummer_argv[0], mummer_argv) == -1) // replace child fork with a new process
      THROWEXPR ("Couldn't run MUMmer (execv problem).");
    fclose (stdout);
    fclose (stderr);
  }
  else {                            // a positive PID indicates the parent process
    waitpid (mummer_pid, &mummer_status, 0);  // wait for child process to end
    if (mummer_status)                        // did it work?
      THROWEXPR ("Running MUMmer failed with exit code " << mummer_status << ".");
  }

  // read output_file and parse results to get anchors
  // mummer output format is:
  // >seqname
  //             xpos                         ypos                      match_length
  // (position in reference sequence /t position in query sequence /t length of match)
  // Note that we convert from 1-based (MUMmer's output) to 0-based coordinates here
  Anchors anchors (xseq, yseq);
  ifstream output_stream (output_file.c_str(), ifstream::in);
  sstring line;
  if (CTAGGING(-1,ANCHORING_VERBOSE))
    CL << "MUMmer output:" << endl;
  while (!output_stream.eof()) {
    line.getline (output_stream);
    // log
    if (CTAGGING(-1,ANCHORING_VERBOSE))
      CL << line;
    sstring buffer;
    // skip comments and sequence names
    if (((int) line.length() > 0) && ((line[0] == '#') || (line[0] == '>')))
      continue;
    stringstream ss (line);
    vector<sstring> tokens; // vector to hold whitespace-separated tokens (words)
    while (ss >> buffer)
      tokens.push_back (buffer);

    // now parse tokens into anchors
    if ((int) tokens.size() == 3) {
      int xstart = atoi (tokens[0].c_str()) - 1; // convert from 1-based to 0-based coordinates
      int ystart = atoi (tokens[1].c_str()) - 1;
      int length = atoi (tokens[2].c_str());
      assert (length >= minlen);
      anchors.push_back (Anchor (make_pair (xstart, xstart + length - 1), make_pair (ystart, ystart + length - 1))); // -1 because closed interval
      anchors.update_score ((int) anchors.size() - 1);
    } else if ((int) tokens.size() == 0) {
      continue;
    } else {
      if (CTAGGING(4,ANCHORING))
	CL << "I don't know how to parse MUMmer output line " << line << "; skipping it." << endl;
      continue;
    }
  }

  // clean up temporary files
  if (remove (xfile.c_str()) != 0)
    CTAG(9,ANCHORING) << "Couldn't delete temporary file '" << xfile << "'." << endl;
  if (remove (yfile.c_str()) != 0)
    CTAG(9,ANCHORING) << "Couldn't delete temporary file '" << yfile << "'." << endl;
  if (remove (output_file.c_str()) != 0)
    CTAG(9,ANCHORING) << "Couldn't delete temporary file '" << output_file << "'." << endl;

  return anchors;

#endif /* MUMMER_EXEC */

}


const vector<Anchors > Anchor_resolver::get_resolved_anchors (int minlen /* = ANCHOR_NUC_MINLEN_DEFAULT */, int max_join_distance /* = 0 */, bool use_translated /* false */,
							      int num_refinement_steps /* = 0 */,
							      bool output_for_gui /* = false */, sstring gui_prefix /* = "" */) const {

  // store all candidate anchors for later recovery
  vector<Anchors > candidate_anchors_list (seq_pairs.size());

  // This proceeds as:
  // - get candidate anchors for all sequence pairs we're considering
  // - create and store Post_probs objects for each sequence pair
  // - create "reduced" sequences, where a reduced sequence is obtained from
  //    the original sequence by taking only positions corresponding to the
  //    centroids of candidate anchors
  // - perform anchor annealing on the reduced sequences
  // - map the resolved anchors back to the original sequence coordinates

  // information to build reduced sequences:
  //  set of positions within the sequence which correspond to candidate anchors
  vector<set<int, less<int> > > anchored_positions (num_seqs);

  // get list of candidate anchors
  // list of Post_probs for each sequence pair
  vector<Post_probs > post_probs_list (seq_pairs.size());
  for (int cnt = 0; cnt < (int) seq_pairs.size(); ++cnt) {

    // get sequence indices for this sequence pair
    int i = seq_pairs[cnt].first;
    int j = seq_pairs[cnt].second;

    Named_seq xseq = named_seqs[i];
    Named_seq yseq = named_seqs[j];

    // get candidate anchors
    // find in protein space if requested
    Mummer_adapter mummer_adapter (xseq, yseq, use_translated);
    candidate_anchors_list[cnt] = mummer_adapter.get_candidate_anchors (minlen); // this stores xlen and ylen like we need

    // resolve parallel anchors:
    // remove degenerate anchors, merge overlapping anchors and concatenate adjacent anchors if requested
    // essential if using translated anchors
    if (!candidate_anchors_list[cnt].resolve_parallel (max_join_distance))
      THROWEXPR ("Couldn't resolve parallel anchors.");

    // record the centroids of the candidate anchors to later build the reduced sequences
    for (Anchors::iterator anchor = candidate_anchors_list[cnt].begin(); anchor != candidate_anchors_list[cnt].end(); ++anchor) {
      anchored_positions[i].insert ((*anchor).x);
      anchored_positions[j].insert ((*anchor).y);
    }
    
    // convert score distribution over anchors to a normalized probability distribution
    candidate_anchors_list[cnt].impose_normalized_probability_distribution();

    // convert candidate anchors to Post_probs format
    post_probs_list[cnt] = candidate_anchors_list[cnt].convert_to_post_probs();

    // log candidate anchors
    if (CTAGGING(4,ANCHORING)) {
      CL << "Sequences '" << xseq.first << "' and '" << yseq.first << "' have candidate anchors:" << endl;
      candidate_anchors_list[cnt].show (CL);
    }

    // log progress
    int num_anchors = (int) candidate_anchors_list[cnt].size();
    double percent_done = 100.0 * (cnt+1) / (int) seq_pairs.size();
    CTAG(7,ANCHORING) << "Found " << num_anchors << " candidate anchors for sequence pair '" << xseq.first << "' and '" << yseq.first << "'; "
		      << floor (percent_done + 0.5) << "% (" << cnt+1 << "/" << (int) seq_pairs.size() << ") complete."
		      << endl;

  }

  // create reduced_seq_db to hold actual reduced sequences
  FASTA_sequence_database reduced_seq_db;
  for (int i = 0; i < (int) seq_db.size(); ++i) {
    Named_profile np = *seq_db.index.profile[i];
    sstring name = np.name;
    Biosequence seq ((int) anchored_positions[i].size(), 'R'); // R for Rob!
    reduced_seq_db.add_seq (name, seq);
  }

  // create map from positions in "reduced" sequences to positions in actual sequences
  // note that the anchor positions in anchored_positions[i] are already sorted because it's a set
  vector<map<int, int> > reduced_position_map (num_seqs);            // map reduced -> original
  vector<map<int, int> > reduced_position_reverse_map (num_seqs);    // map original -> reduced
  for (int i = 0; i < num_seqs; ++i) {
    int ii = 0;
    for (set<int, less<int> >::iterator x = anchored_positions[i].begin(); x != anchored_positions[i].end(); ++x, ++ii) { // ii is the position within the reduced sequence
      reduced_position_map[i].insert (make_pair (ii, *x));                                                                // x is the position within the original sequence
      reduced_position_reverse_map[i].insert (make_pair (*x, ii));
    }
  }

  // store sparse matrices on reduced sequences for anchor annealing
  SafeVector<SafeVector<SparseMatrix*> > sparse_matrices (num_seqs, SafeVector<SparseMatrix*> (num_seqs, NULL));
  for (int cnt = 0; cnt < (int) seq_pairs.size(); ++cnt) {

    // get sequence indices for this sequence pair
    int i = seq_pairs[cnt].first;
    int j = seq_pairs[cnt].second;

    // map the original sequence positions to the new reduced ones
    for (Post_probs::iterator post = post_probs_list[cnt].begin(); post != post_probs_list[cnt].end(); ++post) {
      (*post).x = reduced_position_reverse_map[i][(*post).x];
      (*post).y = reduced_position_reverse_map[j][(*post).y];
    }

    // if reduced seqs are length 0, then leave null
    if ((anchored_positions[i].size() == 0) || (anchored_positions[j].size() == 0))
      continue;

    // else create corresponding sparse matrix and store transpose
    sparse_matrices[i][j] = new SparseMatrix ((int) anchored_positions[i].size(), (int) anchored_positions[j].size(), post_probs_list[cnt]);
    sparse_matrices[j][i] = sparse_matrices[i][j]->ComputeTranspose();

  }

  // now resolve anchors
  CTAG(9,ANCHORING) << "Performing anchor annealing to resolve anchors." << endl;

  // do anchor annealing
  // It's important to perform use gap-factor 0;
  // otherwise the result will depend heavily on how we scale the scores for the HSPs.
  // This way will give the maximal set (well, a greedy version thereof) of consistent anchors.
  Alignment_DAG dag (reduced_seq_db);
  dag.anneal (sparse_matrices,
	      false,                    // use_tgf = false
	      0, true, 0,               // gap_factor = 0, enable_dynamic_weights = true, edge_weight_threshold = 0
	      num_refinement_steps,
	      false, false, "", false); // show_intermediates = false, output_for_gui = false, gui_prefix = "", write_mfa = false
  dag.dfs_topological_sort();  // this isn't really necessary but it does force removal of dead columns, which is nice

  // convert the annealed alignment into a set of pairwise anchors
  // initialize them with sequence lengths for score calculation
  vector<Anchors > resolved_anchors_list;
  for (int cnt = 0; cnt < (int) seq_pairs.size(); ++cnt)
    resolved_anchors_list.push_back (Anchors (named_seqs[seq_pairs[cnt].first].second, named_seqs[seq_pairs[cnt].second].second));

  // we need a mapping from sequence pairs to the corresponding index in seq_pairs
  // -1 means not present; otherwise is the index 
  map<pair<int, int>, int> seq_pair_lookup;
  for (int cnt = 0; cnt < (int) seq_pairs.size(); ++cnt)
    seq_pair_lookup.insert (make_pair (make_pair (seq_pairs[cnt].first, seq_pairs[cnt].second), cnt));

  // loop over columns of the alignment,
  // interpreting aligned characters as constituting a resolved anchor

  // don't store an anchor more than once:
  // candidate_anchors_added[cnt][a] = true indicates that candidate_anchors_list[cnt][a]
  // has already been added as a resolved anchor
  vector<vector<bool> > candidate_anchors_added (candidate_anchors_list.size(), vector<bool> ());
  for (int cnt = 0; cnt < (int) candidate_anchors_list.size(); ++cnt)
    candidate_anchors_added[cnt].assign (candidate_anchors_list[cnt].size(), false);

  // now loop over columns of the DAG to look for aligned positions
  const vector<Column*>& columns = dag.get_columns();
  for (vector<Column*>::const_iterator col = columns.begin(); col != columns.end(); ++col) {
    
    // there shouldn't be any dead columns here
    assert (!(*col)->is_dead());

    const Seq_pos_map seq_pos_map = (*col)->get_seq_pos_map();

    // if no aligned positions, continue on to the next column
    if ((int) seq_pos_map.size() < 2)
      continue;

    // create a pairwise anchor for each pair of aligned characters
    for (Seq_pos_map::const_iterator seq_pos1 = seq_pos_map.begin(); seq_pos1 != seq_pos_map.end(); ++seq_pos1) {
      for (Seq_pos_map::const_iterator seq_pos2 = seq_pos_map.begin(); seq_pos2 != seq_pos_map.end(); ++seq_pos2) {

	// sequence indices
	int i = (*seq_pos1).first;
	int j = (*seq_pos2).first;
	assert ((i >= 0) && (i < num_seqs) && (j >= 0) && (j < num_seqs));

	// require i < j to prevent duplicates
	if (i >= j)
	  continue;

	// make sure that the sequence pair (i, j) is in the list seq_pairs of sequence pairs to process;
	// if not, then continue on to the next pair
	if (seq_pair_lookup.find (make_pair (i, j)) == seq_pair_lookup.end())
	  continue;
	int cnt = seq_pair_lookup[make_pair (i, j)];

	int x = (reduced_position_map[i])[(*seq_pos1).second]; // map from positions within the reduced sequences to the original sequences
	int y = (reduced_position_map[j])[(*seq_pos2).second]; //     (*seq_pos1).second   ->     reduced_position_map[j][(*seq_pos1).second]
	assert ((x >= 0) && (x < seq_db.get_seq (i).size()) && (y >= 0) && (y < seq_db.get_seq (j).size()));

	// here "transitive anchoring" comes into play:
	// If it's a "transitive anchor" then we won't have information stored for it
	// (ie no entry in candidate_anchors[cnt]), but we don't want to discard the transitive information either.
	// We therefore should do a lookup to see if a candidate anchor (x,y) exists for seq. pair cnt;
	// if not, then just create an anchor of length one with midpoints (x,y) and store it.
	int candidate_index = candidate_anchors_list[cnt].exists_spanning_anchor (x, y);
	if (candidate_index > -1) {                                // if there is a spanning candidate anchor
	  if (!candidate_anchors_added[cnt][candidate_index]) {    // if it hasn't already been added, then add it
	    resolved_anchors_list[cnt].push_back (candidate_anchors_list[cnt].get_spanning_anchor (x, y));
	    candidate_anchors_added[cnt][candidate_index] = true;
	  } else                                                   // else we've already added it, so just continue
	    continue;
	} else {                                                   // if there is no spanning candidate anchor
	  resolved_anchors_list[cnt].push_back (Anchor (make_pair (x, x), make_pair (y, y)));
	  resolved_anchors_list[cnt].update_score ((int) resolved_anchors_list[cnt].size() - 1);
	}

      }
    }

  }

  // log resolved anchors
  if(CTAGGING(4,ANCHORING)) {
    for (int cnt = 0; cnt < (int) resolved_anchors_list.size(); ++cnt) {
      CL << "Resolved anchors after anchor annealing for '" << named_seqs[seq_pairs[cnt].first].first << "' and '" << named_seqs[seq_pairs[cnt].second].first << "':" << endl;
      resolved_anchors_list[cnt].show (CL);
    }
  }

  // resolve adjacent parallel anchors:
  // because we have already resolved candidate parallel anchors before anchor annealing,
  // this should be relevant only for catching adjacent parallel anchors which arise due to transitive anchoring
  // also sort lexically
  for (int cnt = 0; cnt < (int) resolved_anchors_list.size(); ++cnt) {
    if (!resolved_anchors_list[cnt].resolve_parallel (max_join_distance))
      THROWEXPR ("Couldn't resolve parallel anchors.");
    resolved_anchors_list[cnt].remove_overlaps (use_translated ? 3 * minlen : minlen); // remove pruned anchors which are shorter than minlen
  }

  // debugging
  if (CTAGGING(-1,ANCHORING_VERBOSE)) {
    dag.get_stockholm().write_Stockholm (CL);
  }

  // log resolved anchors
  if(CTAGGING(4,ANCHORING)) {
    for (int cnt = 0; cnt < (int) resolved_anchors_list.size(); ++cnt) {
      CL << "Resolved anchors for '" << named_seqs[seq_pairs[cnt].first].first << "' and '" << named_seqs[seq_pairs[cnt].second].first << "':" << endl;
      resolved_anchors_list[cnt].show (CL);
    }
  }

  // write GUI output if requested
  if (output_for_gui) {
    sstring gui_filename;
    gui_filename << gui_prefix << GUI_FILENAME_ANCHORS_SUFFIX;
    ofstream gui_file;
    gui_file.open (gui_filename.c_str());
    if (!gui_file.is_open())
      THROWEXPR ("Couldn't create file with name '" << gui_filename << "'.");
    for (int cnt = 0; cnt < (int) resolved_anchors_list.size(); ++cnt) {
      gui_file << "; Resolved anchors after concatenation for '" << named_seqs[seq_pairs[cnt].first].first << "' and '" << named_seqs[seq_pairs[cnt].second].first << "'." << endl
	       << "; Format is " << endl
	       << ";   (0 ~ 1) == [1,6] ~ [3,8] => 0.9" << endl
	       << ";   meaning that sequences 0 and 1 have an ungapped anchor " << endl
	       << ";   which spans [1,6] in sequence 0 and [3,8] in sequence 1" << endl
	       << ";   and has a score of 0.9." << endl
	       << "; sequence is 0-based and position is 0-based" << endl
	       << endl;
      resolved_anchors_list[cnt].write_gui_output (gui_file, seq_pairs[cnt].first, seq_pairs[cnt].second);
      gui_file << endl;
    }
    gui_file.close();
    CTAG(9,ANCHORING) << "Created GUI output file '" << gui_filename << "'" << endl;
  }

  // impose normalized probability distribution
  for (int cnt = 0; cnt < (int) resolved_anchors_list.size(); ++cnt)
    resolved_anchors_list[cnt].impose_normalized_probability_distribution();

  return resolved_anchors_list;
}
