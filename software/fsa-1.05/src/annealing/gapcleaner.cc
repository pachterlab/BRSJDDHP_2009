
/*
 *  This file is part of FSA, a sequence alignment algorithm.
 *  Source code in this file was written by Robert Bradley.
 */

#include "seq/biosequence.h"
#include "seq/stockholm.h"

#include "annealing/alignment_DAG.h"

int main (int argc, char** argv)
{
  INIT_OPTS_LIST (opts, argc, argv, 1, "[options] <Stockholm alignment>", "Find parsimonious indel structure.");
  
  try {
    if (!opts.parse()) { CLOGERR << opts.short_help(); exit(1); }
  }
  catch (const Dart_exception& e) {
    CLOGERR << opts.short_help();
    CLOGERR << e.what();
    exit(1);
  }

  try {

    CLOG(4) <<"Loading alignments.\n";
    const sstring filename = opts.args[0];
    
    Stockholm stock;
    FASTA_sequence_database seq_db;

    ifstream file (filename.c_str());
    if (!file) THROWEXPR (filename << ": File not found.");
    if (Named_profile::detect_FASTA (file))
      THROWEXPR ("Multi-FASTA format not implemented yet.");
    stock.read_Stockholm (file, seq_db);
    file.close();
    
    // perform greedy DFS decomposition
    Alignment_DAG dag (seq_db, stock);
    dag.get_stockholm (true).write_Stockholm (cout);

  }

  catch (const Dart_exception& e) {

    cerr << e.what();
    exit(1);

  }

  return 0;
}
