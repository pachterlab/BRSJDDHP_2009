# Software record

The archived FSA 1.05 source tree is limited to the command-line build, including the original GPL notices. GUI dependencies, including Java Media Framework, are excluded. Run sh software/test.sh from a clean checkout, followed by python3 reproduction/check.py --binary. The latter checks the masked historical examples with the rebuilt scorer. The masks replace residues by X after matching sequence IDs and checking identical ungapped inputs. The three compatibility edits are in compat.patch.
