"""Run the three examples distributed with FSA 1.15.9 and score the alignments."""
import argparse
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
DIGEST = 'c3a845122e08f5e3c0fb96ef5133270a386c4ac6198856fc56aa2a796c0a6377'


def fasta(text):
    rows = {}
    for rec in text.strip().split('>')[1:]:
        title, *seq = rec.splitlines()
        name = title.split()[0]
        if name in rows or not seq:
            raise ValueError(f'Invalid record {name}')
        rows[name] = ''.join(seq).upper().replace('.', '-')
    return rows


def decisions(rows):
    """For each ordered pair of rows, record each residue's partner or a gap."""
    if len(set(map(len, rows.values()))) != 1:
        raise ValueError('Unequal aligned lengths')
    answer = {}
    for a, b in combinations(sorted(rows), 2):
        i = j = 0
        for x, y in zip(rows[a], rows[b]):
            i += (x != '-')
            j += (y != '-')
            if x != '-':
                answer[a, i, b] = j if y != '-' else None
            if y != '-':
                answer[b, j, a] = i if x != '-' else None
    return answer


def run(archive, modern, historical):
    if sha256(archive.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Expected the Debian FSA 1.15.9+dfsg source archive')
    with tarfile.open(archive, 'r:xz') as tar, tempfile.TemporaryDirectory() as tmp:
        print('version,example,rows,identical_alignment,changed_decisions,total_decisions,archived_accuracy,rerun_accuracy')
        for name in ('RV12.BBS12030', 'tRNA.aln1', 'U5.aln1'):
            def read(suffix):
                return tar.extractfile(f'fsa-1.15.9/examples/{name}.{suffix}').read().decode()
            src = Path(tmp) / (name + '.fasta')
            src.write_text(read('fasta'))
            raw = fasta(src.read_text())
            # The options are specified in examples/README inside this distribution.
            for version, binary in (('1.05', historical), ('1.15.9', modern)):
                output = subprocess.check_output([binary, '--noindel2', '--refinement', '0', src],
                                                 text=True, timeout=120)
                alignments = (fasta(read('reference.mfa')), fasta(read('mfa')), fasta(output))
                for rows in alignments:
                    if {k: v.replace('-', '') for k, v in rows.items()} != raw:
                        raise ValueError(f'Input or label mismatch in {name}')
                ref, old, new = map(decisions, alignments)
                def correct(obs):
                    return sum(ref[k] == obs[k] for k in ref) / len(ref)
                changed = sum(old[k] != new[k] for k in ref)
                print(f'{version},{name},{len(raw)},{alignments[1] == alignments[2]},{changed},{len(ref)},{correct(old):.8f},{correct(new):.8f}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--binary', type=Path, default=ROOT / 'build/fsa')
    args = parser.parse_args()
    run(args.archive, args.binary.resolve(), ROOT / 'build/legacy/fsa')
