"""Smoke test the single-process CLI. Uses only synthetic sequences."""
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
BINARY = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / 'build/fsa'


def run(*args):
    proc = subprocess.run([BINARY, *args], capture_output=True, text=True, timeout=45)
    if proc.returncode:
        raise SystemExit(proc.stderr or f'FSA exited with {proc.returncode}')
    return proc.stdout


def parse(text):
    records = {}
    for chunk in text.strip().split('>')[1:]:
        name, *lines = chunk.splitlines()
        if name in records or not lines:
            raise ValueError('Expected unique, nonempty FASTA records')
        records[name] = ''.join(lines).upper()
    return records


def main():
    if 'FSA 1.15.9' not in run('--version'):
        raise ValueError('Unexpected executable version')
    expected = parse((ROOT / 'reproduction/expected.fa').read_text())
    if parse(run(ROOT / 'reproduction/toy.fa')) != expected:
        raise ValueError('The protein example differs from the expected alignment')
    with tempfile.TemporaryDirectory() as tmp:
        # Three short synthetic strings with one unambiguous gap.
        for suffix in ('T', 'U'):
            template = ('ACC' + suffix + 'GC' + suffix + 'AA' + suffix + 'GCGACC')
            rows = {'a': template, 'b': template[:5] + '-' + template[6:], 'c': template}
            path = Path(tmp) / 'test.fa'
            path.write_text(''.join(f'>{k}\n{row.replace("-", "")}\n' for k, row in rows.items()))
            if parse(run(path)) != rows:
                raise ValueError(f'Unexpected alignment for {template}')
    print('FSA 1.15.9 matched the protein, DNA and RNA examples.')


if __name__ == '__main__':
    main()
