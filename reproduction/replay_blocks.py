"""Optional rerun for holders of the unmasked 2008 examples listed in sources.csv."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import subprocess

from examples import ROOT, decisions


def records(path, expected_hash=None):
    raw = path.read_bytes()
    if expected_hash and sha256(raw).hexdigest() != expected_hash:
        raise ValueError(f'Unexpected source file {path.name}')
    records = {}
    for item in raw.decode().strip().split('>')[1:]:
        key, *lines = item.splitlines()
        key = key.split()[0].lower()
        if key in records:
            raise ValueError(f'Duplicate label {key}')
        records[key] = ''.join(lines)
    return records


def run(src):
    with (ROOT / 'provenance/sources.csv').open() as f:
        hashes = {r['file']: r['sha256'] for r in csv.DictReader(f)}
    print('block,refinement,identical_alignment,changed_decisions,total_decisions')
    with TemporaryDirectory() as tmp:
        for name in ('1gdoA', 'gal4'):
            source = name + '.fsa'
            original = records(src / source, hashes[source])
            # Keep the order and case of the archived input, but remove all gaps.
            path = Path(tmp) / 'input.fa'
            path.write_text(''.join('>' + k + '\n' + v.replace('-', '') + '\n'
                                    for k, v in original.items()))
            for steps, suffix in [('0', ''), ('-1', '.refined')]:
                key = source + suffix
                target = records(src / key, hashes[key])
                output = Path(tmp) / 'output.fa'
                with output.open('wb') as f:
                    subprocess.run([ROOT / 'build/legacy/fsa', '--refinement', steps, path],
                                   stdout=f, check=True, timeout=240)
                actual = records(output)
                def sequence(a):
                    return {i: v.replace('-', '').upper() for i, v in a.items()}
                if not (sequence(original) == sequence(target) == sequence(actual)):
                    raise ValueError('Ungapped sequences differ')
                old, new = decisions(target), decisions(actual)
                identical = {i:v.upper() for i,v in target.items()} == {i:v.upper() for i,v in actual.items()}
                print(f'{name},{steps},{identical},{sum(old[k] != new[k] for k in old)},{len(old)}')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    run(parser.parse_args().directory)
