"""Check an extracted copy without Git, network access or third-party packages."""
import csv
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
manifest = ROOT / 'provenance/manifest.csv'


def main():
    count = 0
    bad = []
    with manifest.open(newline='') as f:
        for row in csv.DictReader(f):
            path = ROOT / row['file']
            if not path.is_file():
                bad.append('Missing file ' + row['file'])
            else:
                data = path.read_bytes()
                if len(data) != int(row['bytes']) or hashlib.sha256(data).hexdigest() != row['sha256']:
                    bad.append('Changed file ' + row['file'])
            count += 1
    if bad or not count:
        sys.exit('\n'.join(bad) or 'Empty manifest')
    print(f'All {count} listed files matched.')


if __name__ == '__main__':
    main()
