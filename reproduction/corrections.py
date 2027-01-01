"""Check the comparisons and the mathematical examples in the correction note."""
import csv
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit('Run without -O so all assertions are checked.')


def tables():
    # Start with the journal transcription, including the two option columns in Table 8.
    with (ROOT / 'data/journal.csv').open(newline='') as f:
        rows = {(int(a), int(b)): cols for a, b, *cols in list(csv.reader(f))[1:]}

    def get(table, method, dataset):
        header = rows[table, 1]
        j = header.index(dataset)
        i = 2 if (table, j) == (8, 3) else 0
        hits = [r[j] for (t, k), r in rows.items() if t == table and k > 2
                and r[i].replace('–', '--') == method]
        assert len(hits) == 1, (table, method, dataset, hits)
        return tuple(map(Q, hits[0].split('/')))

    def best(table, dataset, metric):
        j = rows[table, 1].index(dataset)
        values = [(r[0], Q(r[j].split('/')[metric])) for (t, k), r in rows.items()
                  if t == table and k > 2 and '/' in r[j]]
        return {name for name, v in values if v == max(val for _, val in values)}

    assert [best(3, panel, 1) for panel in rows[3, 1][1:4]] == [
        {'Pecan'}, {'DIALIGN-TX'}, {'Pecan'}]
    assert get(3, 'DIALIGN-TX', 'DAWG')[1] == Q(51, 100)
    assert get(3, 'Pecan', 'DAWG')[1] == Q(48, 100)
    for panel in rows[2, 1][1:3]:
        assert best(2, panel, 2) == {'FSA'}
    assert get(2, 'ProbConsRNA', 'BRAliBase 2.1')[0] == Q(91, 100)
    assert get(2, 'FSA', 'BRAliBase 2.1')[0] == Q(90, 100)
    assert get(2, 'MAFFT', 'Consan mix80')[0] == get(2, 'FSA', 'Consan mix80')[0] == Q(77, 100)
    print('Table 3 sensitivity leaders: Pecan, DIALIGN-TX, Pecan.')
    print('Learning on minus off in percentage points (accuracy, sensitivity, precision)')
    observed = []
    for table, panel, on, off in [
        *((7, name, '(default)', '--nolearn') for name in rows[7, 1][1:4]),
        (8, 'BRAliBase 2.1', '(default)', '--nolearn'),
        (8, 'Consan mix80', '--fast', '--nolearn --fast'),
    ]:
        change = tuple(100 * (a - b) for a, b in zip(get(table, on, panel), get(table, off, panel)))
        observed.append(change)
        print(f'{panel:20}', *(f'{int(n):+3}' for n in change))
    assert [x[0] for x in observed] == [-1, 0, 3, -1, 0]
    assert sum(x[2] > 0 for x in observed) == 4
    panel = 'Blanchette et al.'
    first = get(3, 'FSA (--exonerate)', panel)
    second = get(9, '--exonerate', panel)
    tba = get(3, 'TBA', panel)
    assert first == (Q(86,100), Q(82,100), Q(93,100))
    assert second == (Q(83,100), Q(77,100), Q(94,100))
    assert second[1] < tba[1] < first[1]
    print('FSA sensitivity in Tables 3 and 9, with TBA for comparison:',
          *(f'{float(v[1]):.2f}' for v in (first, second, tba)))


def order_example():
    # Each letter is a column identifier. Gaps may move, but no match can change.
    path = ROOT / 'reproduction/gaps.fa'
    initial = path.read_text().splitlines()[1::2]
    observed = subprocess.check_output([ROOT / 'build/gapcleaner', path], text=True)
    assert observed.splitlines() == path.read_text().splitlines()
    occupied = [s.replace('-', '') for s in initial]
    assert occupied == ['LACR', 'LBCR', 'LBDR']
    def layout(order):
        return [''.join(c if c in row else '-' for c in order) for row in occupied]
    def cost(order):
        return sum(len(re.findall('-+', s)) for s in layout(order))
    valid = [''.join(p) for p in permutations('LABCDR')
             if [s.replace('-', '') for s in layout(p)] == occupied]
    assert len(valid) == 5 and layout('LABCDR') == initial
    assert cost('LABCDR') == 6 and min(map(cost, valid)) == cost('LBDACR') == 3
    print('Gap openings over all legal orders:', ', '.join(f'{p} = {cost(p)}' for p in valid))


def weights():
    # Probabilities of the three partitions ABC, AB|C, and A|BC.
    abc, ab, bc = Q(60,100), Q(25,100), Q(15,100)
    assert abc + ab + bc == 1
    def ratio(p):
        return p / (1 - p)
    ac, b_c = abc, abc + bc
    assert ratio(abc + ab) > ratio(b_c) > ratio(ac)
    merged = (ac + b_c) / ((1 - ac) + (1 - b_c))
    assert ratio(ac) == Q(3,2) < merged == Q(27,13) < ratio(b_c) == 3
    print(f'Edge weights AC and BC: {ratio(ac)}, {ratio(b_c)}. After merging A and B: {merged}.')


if __name__ == '__main__':
    tables()
    order_example()
    weights()
