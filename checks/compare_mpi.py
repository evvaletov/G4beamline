#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Compare all particle records of upstream test097, ignoring only row order."""
import argparse
from collections import Counter
import math
from pathlib import Path
from common import HERE, launch, values


def records(directory, ranks):
    test = (HERE.parent / 'test' / 'test097').read_text()
    deck = test.split('=file test097.in', 1)[1].split('=run g4bl test097.in', 1)[0]
    path = directory / f'ranks-{ranks}'
    path.mkdir()
    (path / 'test097.in').write_text(deck.strip()+'\n')
    launch(path, 'test097.in', ranks=ranks)
    rows = values(path / 'test097.det.txt')
    if not rows or any(len(r) != 12 or not all(map(math.isfinite, r)) for r in rows):
        raise ValueError(f'Missing or invalid data in {path}')
    print(f'{ranks or "serial"}  {len(rows)} records')
    return Counter(map(tuple, rows))


def compare(directory, ranks):
    directory.mkdir(parents=True)
    serial = records(directory, 0)
    parallel = records(directory, ranks)
    print(f'Unmatched rows  serial {sum((serial-parallel).values())}, '
          f'MPI {sum((parallel-serial).values())}')
    if serial != parallel:
        raise ValueError('The files differ at the precision of ASCII output')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--ranks', type=int, default=4)
    args = p.parse_args()
    if args.ranks < 2:
        p.error('Use at least two MPI ranks')
    compare(args.output, args.ranks)
