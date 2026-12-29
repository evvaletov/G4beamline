#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Make a separate checkout with the 3.08 or April 2023 sector field routine.

Run from a full clone. All other source files, including the Geant4 interface
and the tests, stay at the same revision. The caller's checkout is untouched.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BASE = '9759bbff3d9b608198d528ba8b1b2e303d760dd8'
SECTOR = 'g4bl/BLCMDgenericsectorbend.cc'
DIGEST = {
    '3.08': 'f07a2b96930e45171c5ee4a35e3375ad82fa5cee4a27de137ceeeef440b8527a',
    '2023': '719658defb3eea4b47ac54953b8be5f74bc26b5149b728e470588fcb49340330',
}


def source(version):
    data = subprocess.check_output(['git', '-C', ROOT, 'show', BASE + ':' + SECTOR])
    if version == '2023':
        # Retain the whitespace of the archived file to verify identity.
        old = b'(fabs(local[0])<fieldInnerRadius ||fabs(local[0])>fieldOuterRadius)) return;'
        new = (old.replace(b'fabs(local[0])', b'-local[0]') + b'\n        \n'
               b'        if(local[2]<= 0 && local[0]>= 0) return; ')
        data = data.replace(old, new)
    if hashlib.sha256(data).hexdigest() != DIGEST[version]:
        raise ValueError('The reference does not match the archived source')
    return data


def prepare(path, version):
    path = path.resolve()
    if path.exists() or path.is_symlink() or ROOT in path.parents:
        raise ValueError('Choose a new directory outside the working tree')
    data = source(version)
    commit = subprocess.check_output(['git', '-C', ROOT, 'rev-parse', 'HEAD'], text=True).strip()
    subprocess.run(['git', 'clone', '--quiet', '--no-hardlinks', '--no-checkout', ROOT, path], check=True)
    subprocess.run(['git', '-C', path, 'checkout', '--quiet', '--detach', commit], check=True)
    (path / SECTOR).write_bytes(data)
    print(f'{commit} with {version} sector routine, SHA-256 {DIGEST[version]}')
    print(f'Source directory {path}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('version', choices=DIGEST)
    p.add_argument('path', type=Path)
    args = p.parse_args()
    prepare(args.path, args.version)
