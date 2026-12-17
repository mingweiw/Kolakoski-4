#!/usr/bin/env python3
"""Rejoin all saved complete aligned job intervals. Keep partial data separate."""
from pathlib import Path

from join_aligned import join, prefix, unpack, FIELDS
from verify import size, table

DATA=Path(__file__).resolve().parent/'data'


def run():
    source=DATA/'aligned.csv'
    complete=table(source)
    lines=source.read_text().splitlines()
    assert lines[0]==FIELDS
    old=None
    for n in (32,33):
        parts=list(unpack((DATA/f'aligned_jobs{n}.csv').read_text().splitlines()))
        assert parts and all(r['N']==n for r in parts)
        job,block=join(parts,old,progress=True)
        last=block*size(n//2)
        assert last<=size(n)
        print('N',n,'through job',job-1,'next block',block,'checked sites',last)
        if last==size(n):
            assert n in complete
            out=join(parts,old)
            assert out[1]==next(v for v in lines if v.startswith(f'{n},'))
            old=prefix(out)
        else:
            assert n==33 and n not in complete
            assert job<524288
            print('Resume with --after-even from job',job,'through 524288 exclusive.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    run()
