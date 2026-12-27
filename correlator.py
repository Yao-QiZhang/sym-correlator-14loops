#!/usr/bin/env python3
"""Read signed planar f-graphs with exact coefficients."""
import argparse
import csv
from itertools import islice
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from archive import Archive, ROOT
from catalogue import graphs
from graph_ops import check, positive, word


def as_wl(g,e,c):
    def edges(p):
        return '{'+','.join('{%d,%d}'%(i+1,j+1) for i,j in p)+'}'
    return '{'+str(c)+','+edges(positive(g))+','+edges(e)+'}'


def export(a,db):
    if a.limit<0:
        raise ValueError('invalid limit')
    seq = graphs(db,a.loop,a.sector,a.mu,include_zero=a.include_zero,start=a.start,stop=a.stop)
    if a.format=='tsv':
        print('coefficient\tpositive\tnumerator')
    for g,e,c in islice(seq,a.limit or None):
        check(g,e)
        if a.format=='wl':
            print(as_wl(g,e,c))
        else:
            print(c,word(positive(g)),word(e),sep='\t')


def frame_list(db,loop,sector='wheels',include_zero=False):
    """Stream offsets for the independent C++ reader. No scratch graph files."""
    if loop==12:
        keys = [(0,'L12/coefficients')]
    elif loop==13 and sector=='direct':
        keys = [(1,'L13/coefficients')]
    else:
        keys = [(0,'L12/coefficients')]
        if loop==14:
            keys.append((1,'L13/coefficients'))
    if include_zero:
        if loop==14:
            raise ValueError('loop 14 contains nonzero terms only')
        keys.append((2,f'L{loop}/'+('squares' if sector=='wheels' else 'supports')))
    for tag,key in keys:
        for pos,size in zip(db.offsets[key],db.entries[key]['frames'],strict=True):
            yield f'{tag} {pos} {size}\n'


def compile_reader(exe):
    cmd = [os.getenv('CXX','c++'),'-O3','-std=c++17','-pthread']
    for loc in ['/usr/local','/opt/homebrew']:
        if (Path(loc)/'include/zstd.h').exists():
            cmd += ['-I'+loc+'/include','-L'+loc+'/lib']
    subprocess.run(cmd+[ROOT/'square.cpp','-lzstd','-o',exe],check=True)


def bulk(db,a):
    if not 1<=a.jobs<=64 or not a.count and a.jobs!=1:
        raise ValueError('use one job for ordered TSV output or --count with 1 to 64 jobs')
    parts = ''.join(frame_list(db,a.loop,include_zero=a.include_zero))
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'square'
        compile_reader(exe)
        subprocess.run([exe,db.path,str(a.loop+4),str(a.jobs),str(int(a.include_zero)),
                        str(int(not a.count)),str(a.mu if a.mu is not None else -1)],
                       input=parts,text=True,check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(required=True,dest='action')
    sub.add_parser('info',help='storage by loop order')
    sub.add_parser('list',help='graph and coefficient streams')
    verify = sub.add_parser('verify',help='check archive integrity')
    verify.add_argument('--file',help='one member from list')
    exp = sub.add_parser('export',help='read a prefix of signed graph orbits')
    exp.add_argument('loop',type=int,choices=range(1,15))
    exp.add_argument('--sector',choices=['all','direct','wheels'],default='all')
    exp.add_argument('--limit',type=int,default=10,help='default 10, use 0 for all')
    exp.add_argument('--format',choices=['tsv','wl'],default='tsv')
    exp.add_argument('--start',type=int,default=0,help='first L14 palette support, zero-based')
    exp.add_argument('--stop',type=int,help='last L14 palette support, exclusive')
    sq = sub.add_parser('sq',help='bulk SQ reconstruction using C++17 and libzstd')
    sq.add_argument('loop',type=int,choices=[13,14])
    sq.add_argument('--count',action='store_true',help='tabulate instead of writing all terms')
    sq.add_argument('--jobs',type=int,default=1,help='parallel workers in count mode')
    for parser in [exp,sq]:
        parser.add_argument('--include-zero',action='store_true',help='include zero coefficients through loop 13')
        parser.add_argument('--mu',type=int,choices=range(13),help='numerator degree with repetitions')
    h = sub.add_parser('histogram',help='labelled coefficient distribution, one count per orbit')
    h.add_argument('loop',type=int,choices=range(1,15))
    a = p.parse_args()
    if a.action=='histogram':
        name = 'L'+str(a.loop)
        with (ROOT/'table_ii.tsv').open() as f:
            print('coefficient',name,sep='\t')
            for row in csv.DictReader(f,delimiter='\t'):
                if row[name] not in ('NA','0') or row['coefficient']=='0' and row[name]=='0':
                    print(row['coefficient'],row[name],sep='\t')
        return
    db = Archive()
    if a.action=='list':
        for key,e in db.entries.items():
            print(key,sum(e['frames']),sep='\t')
    elif a.action=='info':
        print('Archive bytes',db.path.stat().st_size)
        for loop in range(1,15):
            entries = [v for k,v in db.entries.items() if k.startswith(f'L{loop}/')]
            print(f'L{loop}',sum(sum(e['frames']) for e in entries),'payload bytes')
    elif a.action=='verify':
        names = [a.file] if a.file else list(db.entries)
        for key in names:
            print(key,db.verify(key),'OK',flush=True)
        print(len(names),'members checked')
    elif a.action=='export':
        export(a,db)
    elif a.action=='sq':
        bulk(db,a)


if __name__=='__main__':
    try:
        main()
    except ValueError as error:
        sys.exit(str(error))
    except BrokenPipeError:
        sys.exit(0)
