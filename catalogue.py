"""Exact labelled coefficients with a zero-inclusive graph iterator."""
from fractions import Fraction as F
from functools import lru_cache
import struct
import zlib

from archive import checked
from graph_ops import (PAIRS,bits,decorations,extensions,group,isomorphisms,moved,pair,
                       square_parents,support)

# Codebook of the original twelve-loop Wolfram release, measured in eighths.
POS = 'abcdefghijklmnopqrstuvwxyz([!+$'
NEG = "ABCDEFGHIJKLMNOPQRSTUVWXYZ)]'-*"
EIGHTHS = [8,16,4,12,40,2,6,10,14,20,18,112,32,24,22,1,3,5,7,9,11,13,17,15,19,21,34,28,26,30,27]
CODES = dict(zip(POS+NEG+'01234567',EIGHTHS+[-v for v in EIGHTHS]+[0,25,23,33,-36,57,-80,-336],strict=True))
DENSE = struct.Struct('<18I2Q3I')
BUCKET = struct.Struct('<24sIB')
LAYER = struct.Struct('<4Q')
SCALE = 16*241920


def wolfram_strings(db,key):
    """Read the original serialized List of strings without invoking a kernel."""
    dec = zlib.decompressobj()
    buf = bytearray()
    pos = 0
    todo = None
    for j in range(len(db.entries[key]['frames'])):
        compressed = db.frame(key,j)
        while compressed:
            buf = buf[pos:]
            pos = 0
            buf.extend(dec.decompress(compressed,1<<20))
            compressed = dec.unconsumed_tail
            if todo is None:
                if len(buf)<18:
                    continue
                checked(buf[:5]==b'!boRf' and buf[9:18]==b's\x04\0\0\0List',key)
                todo = struct.unpack_from('<I',buf,5)[0]
                pos = 18
            while todo and len(buf)-pos>=5:
                checked(buf[pos]==83,key)
                n = struct.unpack_from('<I',buf,pos+1)[0]
                if len(buf)-pos<5+n:
                    break
                yield buf[pos+5:pos+5+n].decode()
                pos += 5+n
                todo -= 1
    checked(dec.eof and not dec.unused_data and todo==0 and pos==len(buf),key)


def read_low(db,loop,zeros):
    for record in wolfram_strings(db,f'L{loop}/graphs'):
        dial,codes,nums = record.rsplit('%',1)[-1].split('|')
        g = tuple(sum(1<<(ord(c)-97) for c in row) for row in dial.split(','))
        checked(len(g)==loop+4,dial)
        for code,s in zip(codes,nums.split(';'),strict=True):
            if zeros or CODES[code]:
                anchors,*ends = s.strip().split(',')
                e = tuple(sorted(pair(ord(a)-97,ord(b)-97)
                                 for a,row in zip(anchors,ends,strict=True) for b in row))
                yield g,e,F(CODES[code],8)


def structs(db,name,layout,start=0,stop=None):
    n,r = divmod(db.entries[name]['size'],layout.size)
    checked(not r,name)
    end = min(n,stop) if stop is not None else n
    for j in range(start,end,8192):
        yield from layout.iter_unpack(db.read(name,j*layout.size,min(end-j,8192)*layout.size))


def from_mask(n,mask):
    return support(n,(PAIRS[i] for i in bits(mask)))


def supports(db,key,n,mu=None):
    """Every compressed frame restarts at the empty edge set."""
    for raw in db.chunks(key):
        mask = pos = 0
        while pos<len(raw):
            size = 1
            if raw[pos]>=153:
                size = raw[pos]-151
                pos += 1
            for j in range(pos,pos+size):
                mask ^= 1<<raw[j]
            pos += size
            if mu is None or mask.bit_count()==mu+2*n:
                yield from_mask(n,mask)


def bucket_id(g):
    """An isomorphism invariant used exclusively for routing a lookup."""
    mask = (1<<64)-1
    def mix(h):
        h &= mask
        h = ((h^(h>>30))*0xbf58476d1ce4e5b9)&mask
        h = ((h^(h>>27))*0x94d049bb133111eb)&mask
        return h^(h>>31)
    c = [mix(v.bit_count()+1) for v in g]
    for _ in range(3):
        c = [mix(33*x+sum(c[i] for i in bits(v))) for x,v in zip(c,g)]
    return sum(c)%16384


@lru_cache(maxsize=12)
def offsets(db,n,idx):
    raw = db.frame(f'L{n-4}/coefficients',idx)
    pos = 0
    records = []
    while pos<len(raw):
        b,count,k = BUCKET.unpack_from(raw,pos)
        pos += BUCKET.size
        records.append((int.from_bytes(b,'little'),count,k,pos))
        pos += count*(k+2)
    checked(pos==len(raw),'bucket')
    return records


def words(db,n,idx,count,k,pos):
    raw = db.frame(f'L{n-4}/coefficients',idx)
    data = memoryview(raw)[pos:pos+count*(k+2)]
    for c,*q in struct.iter_unpack('<h'+'B'*k,data):
        yield tuple(sorted(PAIRS[j] for j in q)),F(c,8)


def active(db,n,mu=None):
    for idx in range(len(db.entries[f'L{n-4}/coefficients']['frames'])):
        for b,count,k,pos in offsets(db,n,idx):
            if mu is None or k==mu:
                g = from_mask(n,b)
                for e,c in words(db,n,idx,count,k,pos):
                    yield g,e,c


def labelled(db,g):
    """All nonzero labelled numerator words on a given 16–18 point support."""
    n = len(g)
    parents = square_parents(g) if n>=17 else None
    if parents is not None:
        for h,lift,extra in parents:
            for e,c in labelled(db,h):
                yield tuple(sorted(moved(e,lift)+extra)),c
        return
    checked(n in (16,17),'SQ support')
    idx = bucket_id(g)
    degrees = sorted(r.bit_count() for r in g)
    degree_sum = sum(degrees)
    for b,count,k,pos in offsets(db,n,idx):
        if 4*n+2*k!=degree_sum:
            continue
        h = from_mask(n,b)
        if sorted(r.bit_count() for r in h)!=degrees:
            continue
        maps = list(isomorphisms(h,g))
        if not maps:
            continue
        for e,c in words(db,n,idx,count,k,pos):
            for p in maps:
                yield moved(e,p),c
        return


def restore_support(db,g,zeros):
    aut = group(g)
    values = {}
    for e,c in labelled(db,g):
        if all(e<=moved(e,p) for p in aut):
            checked(values.setdefault(e,c)==c,'square images')
    if zeros:
        for e in decorations(g):
            if all(e<=moved(e,p) for p in aut):
                yield g,e,values.pop(e,F(0))
        checked(not values,'SQ numerators')
    else:
        for e in sorted(values):
            yield g,e,values[e]


def decode_block(db,g,key,offset,count,width,palette,zeros):
    aut = group(g)
    for j,e in zip(range(count),decorations(g),strict=True):
        bit = j*width
        u = int.from_bytes(db.read(key,4*(offset+bit//32),8),'little') if width else 0
        x = palette[(u>>(bit%32))&((1<<width)-1)]
        if (zeros or x) and all(e<=moved(e,p) for p in aut):
            yield g,e,F(x,SCALE)


def direct18(db,mu,zeros=False,start=0,stop=None):
    prefix = f'L14/{mu}'
    key = prefix+'.graphs'
    if mu>=10:
        for row in structs(db,key,DENSE,start,stop):
            g = row[:18]
            offset,colors,count,width,k = row[18:]
            palette = struct.unpack('<%di'%k,db.read(prefix+'.colors',4*colors,4*k))
            yield from decode_block(db,g,prefix+'.bits',offset,count,width,palette,zeros)
    else:
        deck = prefix+'.coefficients'
        for a,b,c,pos in structs(db,key,LAYER,start,stop):
            g = from_mask(18,a|(b<<64)|(c<<128))
            count,k = struct.unpack('<2I',db.read(deck,4*pos,8))
            palette = struct.unpack('<%di'%k,db.read(deck,4*pos+8,4*k))
            yield from decode_block(db,g,deck,pos+2+k,count,(k-1).bit_length(),palette,zeros)


def graphs(db,loop,sector='all',mu=None,*,include_zero=False,start=0,stop=None):
    """One representative per signed orbit, with its exact labelled coefficient."""
    if not 1<=loop<=14 or mu is not None and not 0<=mu<=12:
        raise ValueError('loop or numerator degree out of range')
    if loop==14 and include_zero:
        raise ValueError('loop 14 contains nonzero terms only')
    if sector not in ('all','direct','wheels') or (sector=='wheels' and loop<13):
        raise ValueError('the square split starts at loop 13')
    if start<0 or stop is not None and stop<=start:
        raise ValueError('invalid support interval')
    interval = start!=0 or stop is not None
    if interval and (loop!=14 or sector!='direct' or mu is None):
        raise ValueError('block ranges require loop 14, --sector direct and --mu')
    if sector!='wheels':
        if loop<12:
            for g,e,c in read_low(db,loop,include_zero):
                if mu is None or len(e)==mu:
                    yield g,e,c
        elif loop<14:
            if include_zero:
                for g in supports(db,f'L{loop}/supports',loop+4,mu):
                    yield from restore_support(db,g,True)
            else:
                yield from active(db,loop+4,mu)
        else:
            for k in range(13) if mu is None else [mu]:
                yield from direct18(db,k,include_zero,start,stop)
    if loop>=13 and sector!='direct':
        if include_zero:
            for g in supports(db,'L13/squares',17,mu):
                yield from restore_support(db,g,True)
        else:
            for g,e,c in graphs(db,loop-1):
                if mu is not None and mu-len(e) not in (1,2):
                    continue
                for h,f in extensions(g,e):
                    if mu is None or len(f)==mu:
                        yield h,f,c
