"""Random access to the self-contained f-graph catalogue."""
from base64 import b64encode
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import struct

try:
    from compression.zstd import decompress
except ImportError:  # Python 3.10–3.13 with system libzstd
    import ctypes as ct
    import ctypes.util
    _z = ct.CDLL(ctypes.util.find_library('zstd') or 'libzstd.so')
    _z.ZSTD_decompress.restype = ct.c_size_t
    _z.ZSTD_decompress.argtypes = (ct.c_void_p, ct.c_size_t, ct.c_void_p, ct.c_size_t)

    _z.ZSTD_getFrameContentSize.restype = ct.c_ulonglong
    _z.ZSTD_getFrameContentSize.argtypes = (ct.c_void_p, ct.c_size_t)

    def decompress(data):
        sz = _z.ZSTD_getFrameContentSize(data, len(data))
        if not 0 < sz <= 128 << 20:
            raise ValueError('unexpected frame size')
        buf = ct.create_string_buffer(sz)
        n = _z.ZSTD_decompress(buf, len(buf), data, len(data))
        if n > len(buf):
            raise ValueError('bad Zstandard frame')
        return buf.raw[:n]


ROOT = Path(__file__).resolve().parent
FILE = ROOT/'local_data/correlator.fgz'
MAGIC = b'SYMFG02\n'


def checked(condition, name):
    if not condition:
        raise ValueError(f'archive validation failed for {name}')


class Archive:
    def __init__(self, path=FILE):
        self.path = Path(path)
        with self.path.open('rb') as f:
            checked(f.read(8) == MAGIC, 'header')
            f.seek(-48, 2)
            end = f.tell()
            sha = f.read(32)
            n, magic = struct.unpack('<Q8s', f.read(16))
            checked(magic == MAGIC and n <= end-8, 'footer')
            f.seek(end-n)
            index = f.read(n)
            checked(hashlib.sha256(index).digest() == sha, 'index')
        index = json.loads(index)
        self._setup(index['entries'], index['block'], end-n)

    def _setup(self, entries, block, end):
        self.entries = entries
        self.block = block
        self.offsets = {}
        pos = len(MAGIC)
        for key, e in entries.items():
            checked(not Path(key).is_absolute() and '..' not in Path(key).parts, key)
            checked(e['start'] == pos, key)
            self.offsets[key] = []
            for n in e['frames']:
                self.offsets[key].append(pos)
                pos += n
        checked(end == pos and block == 4 << 20, 'frame bounds')

    @lru_cache(maxsize=8)
    def frame(self, key, j):
        e = self.entries[key]
        n = e['frames'][j]
        with self.path.open('rb') as f:
            f.seek(self.offsets[key][j])
            data = f.read(n)
        checked(len(data) == n, key)
        if e['codec'] == 'wolfram':
            return data
        return decompress(data)

    def read(self, key, offset=0, n=None):
        """Random byte ranges within a Zstandard entry."""
        e = self.entries[key]
        if n is None:
            n = e['size']-offset
        checked(e['codec'] == 'zstd' and 0 <= offset <= offset+n <= e['size'], key)
        if not n:
            return b''
        first, a = divmod(offset, self.block)
        last = (offset+n-1)//self.block
        if first == last:
            return self.frame(key, first)[a:a+n]
        return b''.join(self.frame(key, j) for j in range(first, last+1))[a:a+n]

    def chunks(self, key):
        e = self.entries[key]
        if e['codec'] == 'wolfram':
            yield b'1:'
            for j in range(len(e['frames'])):
                yield b64encode(self.frame(key,j))
            if e['newline']:
                yield b'\n'
        else:
            for j in range(len(e['frames'])):
                yield self.frame(key,j)

    def verify(self, key, dest=None):
        sha = hashlib.sha256()
        length = 0
        for chunk in self.chunks(key):
            sha.update(chunk)
            length += len(chunk)
            if dest is not None:
                dest.write(chunk)
        e = self.entries[key]
        checked(length == e['size'] and sha.hexdigest() == e['sha256'], key)
        return length
