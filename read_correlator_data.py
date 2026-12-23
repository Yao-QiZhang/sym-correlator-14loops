#!/usr/bin/env python3
"""Standalone streaming reader for 1-to-13-loop planar sYM 4-point correlator data.

Reads Wolfram `Compress[List[String, ...]]` files (`local_data/correlator_contributions_*.txt`)
using only the Python 3 standard library, with O(1) memory overhead.
"""

from __future__ import annotations

import argparse
import base64
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re
import struct
import zlib
from typing import Iterator

POSITIVE_CODES = "abcdefghijklmnopqrstuvwxyz([!+$ABCDEFGHIJKLMNOPQRSTUVWXYZ)]'-*"
POSITIVE_VALUES = [
    Fraction(1), Fraction(2), Fraction(1, 2), Fraction(3, 2), Fraction(5),
    Fraction(1, 4), Fraction(3, 4), Fraction(5, 4), Fraction(7, 4), Fraction(5, 2),
    Fraction(9, 4), Fraction(14), Fraction(4), Fraction(3), Fraction(11, 4),
    Fraction(1, 8), Fraction(3, 8), Fraction(5, 8), Fraction(7, 8), Fraction(9, 8),
    Fraction(11, 8), Fraction(13, 8), Fraction(17, 8), Fraction(15, 8), Fraction(19, 8),
    Fraction(21, 8), Fraction(17, 4), Fraction(7, 2), Fraction(13, 4), Fraction(15, 4),
    Fraction(27, 8),
]

COEFFICIENT_DECODING: dict[str, Fraction] = dict(zip(POSITIVE_CODES[:31], POSITIVE_VALUES))
COEFFICIENT_DECODING.update(
    dict(zip(POSITIVE_CODES[31:], (-v for v in POSITIVE_VALUES)))
)
COEFFICIENT_DECODING.update({
    "0": Fraction(0),
    "1": Fraction(25, 8),
    "2": Fraction(23, 8),
    "3": Fraction(33, 8),
    "4": Fraction(-9, 2),
    "5": Fraction(57, 8),
    "6": Fraction(-10),
    "7": Fraction(-42),
    # Additional 13-loop (17-point) nonzero coefficient codes:
    "8": Fraction(29, 8),
    "9": Fraction(31, 8),
    "<": Fraction(35, 8),
    "{": Fraction(9, 2),
    "/": Fraction(19, 4),
    "=": Fraction(11, 2),
    "~": Fraction(6),
    "@": Fraction(-23, 8),
    "#": Fraction(-25, 8),
    "?": Fraction(-29, 8),
    "^": Fraction(-33, 8),
    ">": Fraction(-35, 8),
    "_": Fraction(-19, 4),
    "}": Fraction(-6),
})


def _decompressed_chunks(path: Path, chunk_size: int = 1024 * 1024) -> Iterator[bytes]:
    decoder = zlib.decompressobj()
    carry = b""
    with path.open("rb") as stream:
        if stream.read(2) != b"1:":
            raise ValueError(f"{path}: unsupported Wolfram Compress header")
        while raw := stream.read(chunk_size):
            raw = b"".join(raw.split())
            encoded = carry + raw
            boundary = len(encoded) - (len(encoded) % 4)
            if boundary:
                out = decoder.decompress(base64.b64decode(encoded[:boundary]))
                if out:
                    yield out
            carry = encoded[boundary:]
    if carry:
        out = decoder.decompress(base64.b64decode(carry))
        if out:
            yield out
    out = decoder.flush()
    if out:
        yield out


class _ChunkReader:
    def __init__(self, chunks: Iterator[bytes]):
        self.chunks = iter(chunks)
        self.buf = bytearray()

    def read_exact(self, nbytes: int) -> bytes:
        while len(self.buf) < nbytes:
            try:
                self.buf.extend(next(self.chunks))
            except StopIteration as exc:
                raise EOFError(f"Expected {nbytes} bytes, got {len(self.buf)}") from exc
        out = bytes(self.buf[:nbytes])
        del self.buf[:nbytes]
        return out

    def uint32(self) -> int:
        return struct.unpack("<I", self.read_exact(4))[0]


def iter_compressed_string_list(path: Path) -> Iterator[str]:
    """Stream UTF-8 graph strings from a Wolfram `Compress[List[...]]` file."""
    reader = _ChunkReader(_decompressed_chunks(path))
    if reader.read_exact(5) != b"!boRf":
        raise ValueError(f"{path}: expected serialized Wolfram Function")
    count = reader.uint32()
    if reader.read_exact(1) != b"s":
        raise ValueError(f"{path}: expected Symbol head")
    head = reader.read_exact(reader.uint32())
    if head != b"List":
        raise ValueError(f"{path}: expected List head, found {head!r}")
    for _ in range(count):
        if reader.read_exact(1) != b"S":
            raise ValueError(f"{path}: expected String element")
        yield reader.read_exact(reader.uint32()).decode("utf-8")


def loop_files(local_data_dir: Path, loop: int) -> list[Path]:
    single = local_data_dir / f"correlator_contributions_{loop}.txt"
    if single.exists():
        return [single]
    pattern = re.compile(rf"^correlator_contributions_{loop}_(\d+)\.txt$")
    matched = []
    for p in local_data_dir.iterdir():
        m = pattern.match(p.name)
        if m:
            matched.append((int(m.group(1)), p))
    matched.sort(key=lambda x: x[0])
    if not matched:
        raise FileNotFoundError(f"No contribution files found for loop={loop} in {local_data_dir}")
    return [p for _, p in matched]


def parse_numerator(text: str) -> tuple[tuple[int, int], ...]:
    groups = text.strip().split(",")
    if len(groups) == 1 and groups[0] == "":
        return ()
    anchors = groups[0]
    conns = groups[1:]
    if len(anchors) != len(conns):
        raise ValueError(f"Malformed numerator field {text!r}")
    edges = []
    for a_ch, conn in zip(anchors, conns):
        u = ord(a_ch) - ord("a")
        for b_ch in conn:
            v = ord(b_ch) - ord("a")
            edges.append((u, v) if u < v else (v, u))
    edges.sort()
    return tuple(edges)


def parse_denominator_record(record: str):
    """Parse `dials|coefs|nums` into `(n, denom_edges, [(coef, num_edges), ...])`."""
    payload = record.split("%")[-1]
    dials_str, coefs_str, nums_str = payload.split("|")
    dials = dials_str.split(",")
    n = len(dials)
    denom_edges = []
    for u, nb in enumerate(dials):
        for ch in nb:
            v = ord(ch) - ord("a")
            if u < v:
                denom_edges.append((u, v))
    denom_edges.sort()
    num_tokens = nums_str.split(";")
    if len(coefs_str) != len(num_tokens):
        raise ValueError("Mismatched coefficient and numerator counts")
    decorations = [
        (COEFFICIENT_DECODING[c], parse_numerator(tok))
        for c, tok in zip(coefs_str, num_tokens)
    ]
    return n, tuple(denom_edges), decorations


def main() -> None:
    ap = argparse.ArgumentParser(description="Stream and summarize planar sYM correlator data.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "local_data")
    ap.add_argument("--loop", type=int, required=True, help="Loop order (1..13)")
    args = ap.parse_args()

    files = loop_files(args.data_dir, args.loop)
    counts: Counter[Fraction] = Counter()
    denoms = 0
    for fpath in files:
        for rec in iter_compressed_string_list(fpath):
            denoms += 1
            _, coefs_str, _ = rec.split("|")
            for ch in coefs_str:
                counts[COEFFICIENT_DECODING[ch]] += 1

    total = sum(counts.values())
    print(f"Loop L={args.loop} (n={args.loop + 4}): files={len(files)}, "
          f"nonzero_denominators={denoms:,}, nonzero_f_graphs={total:,}, "
          f"distinct_nonzero_coeffs={len(counts)}")
    for val, cnt in sorted(counts.items(), key=lambda kv: (-kv[1], abs(kv[0]), -kv[0])):
        print(f"  {str(val):>7s}\t{cnt:,}")


if __name__ == "__main__":
    main()
