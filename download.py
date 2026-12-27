"""Reassemble and verify the f-graph archive from GitHub release v1.0.0."""

import hashlib
import os
from pathlib import Path
import shutil
import time
from urllib.error import URLError, HTTPError
from urllib.request import Request, urlopen
from http.client import HTTPException

ROOT = Path(__file__).resolve().parent
URL = "https://github.com/Yao-QiZhang/sym-correlator-14loops/releases/download/v1.0.0/"
NAME = "correlator.fgz"
SIZE = 5196317782
PART_SIZE = 80 * 1024**2
SHA256 = "7c84f01590390eb76032487e4507c9a19b1757f17c75d0e90f0ddaa6a5b137bb"


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024**2), b""):
            sha.update(block)
    return sha.hexdigest()


def fetch(name, size, expected):
    for attempt in range(5):
        try:
            request = Request(URL + name, headers={"User-Agent": "sym-correlator-14loops/1.0"})
            with urlopen(request, timeout=120) as response:
                data = response.read(size + 1)
            if len(data) != size or hashlib.sha256(data).hexdigest() != expected:
                raise ValueError("incorrect size or SHA-256")
            return data
        except (URLError, HTTPException, OSError, ValueError) as exc:
            if attempt == 4 or isinstance(exc, HTTPError) and exc.code == 404:
                raise SystemExit(f"{name}: {exc}. Run download.py again to resume.") from exc
            print(f"Retrying {name} ({exc})", flush=True)
            time.sleep(2**(attempt + 1))


def main():
    target = ROOT / "local_data" / NAME
    if target.exists():
        if target.stat().st_size != SIZE or digest(target) != SHA256:
            raise SystemExit(f"Existing {target} does not match this release. Move it before retrying.")
        print(f"Verified {target}")
        return

    target.parent.mkdir(exist_ok=True)
    partial = target.with_suffix(".fgz.partial")
    sums = {name: sha for sha, name in (line.split() for line in
            (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines())}
    count = (SIZE + PART_SIZE - 1) // PART_SIZE
    names = [f"{NAME}.part{i:03d}" for i in range(1, count + 1)]
    if set(sums) != set(names + [NAME]) or sums[NAME] != SHA256:
        raise SystemExit("Expected the SHA256SUMS file from release v1.0.0.")

    # Each verified part goes directly into the output file, with no second full copy.
    if not partial.exists():
        partial.touch(exist_ok=False)
    if partial.is_symlink() or not partial.is_file():
        raise SystemExit(f"Invalid temporary path {partial}")
    with partial.open("r+b") as f:
        for i, name in enumerate(names):
            pos = i * PART_SIZE
            size = min(PART_SIZE, SIZE - pos)
            f.seek(pos)
            if hashlib.sha256(f.read(size)).hexdigest() == sums[name]:
                print(f"Verified {i + 1}/{count} locally", flush=True)
                continue
            if shutil.disk_usage(target.parent).free < SIZE - max(pos, partial.stat().st_size):
                raise SystemExit(f"Insufficient disk space in {target.parent}")
            print(f"Downloading {i + 1}/{count}", flush=True)
            f.seek(pos)
            f.write(fetch(name, size, sums[name]))
            f.flush()
        f.truncate(SIZE)
    if digest(partial) != SHA256:
        raise SystemExit("Archive checksum mismatch. Run download.py again to check each part.")
    if target.exists():
        raise SystemExit(f"Refusing to replace {target}")
    os.replace(partial, target)
    print(f"Verified {target} (SHA-256 {SHA256})")


if __name__ == "__main__":
    main()
