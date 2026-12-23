#!/usr/bin/env python3
"""Download, verify, and unpack the 1-to-13-loop correlator archive from Zenodo."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import sys
import urllib.request
import zipfile

ZENODO_RECORD_ID = "25557853"
ARCHIVE_FILENAME = "correlator_13loops_zenodo.zip"
ARCHIVE_BYTES = 6_511_794_018
ARCHIVE_SHA256 = "e7dcacbaaad7bdad1b2ded9dbb1275fde479b69c3fba2145153d0990da9bdb87"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def download_archive(url: str, dest: Path) -> None:
    print(f"Downloading {url} -> {dest}")
    with urllib.request.urlopen(url) as resp, dest.open("wb") as out:
        total = int(resp.headers.get("Content-Length", ARCHIVE_BYTES))
        done = 0
        while chunk := resp.read(4 * 1024 * 1024):
            out.write(chunk)
            done += len(chunk)
            pct = 100.0 * done / total if total else 0.0
            print(f"\r  {done / (1024**3):.2f} / {total / (1024**3):.2f} GiB ({pct:5.1f}%)", end="", flush=True)
    print()


def unpack_local_data(zip_path: Path, repo_dir: Path, verify_members: bool) -> None:
    expected: dict[str, str] = {}
    for line in (repo_dir / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if line.strip():
            digest, rel = line.split("  ", 1)
            expected[rel] = digest

    with zipfile.ZipFile(zip_path, "r") as zf:
        data_members = [m for m in zf.namelist() if m.startswith("correlator_13loops/local_data/") and not m.endswith("/")]
        print(f"Extracting {len(data_members)} data files into {repo_dir / 'local_data'} ...")
        for idx, member in enumerate(data_members, 1):
            rel = member[len("correlator_13loops/"):]
            target = repo_dir / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            h = hashlib.sha256()
            with zf.open(member, "r") as src, target.open("wb") as dst:
                while blk := src.read(4 * 1024 * 1024):
                    dst.write(blk)
                    if verify_members:
                        h.update(blk)
            if verify_members and rel in expected:
                if h.hexdigest() != expected[rel]:
                    raise RuntimeError(f"SHA-256 mismatch on {rel}")
            if idx % 10 == 0 or idx == len(data_members):
                print(f"  [{idx}/{len(data_members)}] {rel}")


def main() -> int:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Download and verify the 13-loop correlator Zenodo dataset.")
    ap.add_argument("--record", default=ZENODO_RECORD_ID, help="Zenodo numeric record ID")
    ap.add_argument("--archive", type=Path, default=here / ARCHIVE_FILENAME, help="Path to local zip archive")
    ap.add_argument("--keep-zip", action="store_true", help="Keep the outer .zip file after extracting local_data/")
    ap.add_argument("--skip-member-verify", action="store_true", help="Check only the outer zip SHA-256")
    args = ap.parse_args()

    if not args.archive.is_file():
        if args.record == "25557853":
            print("Zenodo record ID is not configured yet. Pass --record <ID> or --archive <local.zip>.", file=sys.stderr)
            return 1
        url = f"https://zenodo.org/records/{args.record}/files/{ARCHIVE_FILENAME}?download=1"
        download_archive(url, args.archive)

    print(f"Verifying outer SHA-256 of {args.archive} ...")
    digest = sha256_file(args.archive)
    if digest != ARCHIVE_SHA256:
        print(f"Outer SHA-256 mismatch:\n  expected: {ARCHIVE_SHA256}\n  actual:   {digest}", file=sys.stderr)
        return 1
    print("Outer SHA-256 verified.")

    unpack_local_data(args.archive, here, verify_members=not args.skip_member_verify)
    if not args.keep_zip:
        print(f"Note: keeping {args.archive.name}; delete it manually if disk space is needed.")
    print("Ready. Test with: python3 read_correlator_data.py --loop 13")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
