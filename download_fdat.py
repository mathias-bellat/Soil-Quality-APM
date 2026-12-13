#!/usr/bin/env python3
"""
Download data.csv, raw_data.zip and derived_data.zip from FDAT.

DOI: https://doi.org/10.57754/FDAT.1sjzf-yvj16
FDAT record: 1sjzf-yvj16 (InvenioRDM)

Works the same way on Linux, macOS and Windows. Python 3.8+ and no
third-party packages are required.

The file list and MD5 checksums are read from the FDAT API at run time.
A file is matched if its name equals the wanted name, or ends with
" - <wanted name>" (e.g. "3 - raw_data.zip").

Files are written to analysis/data by default (relative to this script).
The .zip archives are then extracted into the same folder, so that the data
are ready to use (analysis/data/raw_data/..., analysis/data/derived_data/...).
Use --no-extract to keep only the archives.

Usage:
    python download_fdat_raw_derived.py
    python download_fdat_raw_derived.py --out custom/output/path
    python download_fdat_raw_derived.py --files data.csv        # only some files
    python download_fdat_raw_derived.py --no-extract            # do not unzip
"""

import argparse
import hashlib
import json
import re
import sys
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

RECORD_ID = "1sjzf-yvj16"
DEFAULT_API_URL = f"https://fdat.uni-tuebingen.de/api/records/{RECORD_ID}/files"
DEFAULT_FILES = ["derived_data", "raw_data"]
CHUNK_SIZE = 1024 * 1024  # 1 MiB


def md5sum(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK_SIZE), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch_json(url):
    request = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(request, timeout=30) as response:
        return json.load(response)


def download(url, destination, expected_size):
    """Stream a file to disk, writing to a .part file first so that an
    interrupted download never leaves a truncated file under the real name."""
    partial = destination.with_name(destination.name + ".part")
    with urllib.request.urlopen(url, timeout=60) as response, open(partial, "wb") as out:
        total = expected_size or int(response.headers.get("Content-Length") or 0)
        done = 0
        while True:
            chunk = response.read(CHUNK_SIZE)
            if not chunk:
                break
            out.write(chunk)
            done += len(chunk)
            if total:
                print(
                    f"\r  {done / 1e6:,.0f} / {total / 1e6:,.0f} MB ({done * 100 // total}%)",
                    end="",
                    flush=True,
                )
    print()
    partial.replace(destination)


def extract_archive(archive, out_dir, force):
    """Extract a .zip archive into out_dir.

    If the archive has a single top-level folder (e.g. raw_data/...), it is
    extracted as is, so that folder appears directly in out_dir. Otherwise the
    content is extracted into a folder named after the archive (the numbering
    prefix is dropped: "3 - raw_data.zip" -> raw_data/), so that loose files
    never end up scattered in out_dir.
    An archive that has already been extracted is skipped unless force is True.
    """
    with zipfile.ZipFile(archive) as bundle:
        members = [m for m in bundle.infolist() if not m.filename.startswith("__MACOSX/")]
        top_levels = {m.filename.split("/")[0] for m in members if m.filename}
        has_subfolders = any("/" in m.filename.rstrip("/") for m in members)

        if len(top_levels) == 1 and has_subfolders:
            check_path = out_dir / next(iter(top_levels))
            extract_to = out_dir
        else:
            check_path = out_dir / re.sub(r"^\d+\s*-\s*", "", archive.stem)
            extract_to = check_path

        if not force and check_path.is_dir() and any(check_path.iterdir()):
            print(f"OK (already extracted): {check_path}")
            return

        print(f"Extracting: {archive.name} -> {check_path}")
        for index, member in enumerate(members, 1):
            bundle.extract(member, extract_to)
            if index % 200 == 0 or index == len(members):
                print(f"\r  {index} / {len(members)} entries", end="", flush=True)
        print()


def main():
    script_dir = Path(__file__).resolve().parent

    parser = argparse.ArgumentParser(description="Download data from the FDAT record " + RECORD_ID)
    parser.add_argument(
        "--out",
        type=Path,
        default=script_dir / "analysis" / "data",
        help="output folder (default: analysis/data next to this script)",
    )
    parser.add_argument(
        "--files",
        nargs="+",
        default=DEFAULT_FILES,
        help="file names to download (default: %(default)s)",
    )
    parser.add_argument(
        "--no-extract",
        action="store_true",
        help="do not extract the .zip archives after downloading them",
    )
    parser.add_argument("--api-url", default=DEFAULT_API_URL, help=argparse.SUPPRESS)
    args = parser.parse_args()

    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Fetching file list from FDAT (record: {RECORD_ID}) ...")
    try:
        listing = fetch_json(args.api_url)
    except urllib.error.URLError as error:
        print(f"ERROR: could not reach {args.api_url}\n  {error.reason}", file=sys.stderr)
        print("  Check your internet connection and, if required, your VPN.", file=sys.stderr)
        return 1

    entries = listing.get("entries")
    if entries is None:
        print("ERROR: unexpected response from the FDAT API", file=sys.stderr)
        return 1

    found = set()
    for entry in entries:
        key = entry["key"]
        for wanted in args.files:
            if key != wanted and not key.endswith(" - " + wanted):
                continue
            found.add(wanted)

            url = entry["links"]["content"]
            expected_md5 = (entry.get("checksum") or "").replace("md5:", "", 1).lower()
            destination = out_dir / key

            freshly_downloaded = False
            if destination.exists() and expected_md5 and md5sum(destination) == expected_md5:
                print(f"OK (already present): {destination}")
            else:
                print(f"Downloading: {destination}")
                try:
                    download(url, destination, entry.get("size"))
                except urllib.error.URLError as error:
                    print(f"ERROR: download failed for {destination}: {error}", file=sys.stderr)
                    return 1
                freshly_downloaded = True

                if expected_md5:
                    actual_md5 = md5sum(destination)
                    if actual_md5 != expected_md5:
                        print(
                            f"ERROR: checksum mismatch for {destination} "
                            f"(expected: {expected_md5}, got: {actual_md5})",
                            file=sys.stderr,
                        )
                        return 1

            if destination.suffix.lower() == ".zip" and not args.no_extract:
                try:
                    extract_archive(destination, out_dir, force=freshly_downloaded)
                except zipfile.BadZipFile:
                    print(f"ERROR: {destination} is not a valid zip archive", file=sys.stderr)
                    return 1

    for wanted in args.files:
        if wanted not in found:
            print(f"WARNING: no file matching '{wanted}' was found in record {RECORD_ID}", file=sys.stderr)

    print(f"Done. Content downloaded to: {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
