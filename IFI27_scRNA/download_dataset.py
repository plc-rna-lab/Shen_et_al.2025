"""Download and unpack the processed H5AD for GEO series GSE174188."""

from __future__ import annotations

import argparse
import gzip
import shutil
import sys
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE174188&format=file&"
    "file=GSE174188%5FCLUES1%5Fadjusted%2Eh5ad%2Egz"
)
RAW_DIR = ROOT / "data" / "raw"
GZIP_FILE = RAW_DIR / "GSE174188_CLUES1_adjusted.h5ad.gz"
H5AD_FILE = RAW_DIR / "GSE174188.h5ad"
HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"


def download(url: str, destination: Path) -> None:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "IFI27-IFN-analysis/1.0 (GEO data download)"},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        total = int(response.headers.get("Content-Length", "0"))
        downloaded = 0
        with destination.open("xb") as output:
            while chunk := response.read(8 * 1024 * 1024):
                output.write(chunk)
                downloaded += len(chunk)
                if total:
                    percent = 100 * downloaded / total
                    print(
                        f"\rDownloaded {downloaded / 1e9:.2f}/{total / 1e9:.2f} GB "
                        f"({percent:.1f}%)",
                        end="",
                        flush=True,
                    )
                else:
                    print(f"\rDownloaded {downloaded / 1e9:.2f} GB", end="", flush=True)
    print()


def unpack(source: Path, destination: Path) -> None:
    temporary = destination.with_suffix(destination.suffix + ".partial")
    try:
        with gzip.open(source, "rb") as compressed, temporary.open("xb") as output:
            shutil.copyfileobj(compressed, output, length=8 * 1024 * 1024)
        with temporary.open("rb") as check:
            if check.read(len(HDF5_MAGIC)) != HDF5_MAGIC:
                raise ValueError("The downloaded file did not unpack to an HDF5/H5AD file.")
        temporary.replace(destination)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--keep-compressed",
        action="store_true",
        help="Keep the downloaded .h5ad.gz after successful extraction.",
    )
    parser.add_argument("--url", default=DATA_URL, help="GEO download URL (defaults to GSE174188).")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if H5AD_FILE.exists():
        raise FileExistsError(f"Refusing to overwrite existing data: {H5AD_FILE}")
    if GZIP_FILE.exists():
        raise FileExistsError(
            f"Compressed download already exists: {GZIP_FILE}. Inspect it or move it away before retrying."
        )
    partial = GZIP_FILE.with_suffix(GZIP_FILE.suffix + ".partial")
    if partial.exists():
        raise FileExistsError(
            f"An incomplete download exists: {partial}. Remove it manually before retrying."
        )

    print(f"Downloading GSE174188 from NCBI GEO to {GZIP_FILE}")
    try:
        download(args.url, partial)
        partial.replace(GZIP_FILE)
        print("Unpacking H5AD; this needs additional temporary disk space...")
        unpack(GZIP_FILE, H5AD_FILE)
    except Exception:
        if partial.exists():
            print(f"Incomplete download preserved at {partial}", file=sys.stderr)
        raise

    if not args.keep_compressed:
        GZIP_FILE.unlink()
    print(f"H5AD ready: {H5AD_FILE}")


if __name__ == "__main__":
    main()
