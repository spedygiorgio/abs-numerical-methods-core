"""Download the test matrices used by cpp/examples/benchmark_matrices.cpp.

    python scripts/get_matrices.py matrices

They come from the Harwell-Boeing collection, as distributed by the SuiteSparse Matrix Collection
(https://sparse.tamu.edu).  The choice is a rule and not a list, so that nobody can suspect that the matrices were
picked after seeing the results: ALL the Harwell-Boeing matrices with real values and at most 2500 rows and columns.
"Real values" leaves out the complex ones and those that hold only a pattern of ones.

The files are kept: running the script again downloads only what is missing.  Only the standard library is needed.
"""
import csv
import io
import sys
import tarfile
import urllib.request
from pathlib import Path

SITE = "https://sparse.tamu.edu"
GROUP, LARGEST = "HB", 2500


def fetch(url):
    # The default name of Python's client is refused by some servers.
    request = urllib.request.Request(url, headers={"User-Agent": "get_matrices.py"})
    with urllib.request.urlopen(request, timeout=120) as answer:
        return answer.read()


def chosen():
    """Names of the matrices that satisfy the rule, from the index of the collection."""
    lines = fetch(f"{SITE}/files/ssstats.csv").decode().splitlines()[2:]       # the first two: how many, and the date
    for group, name, rows, columns, _, real, binary, *_ in csv.reader(lines):
        if group == GROUP and real == "1" and binary == "0" and max(int(rows), int(columns)) <= LARGEST:
            yield name


def main(folder):
    folder.mkdir(parents=True, exist_ok=True)
    names, failed = sorted(chosen()), []
    for name in names:
        target = folder / f"{name}.mtx"
        if target.exists():
            continue
        try:
            with tarfile.open(fileobj=io.BytesIO(fetch(f"{SITE}/MM/{GROUP}/{name}.tar.gz"))) as archive:
                # Read the one file we want by name: nothing else in the archive is written to disk.
                data = archive.extractfile(f"{name}/{name}.mtx").read()
            target.write_bytes(data)
        except (OSError, KeyError, tarfile.TarError) as error:
            failed.append(name)
            print(f"{name}: {error}", file=sys.stderr)
    print(f"{len(names) - len(failed)} of {len(names)} matrices in {folder}")
    return bool(failed)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(Path(sys.argv[1])))
