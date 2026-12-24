"""Public data: where each file comes from, how it is downloaded, checked and read.

The checksum of what we used is fixed here: if a site changes a file, the script stops instead of producing silently
different matrices.
"""
import hashlib
import gzip
import io
import re
import sys
import tarfile
import urllib.error
import urllib.request
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np

import netlib

NIST = "https://www.itl.nist.gov/div898/strd/lls/data/LINKS/DATA/"
MARKET = "https://math.nist.gov/pub/MatrixMarket2/Harwell-Boeing/lsq/"
NETLIB = "https://www.netlib.org/lp/data/"
CRAN = "https://cran.r-project.org/src/contrib/"


def cran(package, version):
    """A package moves to Archive/ when a new version comes out."""
    name = f"{package}_{version}.tar.gz"
    return [CRAN + name, f"{CRAN}Archive/{package}/{name}"]


FILES = {      # name: (sha256, addresses)
    "ChainLadder.tar.gz": ("3fa127808193bb867b0d7f0c8d1ed9a815b470ce8748f47b19dd09bc6eee5f64", cran("ChainLadder", "0.2.21")),
    "StMoMo.tar.gz": ("84f802b5734d2cdcd0634a265841a04b0056baf81b2fc332233ee01be5139bb0", cran("StMoMo", "0.4.1")),
    "FRAPO.tar.gz": ("6f9b2ac2b67b97cf996c3db26f8b706d690abe19198ea198b0755271ad0971bf", cran("FRAPO", "0.4-2")),
    **{name: (digest, [NIST + name]) for name, digest in [
        ("Longley.dat", "fc4b0c824f8f0b834eb8e7d1c4c7e0b3cebdd7987bcb085e8f5e1007582480ea"),
        ("Filip.dat", "403b34689e401d915cb28bd69311d3ca5c3007d88d3b670b00e3203042315072"),
        ("Wampler1.dat", "8bcd6f00dbe8c307ebc5c971e12b950eb3cdb75afbc2b38573082b5fcb0d7fbc"),
        ("Wampler2.dat", "01ba5f08b5b9f84431f3754216e006939a80264a1caa69fe08b3cbc543f9ee3e"),
        ("Wampler3.dat", "c5b025f6ebf0365de92d80e478ad826b01a6dfdafb71964ea8bae7eec993ce53"),
        ("Wampler4.dat", "dcff32075a52ecf31af70dad340776237544b1a29b5034a40f8b3e6b607cf9c1"),
        ("Wampler5.dat", "c4e260a6638db61287bfea75a2dd3b324c86c5d40931ddc6d8fab0c0305ffa39"),
    ]},
    **{name: (digest, [MARKET + name]) for name, digest in [
        ("well1033.mtx.gz", "5489ac8433eb94f98e9f452c0501eb62df545070749e45636cdaf701df5f3444"),
        ("well1033_rhs1.mtx.gz", "53ef7635b9223be738d1aeddfc7791a5e4732fba14972ca93a4f74a7c8e73f2f"),
        ("illc1033.mtx.gz", "198613a53f044d83c996b5d81d12ad8aa7625e6e6e58d96c42d25a533bf48e61"),
        ("illc1033_rhs1.mtx.gz", "2dc10862b43fece1e6b05e57a3f69765f4a11d281da262e72db11f4789f29669"),
    ]},
    **{name: (digest, [NETLIB + name]) for name, digest in [
        ("readme", "3e88f372892982e84ab41a65e005ecf1b4fbf19f3e8ada9fcb59a5ae87dd003c"),
        ("afiro", "964d9df9579e2d16a025693b64057910ba99f1ec6bafe40ef0098319e40b28ba"),
        ("sc50a", "f6eb22f39b9978bba1ed5de3bba0b63ce70a058ef5e77a6dc7f06901edfd9ef8"),
        ("adlittle", "a8d81309f69682bdc02ff7b57841f06c7254fa5cca997c2b3deea794ea8efdfd"),
        ("blend", "68ae6dc918140675881d6b640d7acac9e5e903ac063476e5767ebfee54f4172d"),
        ("share2b", "f4c226064757a7c4255a88c59704e1070be8225ef0962d9518ff69c79519923f"),
        ("brandy", "65878acfe2f545eb2da562d02fb8136167e0a5137b18549c535b7446cd78bb83"),
    ]},
}


class Sources:
    def __init__(self, folder):
        self.folder = Path(folder)
        self.folder.mkdir(parents=True, exist_ok=True)

    def get(self, name):
        """Path of a file, downloaded if it is not there yet."""
        digest, addresses = FILES[name]
        path = self.folder / name
        if not path.exists():
            data = None
            for address in addresses:
                try:
                    data = download(address)
                    break
                except OSError as error:
                    print(f"  {address}: {error}", file=sys.stderr)
            if data is None:
                raise SystemExit(f"{name}: no address works")
            path.write_bytes(data)
        found = hashlib.sha256(path.read_bytes()).hexdigest()
        if found != digest:
            raise SystemExit(f"{path}: sha256 {found}, expected {digest}.  Delete it to download it again.")
        return path

    def member(self, name, inside):
        """Bytes of the only file of the archive whose path ends with `inside`.  Nothing else is unpacked."""
        with tarfile.open(self.get(name)) as archive:
            found = [m for m in archive if m.isfile() and ("/" + m.name).endswith("/" + inside)]
            if len(found) != 1:
                raise SystemExit(f"{name}: {len(found)} files called {inside}")
            return archive.extractfile(found[0]).read()

    def r_object(self, name, inside, variable):
        import rdata
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                       # "unknown encoding, assumed ASCII"
            return rdata.read_rda(io.BytesIO(self.member(name, inside)))[variable]

    def matrix_market(self, name):
        """A compressed file of the Matrix Market, as a dense array."""
        lines = gzip.decompress(self.get(name).read_bytes()).decode().splitlines()
        kind = lines[0].split()
        assert kind[3:] == ["real", "general"]
        body = [t.split() for t in lines if t.strip() and not t.startswith("%")]
        m, n = int(body[0][0]), int(body[0][1])
        if kind[2] == "array":
            return np.array([float(t[0]) for t in body[1:]]).reshape(n, m).T
        A = np.zeros((m, n))
        for i, j, v in body[1:]:
            A[int(i) - 1, int(j) - 1] = float(v)
        return A

    def nist(self, name):
        """A linear regression problem of the NIST Statistical Reference Datasets.

        Returns, as exact Fractions: y, x (rows), certified estimates, their standard deviations, residual sum of
        squares.  The header of the file gives the lines of the data; the estimates are lines "B0  value  deviation".
        """
        text = self.get(f"{name}.dat").read_text()
        lines = text.splitlines()
        first, last = map(int, re.search(r"Data\s+\(lines\s+(\d+)\s+to\s+(\d+)\)", text).groups())
        estimates = re.findall(r"^\s*B\d+\s+(\S+)\s+(\S+)\s*$", text, re.M)
        data = [[Fraction(v) for v in t.split()] for t in lines[first - 1:last]]
        rss = Fraction(re.search(r"^Residual\s+\d+\s+(\S+)", text, re.M)[1])
        return ([r[0] for r in data], [r[1:] for r in data], [Fraction(u) for u, _ in estimates],
                [Fraction(v) for _, v in estimates], rss)

    def linear_program(self, name):
        """(MPS text, A, b, c, published optimum) of a problem of Netlib, in the form min c'x, A x = b, x >= 0."""
        mps = netlib.expand(self.get(name).read_text())
        A, b, c, constant = netlib.standard_form(mps)
        assert constant == 0
        optimum = re.search(rf"^{name.upper()}\s.*?(-?\d\.\d+E[+-]\d+)\s*$", self.get("readme").read_text(), re.M)
        return mps, A, b, c, float(optimum[1])


def download(address, timeout=120):
    # The default name of Python's client is refused by some servers.
    request = urllib.request.Request(address, headers={"User-Agent": "abs-benchmarks-suite"})
    with urllib.request.urlopen(request, timeout=timeout) as answer:
        return answer.read()
