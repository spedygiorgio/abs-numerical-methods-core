"""The linear programs of Netlib: decompression, MPS format, standard form.

The files in https://www.netlib.org/lp/data are compressed with a scheme of D.M. Gay; his program emps.c, in the same
directory, expands them.  expand() does the same work for the problems without ranges and bounds, which are those of
the suite; its output was compared with that of emps.c and is identical, byte by byte, for the six problems.
"""
import numpy as np

# The digits of the compressed files.  Small numbers use base 46: digits from 46 up mark the last one.
DIGITS = ('!"#$%&\'()*+,-./0123456789;<=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[]^_`abcdefghijklmnopqrstuvwxyz{|}~')
VALUE = {c: i for i, c in enumerate(DIGITS)}


class _Reader:
    """Lines of the file, checking the control line that follows every 71 lines (or the end of a section)."""

    def __init__(self, text):
        self.lines = iter(text.splitlines())
        self.check = " "
        self.text, self.at = "", 0

    def line(self):
        s = next(self.lines)
        x = 0
        for c in s:                              # check character of emps.c, function checkchar
            x = (x >> 1) + VALUE.get(c, 92) + (16384 if x & 1 else 0)
        self.check += DIGITS[x % 92]
        if len(self.check) >= 72:
            self.control()
        self.text, self.at = s, 0
        return s

    def control(self):
        if next(self.lines) != self.check:
            raise ValueError("wrong check line: the file is damaged")
        self.check = " "

    def digit(self):
        self.at += 1
        return VALUE[self.text[self.at - 1]]

    def ready(self):
        """Move to the next line if this one is finished."""
        if self.at >= len(self.text):
            self.line()

    def index(self):
        k = self.digit()
        if k >= 23:
            return k - 23
        x = k
        while True:
            k = self.digit()
            x = 46 * x + k
            if k >= 46:
                return x - 46

    def number(self, table):
        """Text of a number: either its position in the table of repeated numbers, or its digits."""
        start, k = self.at, self.digit()
        if k < 46:
            self.at = start
            return table[self.index() - 1]
        k -= 46
        sign, width = "", 12
        if k >= 23:
            sign, width, k = "-", 11, k - 23
        if k >= 11:                              # an integer
            k -= 11
            x = k - 6
            if k < 6:
                x = k
                while True:
                    k = self.digit()
                    x = 46 * x + k
                    if k >= 46:
                        x -= 46
                        break
            return f"{sign}{x}."
        exponent, x, high = self.digit() - 50, self.digit(), 0
        for _ in range(k):
            if x >= 100000000:
                high, x = x, self.digit()
            else:
                x = 92 * x + self.digit()
        digits = str(high) + str(x)[1:] if high else str(x)     # the second part starts with a 1 that does not count
        return sign + _decimal(digits, exponent, width)


def _decimal(digits, exponent, width):
    """digits x 10^exponent in the shortest form, as emps.c writes it."""
    n = len(digits) + exponent
    if exponent > 0 and (n < width or exponent < 3):
        return digits + "0" * exponent + "."
    if exponent <= 0 and n >= 0:
        return digits[:n] + "." + digits[n:]
    if exponent <= 0 and exponent > -width:
        return "." + "0" * -n + digits
    e, head = exponent + len(digits) - 1, 1
    if e == -10:
        e, head = -9, 0
    elif 9 < e <= len(digits) + 8:
        head, e = e - 8, 9
    return f"{digits[:head]}.{digits[head:]}E{e if e else ''}"


def expand(text):
    """MPS file of a compressed problem without ranges and bounds."""
    r = _Reader(text)
    while not r.text.startswith("NAME"):         # the files begin with an empty line
        r.line()
    out = [r.text]
    r.check = " "
    m, n, _, nz, _, rhs, _, ranges = map(int, r.line().split()[:8])
    _, bounds, repeated = map(int, r.line().split()[:3])
    if ranges or bounds:
        raise ValueError("ranges and bounds are not handled")
    r.check, r.text = " ", ""
    table = []
    for _ in range(repeated):
        r.ready()
        table.append(r.number(table))
    rows = []
    out.append("ROWS")
    for _ in range(m):
        s = r.line()
        rows.append(s[1:])
        out.append(f" {s[0]}  {s[1:]}")
    for section, count in (("COLUMNS", nz), ("RHS", rhs)):
        out.append(section)
        r.text, r.at, name, half = "", 0, "", None
        for _ in range(count):
            r.ready()
            while (i := r.index()) == 0:         # a new column: its name is the rest of the line
                if half:
                    out.append(half)
                    half = None
                name = r.text[r.at:][:8]
                r.line()
            r.ready()
            value = r.number(table).rjust(12)
            if half is None:
                half = f"    {name:<8}  {rows[i - 1][:8]:<8}  {value}"
            else:
                out.append(f"{half:<39}{rows[i - 1][:8]:<8}  {value}")
                half = None
        if half:
            out.append(half)
    if len(r.check) > 1:
        r.control()
    return "\n".join(out) + "\nENDATA\n"


def standard_form(mps):
    """A, b, c of min c'x, A x = b, x >= 0: one slack for each inequality, placed before the variables, in the order of
    the rows (as the SuiteSparse collection does)."""
    kinds, order, objective, columns, rhs, section = {}, [], None, {}, {}, ""
    for line in mps.splitlines():
        # Fixed columns, not words: in BLEND the right-hand side has an empty name.
        t = [line[i:j].strip() for i, j in ((4, 12), (14, 22), (24, 36), (39, 47), (49, 61))]
        if not line[0].isspace():
            section = line.split()[0]
        elif section == "ROWS":
            kind, name = line[1:3].strip(), t[0]
            if kind == "N":
                objective = objective or name
            else:
                kinds[name] = kind
                order.append(name)
        elif section in ("COLUMNS", "RHS"):
            target = columns.setdefault(t[0], {}) if section == "COLUMNS" else rhs
            target.update((row, float(v)) for row, v in zip(t[1::2], t[2::2]) if row)
        else:
            raise ValueError(f"section {section} is not handled")
    slack = [r for r in order if kinds[r] != "E"]
    A = np.zeros((len(order), len(slack) + len(columns)))
    for k, r in enumerate(slack):
        A[order.index(r), k] = 1.0 if kinds[r] == "L" else -1.0
    for j, col in enumerate(columns.values()):
        for i, r in enumerate(order):
            A[i, len(slack) + j] = col.get(r, 0.0)
    c = [0.0] * len(slack) + [col.get(objective, 0.0) for col in columns.values()]
    return A, np.array([rhs.get(r, 0.0) for r in order]), np.array(c), rhs.get(objective, 0.0)
