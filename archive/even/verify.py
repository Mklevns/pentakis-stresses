"""Reconstruct the obstruction from the graph and check the packaged CSV."""

import argparse
import csv
from fractions import Fraction
from io import StringIO
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from build import axes, check, generate

HERE = Path(__file__).resolve().parent


def scalar(c):
    """Decode Singular's rational + rational*s, s=sqrt(5)."""
    c = c.strip("()").replace("*", "")
    if "s" not in c:
        return Fraction(c), Fraction(0)
    b, a = c.split("s")
    return Fraction(a or "0"), Fraction({"": "1", "-": "-1", "+": "1"}.get(b, b))


def coefficients(source):
    out = StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["block", "v1", "v2", "v3", "u1", "u2", "u3", "rational", "sqrt5"])
    seen = set()
    quintics = set()
    with source.open() as f:
        records = csv.reader(f)
        next(records)
        for tag, *powers, c in records:
            exps = tuple(map(int, powers))
            check(len(exps) == 13 and min(exps) >= 0, "bad powers")
            deg = {"A": 6, "B": 8, "C": 8, "D": 10}[tag]
            check(
                sum(exps[:3]) == deg and sum(exps[3:6]) == 5 and not any(exps[6:]),
                "wrong bidegree",
            )
            check((tag, exps) not in seen, "duplicate term")
            seen.add((tag, exps))
            quintics.add(exps[3:6])
            w.writerow([tag, *exps[:6], *scalar(c)])
    check(len(seen) == 918 and len(quintics) == 21, "incomplete polynomial")
    return out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export",
        type=Path,
        help="also write the recomputed coefficients to this file",
    )
    opts = parser.parse_args()
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "blocks.inc").write_text(generate())
        (d / "axes.inc").write_text(axes())
        print("Graph rebuilt. Even rank 42, odd rank 45, 31 distinct axes.")
        for filename, marker in [
            ("extract.sing", "EXTRACTION PASSED"),
            ("classify.sing", "CLASSIFICATION PASSED"),
            ("fifth.sing", "FIFTH ORDER PASSED"),
        ]:
            proc = run(
                ["Singular", "-q", str(HERE / filename)],
                cwd=d,
                capture_output=True,
                text=True,
                check=True,
            )
            print(proc.stdout, end="")
            check(
                not proc.stderr
                and "?" not in proc.stdout
                and proc.stdout.strip().endswith(marker),
                proc.stderr or filename,
            )
        table = coefficients(d / "terms.txt")
    if opts.export:
        opts.export.write_text(table)
    check(table == (HERE / "coefficients.csv").read_text(), "CSV mismatch")
    print("Verified all 918 terms of the four coefficient blocks.")


if __name__ == "__main__":
    main()
