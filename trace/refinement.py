"""Replay selected diagnostic choices from PC-90032 using the pinned check.py."""
from fractions import Fraction as Q
from pathlib import Path
import math
import runpy
import sys


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def audit(root):
    lib = runpy.run_path(str(root / "check.py"))
    residues, contour = lib["residues"], lib["contour"]
    lib["algebra"]()
    changes = [[], []]
    diff, quad, tail = [], [], []
    print("m X kernel gap60_72 gap96_112 gap112_144 quad8192_16384 quad16384_poles144")
    for m in (4, 6, 8):
        for x in (0.125, 0.5, 1.0, 2.0):
            for terminal in (False, True):
                a, b, c, d, e = (residues(m, x, terminal, k) for k in (60, 72, 96, 112, 144))
                i = contour(m, x, terminal, panels=8192)
                j = contour(m, x, terminal, panels=16384)
                vals = abs(a-b), abs(c-d), abs(d-e), abs(i-j), abs(j-e)
                print(m, x, "state" if terminal else "tail", *(format(v, ".5e") for v in vals))
                for bucket, v in zip(changes, vals[:2]):
                    bucket.append(v)
                tail.append(vals[2])
                quad.append(vals[3])
                diff.append(vals[4])
    fails = [sum(v >= 1e-14 for v in row) for row in changes]
    print("failures at 1e-14, old and new pairs", *fails)
    print("largest gap at 112 vs 144 poles", format(max(tail), ".5e"))
    print("largest quadrature refinement change", format(max(quad), ".5e"))
    print("largest refined contour vs 144 poles gap", format(max(diff), ".5e"))
    check(fails == [8, 0] and max(tail) < 1e-14, "truncation")
    check(max(quad) < 2e-9 and max(diff) < 2e-9, "quadrature")
    # Independent rational rounding check. Machin's identity and alternating bounds.
    def atan_sum(q, terms):
        return sum(Q((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms))
    pi_lower = 16*atan_sum(5, 6) - 4*atan_sum(239, 3)
    sqrt_lower = Q(1732, 1000)
    check(pi_lower > Q(314, 100) and sqrt_lower**2 < 3, "elementary bounds")
    check((6*pi_lower*sqrt_lower-1)*Q(178, 1000)**2 > 1, "upper endpoint")
    print("PASS. Rational rounding bound below 0.178. Pole and contour tests are numerical.")


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
