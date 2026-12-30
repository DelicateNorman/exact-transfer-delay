"""Verify a comparison curve for the two-sided tilt inequality using integers."""

import json
from copy import deepcopy
from math import comb
from pathlib import Path

SCALE = 100_000


def check(test):
    if not test:
        raise ValueError("invalid certificate")


def transform(p):
    # Coefficients of 18 * SCALE^2 * R, in increasing order.
    q = [0] * 12
    q[0] = 4 * SCALE**2 - 18 * (SCALE**2 // 10000)
    for i, b in enumerate(p):
        q[i + 1] -= 27 * SCALE * b
        for k, c in enumerate(p[1:], 1):
            q[i + k - 1] += 3 * b * c * k * (k + 1)
    rows = []
    for j in range(8):
        row = [0] * 12
        for i, b in enumerate(q):
            for left in range(i + 1):
                factor = (
                    b
                    * 8 ** (11 - i)
                    * comb(i, left)
                    * j ** (i - left)
                    * (j + 1) ** left
                )
                for right in range(12 - i):
                    row[left + right] += factor * comb(11 - i, right)
        rows.append(row)
    return rows


def verify(data):
    check(type(data) is dict and set(data) == {"P", "rows"})
    p = data["P"]
    check(type(p) is list and len(p) == 7 and all(type(x) is int for x in p))
    check(50 * p[0] == 31 * SCALE and sum(p) < 0)
    rows = data["rows"]
    check(type(rows) is list and len(rows) == 8)
    for row in rows:
        check(
            type(row) is list
            and len(row) == 12
            and all(type(x) is int and x > 0 for x in row)
        )
    check(rows == transform(p))
    return min(map(min, rows))


def corruptions(data):
    for j in range(8):
        for k in range(12):
            bad = deepcopy(data)
            bad["rows"][j][k] += 1
            yield bad
    # Recompute rows after changes, testing the slope, endpoint and positivity.
    for idx, delta in [(0, 1), (6, 21), (1, -50000)]:
        p = data["P"].copy()
        p[idx] += delta
        yield {"P": p, "rows": transform(p)}


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("bounds.json").read_text())
    low = verify(data)
    print("10^5 P(1) =", sum(data["P"]))
    print("Checked 96 positive integer coefficients. Minimum =", low)
    rejected = 0
    for bad in corruptions(data):
        try:
            verify(bad)
        except ValueError:
            rejected += 1
        else:
            raise ArithmeticError("accepted altered data")
    print("Rejected altered certificates =", rejected)
