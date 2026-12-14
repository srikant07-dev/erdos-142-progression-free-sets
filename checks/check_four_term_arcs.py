"""Enumerate all real four-point patterns on the two specified open arcs.

Each feasibility test eliminates two real variables using exact fractions.
"""

from fractions import Fraction
from itertools import product


def offsets_feasible(radii, first_difference, second_difference):
    """Check u_j = x + j*v + shift_j against the four open radius bounds.

    The two arguments after radii specify consecutive second differences.
    """
    shifts = (0, 0, first_difference, 2 * first_difference + second_difference)
    lower = [-r - shift for r, shift in zip(radii, shifts)]
    upper = [r - shift for r, shift in zip(radii, shifts)]

    # x must lie above every lower[i]-i*v and below every upper[j]-j*v.
    # For i<j this gives both strict upper and lower bounds on v.
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    min_step = max((lower[j] - upper[i]) / (j - i) for i, j in pairs)
    max_step = min((upper[j] - lower[i]) / (j - i) for i, j in pairs)
    return min_step < max_step


def classify():
    radius = {"A": Fraction(1, 6), "B": Fraction(1, 9)}
    half = Fraction(1, 2)
    feasible = set()
    for labels in product("AB", repeat=4):
        radii = [radius[label] for label in labels]
        # All second differences have absolute value less than 2/3.
        # The endpoint labels fix their fractional part modulo one.
        choices = [(0,) if labels[j] == labels[j + 2] else (-half, half)
                   for j in range(2)]
        for first, second in product(*choices):
            if offsets_feasible(radii, first, second):
                feasible.add(("".join(labels), first, second))
    return feasible


if __name__ == "__main__":
    feasible = classify()
    half = Fraction(1, 2)
    expected = {(name, 0, 0) for name in ("AAAA", "ABAB", "BABA", "BBBB")}
    expected.update({("BAAB", half, -half), ("BAAB", -half, half)})
    if feasible != expected:
        raise AssertionError((feasible - expected, expected - feasible))
    for name, first, second in sorted(feasible):
        print(f"{name}  {str(first):>4}  {str(second):>4}")
