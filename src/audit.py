from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import sys

from cones import Block, check


def audit(path):
    ratio, matrix, sites, rule, edges, cones = check.parse(path)
    probability = Fraction(*ratio)
    edges = check.check_structure(matrix, sites, edges)
    block = Block(matrix, sites, rule, edges)
    weights, denominator = block.weights(probability)
    hits = [[Fraction(sum(map(int.__mul__, row, weights)), denominator) for row in relation]
            for relation in block.links]
    least = Fraction(1)
    for direction in range(4):
        children = [axis for axis in range(4) if axis != direction ^ 2]
        for event, ray in product(check.upsets3(), cones['U', direction]):
            mass = list(map(int.__mul__, weights, ray))
            actual = 0
            expected = 0
            for outcome in event:
                success = outcome.bit_count()
                expected += (1-probability)**success * probability**(3-success)
                for idx, weight in enumerate(mass):
                    actual += weight * prod(hits[axis][idx] if outcome >> bit & 1 else 1-hits[axis][idx]
                                            for bit, axis in enumerate(children))
            least = min(least, actual / sum(mass) - expected)
    print('minimum D slack', float(least), least)
    fallbacks = 0

    def observe(frame, event, arg):
        nonlocal fallbacks
        if event == 'call' and frame.f_code is check._simplex_member.__code__:
            fallbacks += 1

    sys.setprofile(observe)
    try:
        check.verify(ratio, matrix, sites, rule, edges, cones, 1)
    finally:
        sys.setprofile(None)
    print('total fallbacks', fallbacks)


if __name__ == '__main__':
    audit(Path(sys.argv[1]))
