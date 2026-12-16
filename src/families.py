from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from multiprocessing import Pool
import json

from cones import Block, check
from hull import solve


def rectangle(width, height):
    return list(product(range(width), range(height)))


def diamond(side, tilt, count):
    area = side**2+tilt**2
    sites = sorted(product(range(-5, 6), repeat=2), key=lambda site: sum((value-.25)**2 for value in site))
    chosen = {}
    for horizontal, vertical in sites:
        key = ((side*horizontal+tilt*vertical)%area, (tilt*horizontal-side*vertical)%area)
        chosen.setdefault(key, (horizontal, vertical))
    return list(chosen.values())[:count]


def examples():
    yield 'domino', rectangle(2, 1), [[1, 1], [1, -1]]
    yield 'L-det3', [(0, 0), (0, 1), (1, 0)], [[2, 1], [-1, 1]]
    yield 'cross', [(0, 0), (0, 1), (1, 0), (-1, 0), (0, -1)], [[2, 1], [1, -2]]
    yield 'fork24', [(0, 0), (-1, 1), (-1, -1), (1, 0), (2, 0), (3, 0)], [[-5, -2], [-2, 2]]
    yield 'path21', rectangle(6, 1), [[6, 0], [0, 1]]
    for width, height in [(3, 1), (2, 2), (3, 2), (3, 3), (5, 2), (4, 3), (7, 2), (4, 4)]:
        yield f'{width}x{height}', rectangle(width, height), [[width, 0], [0, height]]
    for matrix in [[[2, 1], [1, -2]], [[2, 1], [-1, 2]], [[2, 0], [1, 2]], [[2, 1], [0, 2]]]:
        yield 'shear', rectangle(2, 2), matrix
    for name, sites in [('L', rectangle(2, 2)[:-1]), ('I', rectangle(3, 1))]:
        for matrix in [[[2, 1], [1, -1]], [[2, 1], [0, 2]], [[2, 0], [1, 2]]]:
            yield name, sites, matrix
    yield 'T', [(1, 0), (0, 0), (2, 0), (1, 1)], [[3, 1], [0, 2]]
    yield 'Z', [(1, 0), (0, 0), (1, 1), (2, 1)], [[2, 1], [0, 2]]
    yield 'hexagon', [(1, 1), (0, 0), (0, 1), (1, 0), (1, 2), (2, 1), (2, 2)], [[3, 1], [1, 3]]
    yield 'octagon', [site for site in rectangle(4, 4) if any(value in (1, 2) for value in site)], [[4, 0], [0, 4]]
    for side, tilt, count in [(2, 1, 5), (2, 2, 7), (2, 2, 8), (3, 1, 10), (3, 2, 12), (3, 2, 13), (3, 3, 14), (3, 3, 16)]:
        yield 'diamond', diamond(side, tilt, count), [[side, tilt], [tilt, -side]]


def analyze(example):
    name, sites, matrix = example
    result = dict(name=name, template=sites, M=matrix)
    try:
        full = check.check_structure(matrix, sites, None)
    except check.Bad as error:
        return dict(result, rejected=str(error))
    size = len(sites)
    masks = [(check.core_mask(sites, 'largest', mask), mask.bit_count()) for mask in range(1 << size)]
    counts = Counter(masks)
    ports = sorted({idx for edges in full for pair in edges for idx in pair})
    best = None
    upper = Fraction()
    powers = [Fraction(14, 25)**num for num in range(7)]
    histogram = Counter()
    for count in range(1, min(len(ports), 6)+1):
        for subset in combinations(ports, count):
            selected = sum(1 << idx for idx in subset)
            edges = [[pair for pair in pairs if set(pair)<=set(subset)] for pairs in full]
            if not all(edges) or len({idx for pairs in edges for pair in pairs for idx in pair}) != count:
                continue
            faces = [sum(1 << idx for idx in {pair[end] for pair in pairs}) for end in range(2) for pairs in edges]
            priority = (min(face.bit_count() for face in faces), sum(map(int.bit_count, faces)), sum(map(len, edges)))
            types = set()
            for mask, opened in counts:
                types.add(mask & selected)
                if len(types)>check.MAX_TYPES+1:
                    break
            if len(types)>check.MAX_TYPES+1:
                continue
            histogram[len(types)-1] += 1
            bound = min(1-powers[left.bit_count()]-powers[right.bit_count()]+powers[(left|right).bit_count()]
                        for left, right in zip(faces[:2], faces[2:]))
            upper = max(upper, bound)
            priority = (bound, *priority)
            if not best or priority>best[0]:
                best = priority, faces, edges
    if not best:
        return dict(result, rejected='no legal port set')
    priority, faces, edges = best
    block = Block(matrix, sites, 'largest', edges)
    result.update(K=len(block.ones), edges=edges, faces=faces, all_support_upper_044=str(upper), portsets_by_K=histogram)
    for value in ['0.44', '0.435', '0.43']:
        probability = Fraction(value)
        mass = [probability**opened*(1-probability)**(size-opened) for opened in range(size+1)]
        crossings = [sum((number*mass[opened] for (mask, opened), number in counts.items()
                          if mask & faces[axis] and mask & faces[axis+2]), Fraction()) for axis in range(2)]
        trace = []
        certificate = solve(block, probability, trace=trace)
        status = 'closed' if certificate else 'straight' if min(crossings)<1-probability else trace[0][0] if trace else 'unresolved'
        result[value] = dict(WE=str(crossings[0]), SN=str(crossings[1]), status=status, witness=trace)
    return result


if __name__ == '__main__':
    with Pool(12) as pool:
        for record in pool.imap(analyze, examples()):
            print(json.dumps(record), flush=True)
