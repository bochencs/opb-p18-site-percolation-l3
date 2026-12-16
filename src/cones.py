from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'task_pack/tests'))
import check


def primitive(values):
    divisor = gcd(*values) or 1
    return tuple(value // divisor for value in values)


class Block:
    def __init__(self, matrix, sites, rule, edges):
        self.data = dict(M=matrix, template=sites, core_rule=rule, edges=dict(zip('EN', edges)))
        check.check_structure(matrix, sites, edges)
        types, self.counts, self.links, self.root = check.build_types(sites, rule, edges)
        self.size = len(sites)
        self.ones = (1,) * len(types)
        self.bases = []
        self.groups = []
        for relation in self.links:
            columns = list(zip(*relation))
            basis = sorted(set(column for column in columns if any(column)))
            self.bases.append(basis)
            self.groups.append([[idx for idx, column in enumerate(columns) if column == ray] for ray in basis])

    def weights(self, probability):
        opened, total = probability.as_integer_ratio()
        mass = [opened**num * (total-opened)**(self.size-num) for num in range(self.size+1)]
        return [sum(map(int.__mul__, row, mass)) for row in self.counts], total**self.size

    def solve(self, probability, scale=10**22):
        weights, denominator = self.weights(probability)
        hits = [[sum(map(int.__mul__, row, weights)) for row in relation] for relation in self.links]
        if any(Fraction(row[self.root], denominator) < 1-probability for row in hits):
            return None
        if max(map(len, self.bases)) > 11:
            return None
        cones = {}
        for kind in 'SU':
            floors, extras = [], []
            for direction in range(4):
                axis = direction if kind == 'S' else direction ^ 2
                initial = [sum(weights[idx] for idx in group) for group in self.groups[axis]]
                floors.append([value*scale//sum(initial) for value in initial])
                if kind == 'S':
                    extras.append(primitive([denominator-hit for hit in hits[direction]]))
                else:
                    extras.append(tuple(self.links[direction][self.root]))
            if any(max(ray) >= 10**40 for ray in extras):
                return None
            for iteration in range(160):
                rays = []
                for direction, bounds in enumerate(floors):
                    axis = direction if kind == 'S' else direction ^ 2
                    basis = self.bases[axis]
                    center = [sum(map(int.__mul__, row, bounds)) for row in zip(*basis)]
                    slack = scale-sum(bounds)
                    vertices = [primitive([base+slack*value for base, value in zip(center, ray)]) for ray in basis]
                    rays.append(list(dict.fromkeys([extras[direction]] + vertices)))
                changed = False
                for direction, bounds in enumerate(floors):
                    axis = direction if kind == 'S' else direction ^ 2
                    for families in inputs(kind, direction, rays, cones):
                        for factors in product(*families):
                            mass = [prod(row) for row in zip(weights, *factors)]
                            image = [sum(mass[idx] for idx in group) for group in self.groups[axis]]
                            total = sum(image)
                            if not total:
                                continue
                            for idx, value in enumerate(image):
                                if value*scale < bounds[idx]*total:
                                    bounds[idx] = value*scale//total
                                    changed = True
                if not changed:
                    cones[kind] = dict(zip('ENWS', rays))
                    break
            else:
                return None
        return dict(self.data, p=str(probability), cones=cones)


def inputs(kind, direction, rays, cones):
    if kind == 'S':
        yield [rays[other] for other in range(4) if other != direction ^ 2]
    else:
        for parent in range(4):
            if direction != parent ^ 2:
                yield [rays[parent]] + [cones['S'][name] for idx, name in enumerate('ENWS')
                                        if idx not in (parent ^ 2, direction)]


def blocks(line):
    east, down, north, up, largest, *rest = map(int, line.split()[2:])
    matrix = [[east, north], [down, up]]
    faces = rest[:4]
    sites = list(zip(rest[4::2], rest[5::2]))
    full = check.check_structure(matrix, sites, None)
    choices = []
    for direction, pairs in enumerate(full):
        left, right = faces[direction], faces[direction+2]
        pairs = [(src, dst) for src, dst in pairs if left >> src & 1 and right >> dst & 1]
        choices.append(covers(pairs, left, right))
    for edges in product(*choices):
        yield Block(matrix, sites, 'largest' if largest else 'first', edges)


def covers(pairs, left, right):
    for subset in range((1 << len(pairs))-1, 0, -1):
        edges = [pair for idx, pair in enumerate(pairs) if subset >> idx & 1]
        if sum(1 << src for src in {pair[0] for pair in edges}) != left:
            continue
        if sum(1 << dst for dst in {pair[1] for pair in edges}) == right:
            yield edges
