from fractions import Fraction
from itertools import combinations, product
from math import lcm, prod

from cones import check, inputs, primitive


def dot(left, right):
    return sum(map(int.__mul__, left, right))


def member(rays, point):
    if not any(point) or point in rays:
        return True
    eligible = [ray for ray in rays if all(value or not entry for value, entry in zip(point, ray))]
    if not eligible:
        return False
    if len(eligible) == 1:
        return False
    return check._simplex_member(eligible, point) is not None


def insert(rays, point):
    if member(rays, point):
        return False
    rays.append(point)
    for old in rays[:-1]:
        if member([ray for ray in rays if ray != old], old):
            rays.remove(old)
    return True


def merge(rays, constraints):
    def distance(pair):
        left, right = pair
        return sum(abs(a/sum(left)-b/sum(right)) for a, b in zip(left, right))
    for left, right in sorted(combinations(rays, 2), key=distance):
        others = [ray for ray in rays if ray not in (left, right)]
        size = len(left)
        zero = (0,)*size
        padding = (0,)*len(constraints)
        columns = []
        for idx in range(size):
            unit = tuple(int(pos == idx) for pos in range(size))
            columns.append(unit + unit + tuple(row[idx] for row in constraints))
        columns.extend(ray + zero + padding for ray in others)
        columns.extend(zero + ray + padding for ray in others)
        columns.append(zero + tuple(-value for value in right) + padding)
        for idx in range(len(constraints)):
            columns.append(zero + zero + tuple(-int(pos == idx) for pos in range(len(constraints))))
        solution = check._simplex_member(columns, left + zero + padding)
        if solution is None:
            continue
        scale = lcm(*(value.denominator for value in solution[:size]))
        new = primitive([int(value*scale) for value in solution[:size]])
        proposed = others + [new]
        if any(new) and all(dot(row, new)>0 for row in constraints) and all(member(proposed, ray) for ray in (left, right)):
            return proposed
    return None


def domination(weights, denominator, hits, probability, direction):
    children = [axis for axis in range(4) if axis != direction ^ 2]
    opened, total = probability.as_integer_ratio()
    outcomes = []
    for outcome in range(8):
        count = outcome.bit_count()
        expected = (total-opened)**count * opened**(3-count)
        row = []
        for idx, weight in enumerate(weights):
            actual = prod(hits[axis][idx] if outcome >> bit & 1 else denominator-hits[axis][idx]
                          for bit, axis in enumerate(children))
            row.append(weight*(actual*total**3-expected*denominator**3))
        outcomes.append(row)
    return [primitive([sum(column) for column in zip(*(outcomes[idx] for idx in event))])
            for event in check.upsets3()]


def expand(rays, constraints, scale):
    result = []
    for ray in rays:
        quotients = [divmod(value*scale, max(ray)) for value in ray]
        corners = [primitive([base+int(rest>cut) for base, rest in quotients])
                   for cut in sorted({0, *(rest for base, rest in quotients)})]
        if any(dot(row, corner)<=0 for row in constraints for corner in corners):
            corners = [ray]
        for corner in corners:
            insert(result, corner)
    return result


def solve(block, probability, rounds=32, widen=True, trace=None):
    weights, denominator = block.weights(probability)
    hits = [[dot(row, weights) for row in relation] for relation in block.links]
    if any(Fraction(row[block.root], denominator)<1-probability for row in hits):
        if trace is not None:
            trace.append(('R', 0))
        return None
    rows = [domination(weights, denominator, hits, probability, direction) for direction in range(4)]
    cones = {'S': {}, 'U': {}}
    for direction, name in enumerate('ENWS'):
        sent = []
        insert(sent, primitive([denominator-value for value in hits[direction]]))
        insert(sent, primitive(hits[direction]))
        cones['S'][name] = sent
        cones['U'][name] = [tuple(block.links[direction][block.root])]
    for step in range(rounds):
        updated = {'S': {}, 'U': {}}
        changed = False
        for kind in 'US':
            families = list(cones[kind].values())
            for direction, name in enumerate('ENWS'):
                constraints = rows[direction] if kind == 'U' else []
                rays = families[direction].copy()
                axis = direction if kind == 'S' else direction ^ 2
                if any(dot(row, ray)<=0 for row in constraints for ray in rays):
                    if trace is not None:
                        trace.append(('D', step, name))
                    return None
                grew = False
                for choices in inputs(kind, direction, families, cones):
                    for factors in product(*choices):
                        mass = [prod(values) for values in zip(weights, *factors)]
                        point = primitive([dot(row, mass) for row in block.links[axis]])
                        if not any(point):
                            continue
                        if any(dot(row, point)<=0 for row in constraints):
                            if trace is not None:
                                trace.append(('D', step+1, name, point))
                            return None
                        grew |= insert(rays, point)
                if grew and widen:
                    rays = expand(rays, constraints, 10**11)
                while len(rays)>check.MAX_GENS:
                    rays = merge(rays, constraints)
                    if rays is None:
                        return None
                if any(max(ray)>=10**check.MAX_DIGITS for ray in rays):
                    return None
                updated[kind][name] = rays
                changed |= grew
        cones = updated
        if not changed:
            return dict(block.data, p=str(probability), cones=cones)
    return None
