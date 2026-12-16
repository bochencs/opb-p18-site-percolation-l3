import hashlib
import json
import re
from datetime import datetime
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AXES = 'ENWS'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def manifest():
    files = {path.relative_to(ROOT).as_posix(): path for path in ROOT.rglob('*')
             if path.is_file() and not {'.git', '__pycache__'}.intersection(path.relative_to(ROOT).parts)
             and path != ROOT / 'SHA256SUMS'}
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        require(name in files, f'unexpected or repeated file: {name}')
        path = files.pop(name)
        require(path.resolve() == path and hashlib.sha256(path.read_bytes()).hexdigest() == digest, name)
    require(not files, f'unlisted: {list(files)}')


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'duplicate JSON key')
    return result


def invalid(token):
    raise ValueError(token)


def certificate():
    raw = (ROOT / 'submission/certificate.json').read_bytes()
    require(len(raw) <= 4 * 2**20, 'file size')
    data = json.loads(raw.decode('utf8'), object_pairs_hook=unique, parse_float=invalid,
                      parse_constant=invalid, parse_int=lambda token: int(token) if len(token.lstrip('-')) <= 40 else invalid(token))
    require(set(data) == {'M', 'template', 'core_rule', 'p', 'cones'}, 'certificate keys')
    for key, expected in [('M', [[1, 1], [1, -1]]), ('template', [[0, 0], [1, 0]])]:
        require(data[key] == expected and all(type(value) is int for row in data[key] for value in row), key)
    require(data['core_rule'] == 'first', 'core rule')
    require(re.fullmatch('[0-9]{1,9}/[0-9]{1,9}', data['p']), 'probability format')
    probability = Fraction(data['p'])
    require(0 < probability < 1 and str(probability) == data['p'], 'probability')
    cones = data['cones']
    require(set(cones) == {'S', 'U'}, 'cone keys')
    for directions in cones.values():
        require(set(directions) == set(AXES), 'directions')
        for rays in directions.values():
            require(type(rays) is list and len(rays) == 2, 'expected two rays')
            for ray in rays:
                require(type(ray) is list and len(ray) == 3 and any(ray) and
                        all(type(value) is int and 0 <= value < 10**40 for value in ray), 'ray')
    return probability, cones['S'], cones['U']


def member(vector, rays):
    left, right = rays
    for first, second in [(0, 1), (0, 2), (1, 2)]:
        determinant = left[first]*right[second] - left[second]*right[first]
        if determinant:
            alpha = Fraction(vector[first]*right[second] - vector[second]*right[first], determinant)
            beta = Fraction(left[first]*vector[second] - left[second]*vector[first], determinant)
            require(alpha >= 0 and beta >= 0 and
                    all(alpha*low + beta*high == value for low, high, value in zip(left, right, vector)), 'cone membership')
            return
    raise ValueError('dependent rays')


def verify_domino(probability, sent, incoming):
    closed = 1 - probability
    masses = (probability*closed, probability*closed, probability**2)
    types = range(3)
    steps = 0
    slacks = []
    events = [tuple(outcome for outcome in range(8) if mask >> outcome & 1) for mask in range(1, 255)]
    events = [event for event in events if all(outcome | extra in event for outcome in event for extra in range(8))]
    require(len(events) == 18, 'upsets')

    def linked(axis, parent, child):
        return (parent, child) != ((0, 1) if axis in 'EN' else (1, 0))

    def weighted(rays):
        return [masses[index]*prod(ray[index] for ray in rays) for index in types]

    def forward(axis, weights):
        return [sum(weights[child] for child in types if linked(axis, parent, child)) for parent in types]

    def chance(event, rates):
        return sum(prod(rate if outcome >> bit & 1 else 1-rate for bit, rate in enumerate(rates)) for outcome in event)

    hits = {axis: forward(axis, masses) for axis in AXES}
    for axis, back in zip(AXES, 'WSEN'):
        require(hits[axis][2] >= closed, 'R')
        member([1-value for value in hits[axis]], sent[axis])
        member(hits[axis], sent[axis])
        member([int(linked(axis, 2, child)) for child in types], incoming[axis])
        children = [other for other in AXES if other != back]
        for rays in product(*(sent[other] for other in children)):
            member(forward(axis, weighted(rays)), sent[axis])
            steps += 1
        for target in children:
            siblings = [sent[other] for other in children if other != target]
            for rays in product(incoming[axis], *siblings):
                weights = weighted(rays)
                member([sum(weights[parent] for parent in types if linked(target, parent, child))
                        for child in types], incoming[target])
                steps += 1
        for event in events:
            expected = chance(event, [closed]*3)
            rates = [chance(event, [hits[other][index] for other in children]) for index in types]
            for ray in incoming[axis]:
                weights = weighted([ray])
                slacks.append(sum(weight*rate for weight, rate in zip(weights, rates))/sum(weights) - expected)
    require(steps == 128 and steps <= 27648 and len(slacks) == 144 and min(slacks) >= 0, 'closure or D')


def check_boundary():
    low = Fraction(262586463, 592462561)
    high = Fraction(240892009, 543514296)
    require(high.numerator*low.denominator - low.numerator*high.denominator == 1 and
            low.denominator + high.denominator > 999999999, 'Farey gap')
    for endpoint in (low, high):
        closed = 1 - endpoint
        ratio = (closed**2-endpoint**2)/(endpoint**2-closed**4) - endpoint/closed
        require(0 < ratio < 1 and ((1-ratio)*(1+endpoint+closed*ratio**2) >= 1) == (endpoint == high), 'endpoint')
    sharp = json.loads((ROOT / 'results/sharp_verdict.json').read_bytes(), object_pairs_hook=unique)
    require(sharp['valid'] is True and sharp['score'] == 31.8685 and sharp['milestone'] == 'L3' and
            sharp['bound_exact'] == str(1-high) and sharp['bound'] == float(1-high), 'sharp verdict')


def archive(probability):
    raw = (ROOT / 'results/verdict.json').read_bytes()
    require(raw == (ROOT / 'results/official_check_output.txt').read_bytes(), 'checker stdout')
    bound = 1 - probability
    require(bound == Fraction(248679644, 446632477), 'release bound')
    verdict = json.loads(raw, object_pairs_hook=unique, parse_constant=invalid)
    require(verdict.get('valid') is True and verdict == dict(valid=True, level='L3', milestone='L3', score=31.8685,
            score_strict=31.8685, milestone_strict='L3', score_xue=30.0, milestone_xue='L3',
            bound=float(bound), bound_exact=str(bound), records_version='9462f211ec4a',
            message=f'certified p_c(site, Z^2) >= {float(bound):.9f} (= 1 - {probability}); 3 types, 128 closure instances verified (records: built-in copy)'), 'verdict')
    families = [json.loads(line) for line in (ROOT / 'results/families.jsonl').read_text().splitlines()]
    legal = [row for row in families if row['name'] != 'domino' and 'rejected' not in row]
    require(len(legal) == 31 and sum(sum(row['portsets_by_K'].values()) for row in legal) == 976 and
            max(Fraction(row['all_support_upper_044']) for row in legal) == Fraction(8569, 15625), 'geometry summary')
    pending = set()
    previous = None
    counts = [0, 0]
    for line in (ROOT / 'trace/solver_trace.jsonl').read_text().splitlines():
        row = json.loads(line, object_pairs_hook=unique, parse_constant=invalid)
        stamp = datetime.fromisoformat(row['timestamp'].replace('Z', '+00:00'))
        require(previous is None or previous <= stamp, 'trace chronology')
        previous = stamp
        require(row['kind'] in {'call', 'output', 'message'} and isinstance(row['text'], str), 'trace record')
        if row['kind'] == 'call':
            counts[row['session']-1] += 1
            pending.add(row['id'])
        elif row['kind'] == 'output':
            pending.remove(row['id'])
    require(not pending and counts == [52, 36], 'trace pairs')


if __name__ == '__main__':
    manifest()
    probability, sent, incoming = certificate()
    verify_domino(probability, sent, incoming)
    check_boundary()
    archive(probability)
    print('PASS: 248679644/446632477 | L3 31.8685 | 128 closures | 144 domination tests | 88 tool pairs')
