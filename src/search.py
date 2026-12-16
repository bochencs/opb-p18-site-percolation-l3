import json
import os
import subprocess
import sys
from datetime import datetime
from fractions import Fraction
from pathlib import Path

from cones import blocks
from domino import certificate
from hull import solve


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'out'
BEST = OUT / 'best_certificate.json'
CHECK = ROOT / 'task_pack/tests/check.py'


def log(*items):
    print(datetime.now().isoformat(timespec='seconds'), *items, flush=True)


def atomic(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.tmp')
    temporary.write_text(text)
    temporary.replace(path)


def incumbent():
    return Fraction(json.loads(BEST.read_text())['p']) if BEST.exists() else Fraction(1, 2)


def verify(candidate):
    if not candidate:
        return False
    text = json.dumps(candidate, separators=(',', ':')) + '\n'
    trial = OUT / 'trial'
    atomic(trial / 'certificate.json', text)
    result = subprocess.check_output([sys.executable, CHECK, trial], text=True, timeout=3600)
    verdict = json.loads(result.splitlines()[-1])
    log('checker', result.strip())
    if not verdict['valid']:
        return False
    probability = Fraction(candidate['p'])
    if probability < incumbent():
        assert 1-probability == Fraction(verdict['bound_exact'])
        for path in (ROOT / 'submission/certificate.json', OUT / 'NEW_BEST.json', BEST):
            atomic(path, text)
        atomic(OUT / 'verdict.json', result)
        log('NEW BEST', 1-probability)
    return True


def refine(block):
    def candidate(probability):
        return solve(block, probability) or block.solve(probability)
    upper = None
    for value in ('0.44', '0.435', '0.43', '0.425', '0.42', '0.41', '0.40'):
        probability = Fraction(value)
        if probability >= incumbent():
            continue
        if verify(candidate(probability)):
            upper = probability
        elif upper:
            break
    if upper is None:
        upper = incumbent()
    lower = max(Fraction(39, 100), upper-Fraction(1, 100))
    for digits in range(3, 10):
        scale = 10**digits
        while (upper-lower)*scale > 2:
            middle = Fraction(int((lower+upper)*scale/2), scale)
            if verify(candidate(middle)):
                upper = middle
            else:
                lower = middle


def batch(seed, trials, probability, minimum, low=2, high=16):
    args = [str(value) for value in (seed, trials, probability, minimum, low, high)]
    log('start', *args)
    output = subprocess.run([OUT / 'screen2', *args], check=True, capture_output=True, text=True)
    totals = [0] * 5
    for line in output.stderr.splitlines():
        if line.startswith('STATS '):
            totals = [left+int(right) for left, right in zip(totals, line.split()[1:])]
    log('finished', *args, 'shapes,ports,laws,pass,projected', *totals)
    survivors = set()
    for line in output.stdout.splitlines():
        if line.startswith('PASS ') and len(line.split()) > 15:
            survivors.add(line)
    for line in sorted(survivors):
        log('candidate', line)
        for block in blocks(line):
            refine(block)


def main():
    atomic(OUT / 'search.pid', str(os.getpid()) + '\n')
    log('controller', os.getpid(), '20 OpenMP workers')
    if not verify(certificate(Fraction(240892009, 543514296))):
        raise RuntimeError('domino regression')
    first = '0.443211909553894'
    batch(19, 50, '0.44', 3, 3, 36)
    batch(20, -6, first, 3, 17, 64)
    batch(21, -10, first, 3)
    batch(22, -7, '0.44', 3, 17, 64)
    seed = 100
    while True:
        for probability in (first, '0.44', '0.435', '0.43', '0.425'):
            batch(seed, 240, probability, 3, 3, 48)
            seed += 1
        if seed == 105:
            batch(seed, -8, first, 3, 17, 64)
        if 110 <= seed <= 125:
            size = 13+(seed-110)//5
            batch(seed, -size, first, size, size, 16)


if __name__ == '__main__':
    main()
