import json
from fractions import Fraction
from pathlib import Path

from domino import certificate


def generate():
    result = certificate(Fraction(197952833, 446632477), 10**13)
    for directions in result['cones'].values():
        for rays in directions.values():
            rays[:] = rays[:2][::-1]
    return json.dumps(result).encode('ascii')


if __name__ == '__main__':
    target = Path(__file__).resolve().parents[1] / 'submission' / 'certificate.json'
    target.parent.mkdir(exist_ok=True)
    target.write_bytes(generate())
