from fractions import Fraction
from math import gcd


def admissible(probability):
    complement = 1-probability
    gap = probability**2-complement**4
    if gap <= 0:
        return False
    required = (complement**2-probability**2)/gap-probability/complement
    if required <= 0:
        return True
    return required <= 1 and required <= 1-1/(1+probability+complement*required**2)


def optimum(limit=999999999):
    lower, upper = Fraction(2, 5), Fraction(1, 2)
    while lower.denominator+upper.denominator <= limit:
        middle = Fraction(lower.numerator+upper.numerator, lower.denominator+upper.denominator)
        if admissible(middle):
            upper = middle
        else:
            lower = middle
    return upper


def certificate(probability, scale=10**24):
    opened, total = probability.as_integer_ratio()
    closed = total - opened
    sent = 0
    for iteration in range(160):
        weight = closed * sent**2 + opened * scale**2
        sent = scale * weight // (total * scale**2 + weight)
    cones = {'S': {}, 'U': {}}
    for direction in 'ENWS':
        def ray(left, right, last):
            divisor = gcd(left, right, last)
            pair = [left // divisor, right // divisor]
            return (pair if direction in 'EN' else pair[::-1]) + [last // divisor]
        cones['S'][direction] = [ray(total, closed, closed), ray(sent, scale, scale), ray(1, 1, 1)]
        cones['U'][direction] = [ray(1, 1, 1), ray(scale, sent, scale)]
    return dict(M=[[1, 1], [1, -1]], template=[[0, 0], [1, 0]], core_rule='first',
                p=str(probability), cones=cones)


if __name__ == '__main__':
    import json
    import sys
    print(json.dumps(certificate(Fraction(sys.argv[1]) if len(sys.argv)>1 else optimum())))
