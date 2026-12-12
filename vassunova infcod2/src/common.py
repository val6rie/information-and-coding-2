import json
import sys
import random
from fractions import Fraction
from pathlib import Path

VARIANT = 's=5, r=15, n=31, k=16, m=6, N=63, p=1/30, t=4, delta=9, eps=1e-4'

def bits(x, n):
    return format(x, f'0{n}b')[::-1]

def vector(text, n=None):
    if not isinstance(text, str) or not text or any(c not in '01' for c in text) or (n is not None and len(text) != n):
        raise ValueError('некорректный двоичный вектор')
    return int(text[::-1], 2)

def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))

def save_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding='utf-8')

def probability(text):
    p = Fraction(text)
    if not 0 < p < Fraction(1, 2):
        raise ValueError('p должна лежать в (0, 1/2)')
    return p

def noise(n, p, rng):
    return sum(1 << i for i in range(n) if rng.randrange(p.denominator) < p.numerator)

def run(main):
    try:
        main()
    except (Exception, KeyboardInterrupt) as e:
        print(f'Ошибочка! {e}', file=sys.stderr)
        sys.exit(2)
