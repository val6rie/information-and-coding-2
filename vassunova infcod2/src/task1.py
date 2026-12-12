import argparse
import math
import time
from collections import deque, Counter
from common import *

def syndrome(x, cols):
    s = 0
    for i, col in enumerate(cols):
        if x & (1 << i):
            s ^= col
    return s

def leaders(cols, r):
    if not 1 <= r <= 16:
        raise ValueError('число проверочных символов должно быть от 1 до 16')
    # BFS по графу синдромов: ребро соответствует изменению одной координаты
    table = [-1] * (1 << r)
    table[0] = 0
    queue = deque([0])
    while queue:
        s = queue.popleft()
        for i, col in enumerate(cols):
            v = s ^ col
            if table[v] == -1:
                table[v] = table[s] ^ (1 << i)
                queue.append(v)
    if -1 in table:
        raise ValueError('проверочная матрица не полноранговая')
    return table

def distance(cols, r):
    # кратчайшая непустая зависимость столбцов, DP по уже обработанным координатам
    inf = len(cols)+1
    dp = [inf] * (1 << r)
    dp[0] = 0
    d = inf
    for col in cols:
        d = min(d, dp[col]+1)
        if d == 1:
            return d
        new = dp.copy()
        for s in range(len(dp)):
            new[s] = min(dp[s], dp[s ^ col] + 1)
        dp = new
    return d

def make_code(n, k, seed, rows=None):
    if not 1 <= k < n or n-k > 16:
        raise ValueError('нужно 1 <= k < n и n-k <= 16')
    r = n-k
    if rows is None:
        rng = random.Random(seed)
        rows = [(1 << i) | (rng.getrandbits(r) << k) for i in range(k)]
    if len(rows) != k or any(row < 0 or row >= 1 << n or row & ((1 << k)-1) != 1 << i for i, row in enumerate(rows)):
        raise ValueError('матрица G не систематическая')
    cols = [row >> k for row in rows] + [1 << i for i in range(r)]
    return dict(n=n, k=k, G=rows, H=cols, leaders=leaders(cols, r))

def encode(u, code):
    return syndrome(u, code['G'])

def stats(code, p):
    n, k = code['n'], code['k']
    spec = Counter(x.bit_count() for x in code['leaders'])
    pe = 1-sum(a*p**i*(1-p)**(n-i) for i,a in spec.items())
    return spec, pe

def load_code(path):
    c = read_json(path)
    check = make_code(c['n'], c['k'], 0, c['G'])
    if c != check:
        raise ValueError('повреждено описание кода')
    return c

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--variant', action='store_true')
    parser.add_argument('--mode', type=int, choices=[1,2,3,4])
    parser.add_argument('--n', type=int, default=31)
    parser.add_argument('--k', type=int, default=16)
    parser.add_argument('--r', type=int, default=15)
    parser.add_argument('--w', type=int, default=4)
    parser.add_argument('--p', default='1/30')
    parser.add_argument('--eps', default='1e-4')
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--file')
    parser.add_argument('--matrix')
    parser.add_argument('--code-out', default='code.json')
    parser.add_argument('--u')
    parser.add_argument('--y')
    parser.add_argument('--error')
    parser.add_argument('--channel', action='store_true')
    parser.add_argument('--simulate', type=int)
    parser.add_argument('--prange-bound', action='store_true')
    args = parser.parse_args()
    start = time.perf_counter()
    if args.variant:
        print('Вариант:', VARIANT)
        return
    if args.prange_bound:
        n,r,w = args.n,args.r,args.w
        if not 1 <= r < n or not 0 <= w <= r:
            raise ValueError('некорректные n, r, w')
        a = Fraction(math.comb(n,w),math.comb(r,w))
        print('Строк:', 2**r, '\nA:', a, '\nБит:', n*2**r, '\nA*r^2*n:', a*r*r*n)
        return
    p = probability(args.p)
    if args.simulate is not None:
        if args.simulate < 1:
            raise ValueError('T должно быть >= 1')
        c = load_code(args.file)
        rng = random.Random(args.seed)
        errors = 0
        for _ in range(args.simulate):
            u = rng.getrandbits(c['k'])
            y = encode(u,c) ^ noise(c['n'],p,rng)
            fixed = y ^ c['leaders'][syndrome(y,c['H'])]
            errors += (fixed & ((1 << c['k'])-1)) != u
        pe = stats(c,p)[1]
        freq = Fraction(errors,args.simulate)
        print(f'T={args.simulate}, seed={args.seed}, ошибок={errors}, частота={float(freq)}, отклонение={float(abs(freq-pe))}')
    elif args.mode == 1:
        if args.matrix:
            lines = Path(args.matrix).read_text().splitlines()
            if not lines:
                raise ValueError('пустая матрица')
            n,k = len(lines[0]),len(lines)
            c = make_code(n,k,args.seed,[vector(row,n) for row in lines])
        else:
            n,k = args.n,args.k
            c = make_code(n,k,args.seed)
        r = n-k
        print('G:')
        for row in c['G']:
            print(bits(row,n))
        print('H:')
        for i in range(r):
            print(''.join(str(col >> i & 1) for col in c['H']))
        d = distance(c['H'],r)
        spec,pe = stats(c,p)
        print('d:',d,'; исправляемых ошибок:',(d-1)//2)
        print('Спектр:',[spec[i] for i in range(n+1)])
        print('Сумма:',sum(spec.values()),'=',2**r)
        print('Pe:',pe,'=',float(pe))
        th = max(i for i in range(n+1) if sum(math.comb(n,j) for j in range(i+1)) <= 2**r)
        vg = max(i for i in range(2,n+1) if sum(math.comb(n-1,j) for j in range(i-1)) < 2**r)
        print('Граница Хэмминга:',2*th+2,'; Синглтона:',r+1,'; Варшамова-Гильберта:',vg)
        if r <= 4:
            for s,e in enumerate(c['leaders']):
                print(bits(s,r),'—',bits(e,n))
        save_json(args.code_out,c)
    elif args.mode == 2:
        c = load_code(args.file)
        if args.error is not None and args.channel:
            raise ValueError('выберите один источник ошибок')
        x = encode(vector(args.u,c['k']),c)
        e = 0
        if args.error is not None:
            e = vector(args.error, c['n'])
        elif args.channel:
            e = noise(c['n'], p, random.Random(args.seed))
        print('Кодовое слово:',bits(x,c['n']),'\nОшибка:',bits(e,c['n']),'\nПринято:',bits(x^e,c['n']))
    elif args.mode == 3:
        c = load_code(args.file)
        y = vector(args.y,c['n'])
        s = syndrome(y,c['H'])
        e = c['leaders'][s]
        print('Синдром:',bits(s,c['n']-c['k']),'\nЛидер:',bits(e,c['n']),'\nИсправлено:',bits(y^e,c['n']),'\nСообщение:',bits((y^e)&((1<<c['k'])-1),c['k']))
    elif args.mode == 4:
        eps = Fraction(args.eps)
        if args.n < 2 or not 0 < eps < 1:
            raise ValueError('некорректные n или eps')
        best = None
        for k in range(args.n-1,max(1,args.n-16)-1,-1):
            c = make_code(args.n,k,args.seed)
            pe = stats(c,p)[1]
            print(k,'|',pe,'|',float(pe))
            if best is None and pe <= eps:
                best = k
        if best is None:
            print('Подходящего кода в выборке нет')
        else:
            pf = float(p)
            print('k:',best,'; R:',best/args.n,'; c(p):',1+pf*math.log2(pf)+(1-pf)*math.log2(1-pf))
    else:
        raise ValueError('укажите режим')
    print(f'Время: {time.perf_counter()-start:.6f} с',file=sys.stderr)

if __name__ == '__main__':
    run(main)
