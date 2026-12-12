import argparse
import math
from collections import Counter
from common import *

def remainder(a,b):
    if b <= 0:
        raise ValueError('деление на нулевой многочлен')
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a

def poly_mul(a,b):
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res

def poly_str(a):
    return ' + '.join('1' if i == 0 else 'x' if i == 1 else f'x^{i}' for i in range(a.bit_length()-1,-1,-1) if a >> i & 1) or '0'

class Field:
    def __init__(self,m,poly):
        if not 3 <= m <= 10:
            raise ValueError('m должно лежать в [3, 10]')
        if type(poly) is not int or poly.bit_length() != m+1:
            raise ValueError('неверная степень многочлена')
        for d in range(1,m//2+1):
            for divisor in range(1<<d,1<<(d+1)):
                if remainder(poly,divisor) == 0:
                    raise ValueError('многочлен приводим')
        self.m,self.poly,self.N = m,poly,(1<<m)-1
        self.exp = []
        self.log = {}
        a = 1
        for i in range(self.N):
            if a in self.log:
                raise ValueError('корень не примитивен')
            self.exp.append(a)
            self.log[a] = i
            a = remainder(a<<1,poly)
        if a != 1 or len(self.log) != self.N:
            raise ValueError('корень не примитивен')
        self.exp *= 2

    def mul(self,a,b):
        if a == 0 or b == 0:
            return 0
        return self.exp[self.log[a] + self.log[b]]

    def div(self,a,b):
        if not b:
            raise ValueError('деление на нуль')
        if a == 0:
            return 0
        return self.exp[(self.log[a] - self.log[b]) % self.N]

    def parse(self,s):
        if s.startswith('a^') or s.startswith('alpha^'):
            return self.exp[int(s.split('^')[1])%self.N]
        if s in ('0','1'):
            return int(s)
        return vector(s,self.m)

    def show(self,a):
        return bits(a,self.m) + (f' (alpha^{self.log[a]})' if a else ' (нуль)')


def get_field(m,config):
    return Field(m,read_json(config)[str(m)])

def make_bch(f,t,verbose=False):
    if not 1 <= t or 2*t >= f.N:
        raise ValueError('нужно 1 <= t и 2t < N')
    g = 1
    seen = set()
    for j in range(1,2*t,2):
        cls = [j]
        a = 2*j%f.N
        while a != j:
            cls.append(a)
            a = 2*a%f.N
        coeff = [1]
        for i in cls:
            new = [0]*(len(coeff)+1)
            for k,c in enumerate(coeff):
                new[k] ^= f.mul(c,f.exp[i])
                new[k+1] ^= c
            coeff = new
        if any(c not in (0,1) for c in coeff):
            raise ValueError('минимальный многочлен не двоичный')
        p = sum(c<<i for i,c in enumerate(coeff))
        duplicate = p in seen
        if verbose:
            print(f'j={j}, класс={cls}, M={poly_str(p)}' + (' (повтор)' if duplicate else ''))
        if not duplicate:
            g = poly_mul(g,p)
            seen.add(p)
    K = f.N-g.bit_length()+1
    if K < 1:
        raise ValueError('K < 1')
    return dict(m=f.m,poly=f.poly,t=t,N=f.N,K=K,g=g)

def load_bch(path):
    c = read_json(path)
    f = Field(c['m'],c['poly'])
    if c != make_bch(f,c['t']):
        raise ValueError('повреждено описание кода БЧХ')
    return c,f

def encode(u,c):
    x = u << (c['N']-c['K'])
    return x ^ remainder(x,c['g'])

def spectrum(c):
    K = c['K']
    if K > 21:
        raise ValueError('для спектра требуется K <= 21')
    rows = [encode(1<<i,c) for i in range(K)]
    spec = Counter({0:1})
    x = 0
    # код Грея: между соседними сообщениями меняется один бит
    for i in range(1,1<<K):
        x ^= rows[(i & -i).bit_length()-1]
        spec[x.bit_count()] += 1
    return dict(sorted(spec.items()))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--variant',action='store_true')
    parser.add_argument('--mode',type=int,choices=[1,2,3,4])
    parser.add_argument('--m',type=int,default=6)
    parser.add_argument('--t',type=int,default=4)
    parser.add_argument('--config',default=str(Path(__file__).resolve().parent.parent/'tests_data/primitive.json'))
    parser.add_argument('--file')
    parser.add_argument('--code-out',default='bch.json')
    parser.add_argument('--table',action='store_true')
    parser.add_argument('--spectrum',action='store_true')
    parser.add_argument('--beta')
    parser.add_argument('--gamma')
    parser.add_argument('--u')
    args = parser.parse_args()
    if args.variant:
        print('Вариант:',VARIANT)
        return
    if args.mode == 4 or (args.spectrum and args.file):
        c,f = load_bch(args.file)
    else:
        f = get_field(args.m,args.config)
    if args.mode == 1:
        print('Примитивный многочлен:',poly_str(f.poly))
        print('Степень, неприводимость и примитивность проверены')
        if args.table:
            for i in range(f.N):
                print(i,'|',bits(f.exp[i],f.m))
    elif args.mode == 2:
        a,b = f.parse(args.beta),f.parse(args.gamma)
        print('Сумма:',f.show(a^b))
        print('Произведение:',f.show(f.mul(a,b)))
        print('Частное:',f.show(f.div(a,b)) if b else 'деление на нуль невозможно')
        print('Корень:',f.show(f.exp[(f.log[a]*(1<<(f.m-1)))%f.N] if a else 0))
        print('Порядок:',f.N//math.gcd(f.N,f.log[a]) if a else 'не определён')
    elif args.mode == 3:
        c = make_bch(f,args.t,True)
        print('g(x):',poly_str(c['g']))
        print('N:',c['N'],'; K:',c['K'],'; delta:',2*c['t']+1)
        save_json(args.code_out,c)
    elif args.mode == 4:
        x = encode(vector(args.u,c['K']),c)
        print('Кодовое слово:',bits(x,c['N']))
        print('Остаток:',remainder(x,c['g']))
    elif args.spectrum and not args.file:
        c = make_bch(f,args.t)
    elif not args.spectrum:
        raise ValueError('укажите режим')
    if args.spectrum:
        spec = spectrum(c)
        print('Спектр:',spec)
        print('d:',min(i for i in spec if i),'; delta:',2*c['t']+1)

if __name__ == '__main__':
    run(main)
