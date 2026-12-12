import argparse
import math
import time
from common import *
from task1 import leaders
from task2 import get_field, load_bch, encode, remainder

def solve(matrix,L,f):
    # Гаусс над полем: свободные переменные полагаются равными нулю
    rows = [row[:] for row in matrix]
    pivots = []
    pos = 0
    for col in range(L):
        pivot = None
        for i in range(pos, len(rows)):
            if rows[i][col]:
                pivot = i
                break
        if pivot is None:
            continue
        rows[pos],rows[pivot] = rows[pivot],rows[pos]
        a = rows[pos][col]
        rows[pos] = [f.div(v,a) for v in rows[pos]]
        for i,row in enumerate(rows):
            if i != pos and row[col]:
                b = row[col]
                rows[i] = [v ^ f.mul(b,w) for v,w in zip(row,rows[pos])]
        pivots.append(col)
        pos += 1
    if any(not any(row[:L]) and row[L] for row in rows):
        return None,False
    res = [0]*L
    for i,col in enumerate(pivots):
        res[col] = rows[i][L]
    return res,len(pivots)<L

def recurrence(s,limit,f,verbose=False):
    for L in range(limit+1):
        matrix = []
        for j in range(L, len(s)):
            row = [s[j-i] for i in range(1, L+1)]
            row.append(s[j])
            matrix.append(row)
        coeff,multiple = solve(matrix,L,f)
        if verbose:
            print('L=',L,':','совместна' if coeff is not None else 'несовместна')
        if coeff is not None:
            if verbose:
                print('C:',[f.show(a) for a in [1]+coeff], '(неединственное решение)' if multiple else '')
            return coeff
    return None

def syndromes(x,c,f):
    # только единичные коэффициенты многочлена
    res = [0]*(2*c['t'])
    while x:
        b = x & -x
        i = b.bit_length()-1
        for j in range(1,len(res)+1):
            res[j-1] ^= f.exp[i*j%f.N]
        x ^= b
    return res

def locate(s,c,f,verbose=False):
    coeff = recurrence(s,c['t'],f,verbose)
    if coeff is None:
        return None
    L = len(coeff)
    positions = []
    if L:
        for i in range(f.N):
            x = f.exp[i]
            v = 1
            for a in coeff:
                v = f.mul(v,x)^a
            if not v:
                positions.append(i)
    if verbose:
        print('Lambda (от старшей степени):',[f.show(a) for a in [1]+coeff])
        print('Позиции:',positions)
    if len(positions) != L:
        return None
    return sum(1<<i for i in positions)

def decode(y,c,f):
    # остаток имеет те же синдромы, что y, но обычно намного короче
    r = remainder(y,c['g'])
    if not r:
        return y,0,'без изменений'
    e = locate(syndromes(r,c,f),c,f)
    if e is None or remainder(y^e,c['g']):
        return y,None,'отказ'
    return y^e,e,'исправлено'

def simulate(c,f,p,B,seed):
    if B < 1:
        raise ValueError('B должно быть >= 1')
    N,K,t = c['N'],c['K'],c['t']
    rng = random.Random(seed)
    counts = [0,0,0]
    mismatch = 0
    table = None
    ml_errors = 0
    if N-K <= 16:
        table = leaders([remainder(1<<i,c['g']) for i in range(N)],N-K)
    for _ in range(B):
        x = encode(rng.getrandbits(K),c)
        e = noise(N,p,rng)
        y = x^e
        fixed,err,status = decode(y,c,f)
        if err is None:
            outcome = 1
        elif fixed == x:
            outcome = 0
        else:
            outcome = 2
        counts[outcome] += 1
        mismatch += (outcome != 0) != (e.bit_count()>t)
        if table is not None:
            ml_errors += y ^ table[remainder(y,c['g'])] != x
    q = sum(math.comb(N,j)*p**j*(1-p)**(N-j) for j in range(t+1,N+1))
    print(f'B={B}, seed={seed}, p={p}')
    for name,count in zip(('Успех','Отказ','Ложное исправление'),counts):
        print(name,':',count,';',count/B)
    print('Pr[wt(e)>t]:',q,'=',float(q))
    print('Поблочная проверка, несовпадений:',mismatch)
    print('Частота ошибок БЧХ:',(counts[1]+counts[2])/B)
    if table is not None:
        print('Частота ошибок по таблице:',ml_errors/B)
    else:
        print('Таблица не строится: N-K > 16')
    for name,v in [('неуспех',float(q)),('отказ',counts[1]/B),('ложное исправление',counts[2]/B)]:
        print('Стандартная ошибка',name,':',math.sqrt(v*(1-v)/B))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--variant',action='store_true')
    parser.add_argument('--mode',type=int,choices=[1,2])
    parser.add_argument('--file')
    parser.add_argument('--code')
    parser.add_argument('-o','--out',default='channel.json')
    parser.add_argument('--p',default='1/30')
    parser.add_argument('--seed',type=int,default=42)
    parser.add_argument('--simulate',type=int)
    parser.add_argument('--syndrome',nargs='+')
    parser.add_argument('--lfsr',nargs='+')
    parser.add_argument('--m',type=int,default=6)
    parser.add_argument('--config',default=str(Path(__file__).resolve().parent.parent/'tests_data/primitive.json'))
    args = parser.parse_args()
    start = time.perf_counter()
    if args.variant:
        print('Вариант:',VARIANT)
        return
    if args.lfsr is not None:
        f = get_field(args.m,args.config)
        s = [f.parse(a) for a in args.lfsr]
        recurrence(s,len(s),f,True)
        return
    c,f = load_bch(args.code)
    N,K = c['N'],c['K']
    if args.syndrome is not None:
        s = [f.parse(a) for a in args.syndrome]
        if len(s) != 2*c['t']:
            raise ValueError('неверное число синдромов')
        e = locate(s,c,f,True)
        if e is None or syndromes(e,c,f) != s:
            print('отказ')
        else:
            print('Ошибка:',bits(e,N))
    elif args.simulate is not None:
        simulate(c,f,probability(args.p),args.simulate,args.seed)
    elif args.mode == 1:
        data = Path(args.file).read_bytes()
        data.decode('utf-8')
        p = probability(args.p)
        rng = random.Random(args.seed)
        stream = ''.join(format(b,'08b') for b in data)
        blocks = []
        for i in range(0,len(stream),K):
            u = stream[i:i+K].ljust(K,'0')
            x = encode(vector(u,K),c)
            e = noise(N,p,rng)
            y = bits(x^e,N)
            blocks.append(y)
            print('u:',u,'c:',bits(x,N),'e:',bits(e,N),'y:',y)
        save_json(args.out,dict(size=len(data),blocks=blocks))
    elif args.mode == 2:
        data = read_json(args.file)
        size,blocks = data['size'],data['blocks']
        if type(size) is not int or size < 0 or not isinstance(blocks,list) or len(blocks) != (size*8+K-1)//K:
            raise ValueError('поврежден заголовок канала')
        stream = []
        for block in blocks:
            y = vector(block,N)
            fixed,e,status = decode(y,c,f)
            u = bits(fixed>>(N-K),K)
            stream.append(u)
            print('y:',block,';',status,'; e:',bits(e,N) if e is not None else 'не найден','; c:',bits(fixed,N) if e is not None else 'не найден','; u:',u)
        s = ''.join(stream)[:8*size]
        result = bytes(int(s[i:i+8],2) for i in range(0,len(s),8))
        Path(args.out).write_bytes(result)
        try:
            print('Текст:',result.decode('utf-8'))
        except UnicodeDecodeError:
            print('Ошибочка! восстановленные байты не являются UTF-8')
    else:
        raise ValueError('укажите режим')
    print(f'Время: {time.perf_counter()-start:.6f} с',file=sys.stderr)

if __name__ == '__main__':
    run(main)
