# SPDX-License-Identifier: Apache-2.0
"""Independent arithmetic replay for the 237-coordinate, 25-detector source.
Adapted from N. Thomson's Sharp Dyads III arithmetic readers, v1.0.
This reads proof data only. No Lean code is executed.
"""
import re, hashlib, lzma
from collections import defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
from bisect import bisect_right

BASE = Path(__file__).resolve().parent
DIGEST = "eb9d818b2fc1261b141cc5c41666f6dd33979fe6dd8554b226e8573647afb307"


def require(x,msg="Unexpected certificate layout"):
    if not x:
        raise ValueError(msg)


def dot(a,b):
    require(len(a)==len(b))
    return sum(x*y for x,y in zip(a,b))


def checksum(data):
    h = 2166136261
    for c in data:
        h = ((h ^ c) * 16777619) & 0xffffffff
    return h


def original_packet(src, kind, width, size):
    header = r'^#board_' + kind + r' (\d+) (\d+)\n((?:"[^"]*"\n)+)'
    length, expected, literals = re.search(header, src, re.M).groups()
    s = ''.join(re.findall(r'"([^"]*)"', literals)).encode('ascii')
    data = bytearray()
    if len(s) % width:
        raise ValueError("Truncated base-93 data")
    for start in range(0, len(s), width):
        v = 0
        for c in s[start:start + width]:
            v = 93*v + c - 32 - (c > 34) - (c > 92)
        data.extend(v.to_bytes(size, 'little'))
    if kind == 'bits':
        b = data[:int(length)]
    else:
        spec = dict(id=lzma.FILTER_LZMA1, lc=4, lp=0, pb=0, dict_size=1 << 24)
        decoder = lzma.LZMADecompressor(format=lzma.FORMAT_RAW, filters=[spec])
        b = decoder.decompress(data, max_length=int(length))
    if len(b) != int(length) or checksum(b) != int(expected):
        raise ValueError('Bad ' + kind + ' packet')
    return b


# VI revision. Read both the original base-93 file and the two base-118 files.
def packet(src, kind, width, size):
    if "Sharp Dyads VI" not in src[:1500]:
        return original_packet(src, kind, width, size)
    header = r'^#board_' + kind + r' (\d+) (\d+)\n((?:"[^"]*"\n)+)'
    length, expected, lits = re.search(header, src, re.M).groups()
    enc = ''.join(re.findall(r'"([^"]*)"', lits)).encode('ascii')
    abc = bytes(c for c in range(3,127) if c not in (9,10,13,27,34,92))
    require(not set(enc)-set(abc) and len(enc)%50 == 0)
    digits = enc.translate(bytes.maketrans(abc,bytes(range(118))))
    data = bytearray()
    for i in range(0,len(digits),50):
        v = 0
        for d in digits[i:i+50]: v = v * 118 + d
        data.extend(v.to_bytes(43,'little'))
    if kind == 'bits':
        b = bytes(data[:int(length)])
    else:
        spec = dict(id=lzma.FILTER_LZMA1,lc=4,lp=0,pb=0,dict_size=1<<24)
        b = lzma.LZMADecompressor(format=lzma.FORMAT_RAW,filters=[spec]).decompress(data,max_length=int(length))
    require(len(b)==int(length) and checksum(b)==int(expected),'Packet checksum: '+kind)
    return b

def read_bytes(path):
    raw = Path(path).read_bytes()
    src=raw.decode('utf-8')
    bits,tables,text=[packet(src,k,16,13) for k in ('bits','tables','text')]
    parts=[re.sub("§([0-9]+)§",r"BoardSource.data\1",part).encode() for part in text.decode().split(chr(30))]
    checks=re.findall(r'^#board_run (\d+) (\d+) (\d+)',src,re.M)
    require(len(parts)==len(checks)==32)
    for i,(part,check) in enumerate(zip(parts,checks)):
        require((i,len(part),checksum(part))==tuple(map(int,check)),f"Bad chunk {i}")
    return bits,tables,parts


def inverse(ddn, scale):
    # Fraction-free elimination. Positivity of the successive pivots
    # tests Sylvester's criterion on this particular symmetric matrix.
    k=len(ddn)
    a=[row+[int(i==j) for j in range(k)] for i,row in enumerate(ddn)]
    last=1
    for c in range(k):
        pivot=a[c][c]
        require(pivot>0, 'Gram matrix not positive definite')
        for i in range(k):
            if i==c: continue
            coef=a[i][c]
            for j in range(c+1,2*k):
                a[i][j]=exact(pivot*a[i][j]-coef*a[c][j],last)
            a[i][c]=0
        last=pivot
    inv=[[exact(x*scale,last) for x in row[k:]] for row in a]
    for i,row in enumerate(ddn):
        for j,col in enumerate(zip(*inv)):
            require(dot(row,col)==scale*(i==j),'Gram inverse mismatch')
    return inv


def exact(n, d):
    q, r = divmod(n, d)
    require(r == 0, 'Expected exact division')
    return q


def root(n, d, degree=2):
    """Return the least integer a with d*a**degree >= n, degree 2 or 4."""
    a = isqrt(n // d)
    if degree == 4:
        a = isqrt(a)
    return a + (a**degree * d < n)


def key(fs):
    return sum(257**j for j in fs)


def pair(x, y):
    # A symmetric tuple replaces the single large integer used by Lean.
    return min(x, y), max(x, y)


def read_events(path):
    bits, packed, parts = read_bytes(path)
    inp = iter(packed)

    def u():
        shift = x = 0
        for c in inp:
            x |= (c & 127) << shift
            if c < 128:
                return x
            shift += 7
        raise EOFError

    def z():
        v = u()
        return v // 2 if v % 2 == 0 else -1 - v // 2

    def seq():
        return tuple(u() for _ in range(u()))

    def scaled():
        return z() << u()

    # Chunk 00, tableStrings. Compute the full raw pairing matrix and the
    # coordinate change. Each dictionary key is a sorted monomial.
    m, n, qo, od = u(), u(), u(), u()
    require((m, n) == (247, 237),str((m,n)))
    def reduced(count,den):
        odd=den//(den & -den)
        mult=[exact(odd, u()) for _ in range(u())]
        nums=[z() for _ in range(count)]
        scaled_nums=[v*mult[u()] if v else 0 for v in nums]
        return iter([v << u() if v else 0 for v in scaled_nums])

    vals=reduced(m*(m+1)//2,od)
    omega = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            omega[i][j] = omega[j][i] = next(vals)
    ef, nl = u(), u()

    def transform(word):
        v, p = z(), u()
        require(ef >= p or v == 0)
        return word, v << max(0, ef - p)

    fac = []
    for i in range(nl):
        fac.append([transform(())] + [transform((j,)) for j in range(i + 1)])
    for j in range(u()):
        if j == 19: fac.append([])
        fac.append([transform((len(fac),))])

    def expansion(fs):
        cur = {(): 1}
        for f in fs:
            nxt = defaultdict(int)
            for w, c in cur.items():
                for w2, c2 in fac[f]:
                    nxt[tuple(sorted(w + w2))] += c * c2
            cur = {w: c for w, c in nxt.items() if c}
        return cur

    # Localising weights from readTransformAndLint and locWeights. Work on
    # the common scale 2**ef, keeping the divisions exact.
    mode, pgrid, dl = u(), u(), u()
    widths, gs = seq(), seq()
    require(mode == 2 and pgrid == 40)
    unit = 1 << ef
    r10, r11 = [v for _, v in fac[0]]
    r20, r21, r22 = [v for _, v in fac[1]]
    x2 = exact(-dl * unit, r22)
    x1 = exact(dl * unit - 2 * x2 * r21, 2 * r11)
    x0 = exact(-x1 * r10 - x2 * r20, unit)
    ac=[exact(dl*unit,40*fac[8+i][0][1]) for i in range(19)]
    af=[exact(dl*unit,80*fac[28+i][0][1]) for i in range(20)]
    def lint(a,b):
        def ph(k):return min(b,max(0,a-k))
        h=ph(18)
        row={0:exact(x1*h,2),1:exact(x2*h,2)}
        for k,c in enumerate(ac):
            j=k+(k>=9)
            row[k+8]=c*(ph(2*j)-((10-j)*h if j<9 else 0))
        for i,c in enumerate(af):
            row[28+i]=c*(2*ph(2*i+1)-ph(2*i)-ph(2*i+2))
        return [exact(x0*h,2)]+[row[g] for g in gs]
    def weights(mu, mult, a, b):
        if not mu:
            return [((0, 0), mult)]
        wa, wb = widths[a], widths[b]
        la, lb = lint(wa, wb), lint(wb, wa)
        c = dl//40 * min(wa, wb) - dl//1600 * mu * wa * wb - la[0] - lb[0]
        ww = [((0, 0), mult * c)]
        for j, g in enumerate(gs):
            ww.extend([((257**g, 0), -mult * la[1+j]), ((0, 257**g), -mult * lb[1+j])])
        return [(slot, w) for slot, w in ww if w]

    words = {seq(): idx for idx in range(m)}
    require(len(words) == m)
    rows, codes, coord_data = [], [], []
    for _ in range(n):
        fs = seq()
        codes.append(key(fs))
        coord_data.append((u(), z()))
        if u() == 0:
            row = {words[w]: c for w, c in expansion(fs).items()}
            den = 1 << (len(fs) * ef)
        else:
            den = u() << u()
            row = {u(): scaled() for _ in range(u())}
        rows.append((row, den))

    # Signed moments and the associated norm bounds, all as integers.
    signed, diag, norms = {}, [], []
    for i, (row, den) in enumerate(rows):
        r = [sum(c * omega[j][k] for j, c in row.items()) for k in range(m)]
        for j in range(i, n):
            vec, d = rows[j]
            value = exact(sum(r[k] * v for k, v in vec.items()) * qo, d * den * od)
            signed[pair(codes[i], codes[j])] = value
            if i == j:
                diag.append(value)
                ex, inc = coord_data[i]
                norms.append((root(value << (2 * ex), qo) + inc, ex))

    # Original grid factors, read as ordinary signed integer vectors.
    shift, pmshift, fmode, nf = u(), u(), u(), u()
    require(fmode == 1)
    dims = [(u(), u()) for _ in range(nf)]
    offset=len(packed)-inp.__length_hint__()
    bitpos = 0
    factors = []
    for width, count in dims:
        vals = []
        for _ in range(count):
            bl = u()
            sub=0
            if sub: bl-=34
            require(bl <= 34)
            if bl:
                start = bitpos // 8
                window = int.from_bytes(bits[start:start + 6], 'little')
                p = (window >> (bitpos % 8)) & ((1 << bl) - 1)
                bitpos += bl
                sign = 1 << (bl - 1)
                v = (p & (sign - 1)) | sign
                vals.append((-v if p & sign else v) << (shift+sub))
            else:
                vals.append(0)
        factors.append(vals + [0] * (width - count))
    require((bitpos + 7) // 8 == len(bits))
    endbits=len(packed)-inp.__length_hint__()
    partitions=[]


    # The source blockTextEx is evaluated by direct dot products that replace
    # packed products, ordering and merge passes.
    blocks = []
    require(u() == 11)
    for _ in range(11):
        mu, mult = u(), u()
        require(mu < 255)
        groups = []
        for _ in range(u()):
            terms = [(z(), key(seq()), key(seq())) for _ in range(u())]
            cells = [(u(), u()) for _ in range(u())]
            groups.append((terms, cells))
        partitions.append((mult,groups))
        coeff = defaultdict(int)
        wt = {}
        for i, (ts, rs) in enumerate(groups):
            for j, (tt, rr) in enumerate(groups[i:], i):
                acc = defaultdict(int)
                for v, ri in rs:
                    for w, rj in rr:
                        prod = dot(factors[ri], factors[rj]) * (1 if i == j else 2)
                        if not prod:
                            continue
                        if (v, w) not in wt:
                            wt[v, w] = weights(mu, mult, v, w)
                        for slot, value in wt[v, w]:
                            acc[slot] += prod * value
                for (p, q), value in acc.items():
                    for a, left, right in ts:
                        for b, other_left, other_right in tt:
                            k = pair(p + left + other_right, q + right + other_left)
                            coeff[k] += a * b * value
        blocks.append(dict(coeff))

    splits = {}
    for _ in range(u()):
        code = pair(key(seq()), key(seq()))
        splits[code] = ((u(), u()), (u(), u()))
    ntaps, ql, ld = u(), u(), u()
    require(ntaps == 25)
    rawL=reduced(ntaps*m,ld)
    ln = []
    for _ in range(ntaps):
        raw = [next(rawL) for _ in range(m)]
        ln.append([exact(ql * sum(raw[j] * v for j, v in row.items()), den * ld)
                   for row, den in rows])

    # Reconstruct the remaining norm bounds, including fourth roots,
    # and align them with the symmetric product keys.
    nt = {}
    for _ in range(u()):
        left, right = seq(), seq()
        nt[left, right] = scaled()
    mode, count, nd = u(), u(), u()
    require(mode == 0)
    other_codes = []
    others = []
    for _ in range(count):
        fs = seq()
        other_codes.append(key(fs))
        kind, ex = u(), u()
        if kind == 2:
            expanded = expansion(fs)
            sq = sum(v * w * nt.get((a, b), nt.get((b, a), 0))
                     for a, v in expanded.items() for b, w in expanded.items())
            bound = root(sq << (2*ex), nd << (2*ef*len(fs)))
        else:
            ia, ib = u(), u()
            bound = root((diag[ia] * diag[ib]) << (4*ex), qo*qo, 4)
        others.append((bound + z(), ex))

    def side(k, i):
        return ((1 << 52) + 1, 52) if k == 0 else (norms if k == 1 else others)[i]

    def entry(a, b):
        x, e = a
        y, f = b
        return x * y << (104 - e - f)

    def side_code(a):
        kind,i=a
        return 0 if not kind else (codes if kind==1 else other_codes)[i]
    require(all(sum(k)==side_code(l)+side_code(r) for k,(l,r) in splits.items()))
    bounds = {k: entry(side(*a), side(*b)) for k, (a, b) in splits.items()}
    for i, x in enumerate(codes):
        for j in range(i, n):
            bounds[pair(x, codes[j])] = entry(norms[i], norms[j])
    require(len(signed) == 28203)

    require(all(abs(o) * 2**104 <= bounds[k] * qo for k, o in signed.items()),
            'A signed moment lies outside the absolute moment bound')

    k,qdd,qd=u(),u(),u()
    require(k==ntaps)
    ddn=[[0]*k for _ in range(k)]
    for i in range(k):
        for j in range(i,k):
            ddn[i][j]=ddn[j][i]=z()
    require(next(inp,None) is None)
    dn=inverse(ddn,qdd*qd)
    text='\n'.join(parts[i].decode() for i in (1,7,14))

    def scalar(name):
        pat=r'def '+name+r' : (?:Nat|Int) := (?:\(Int\.(ofNat|negSucc) )?\(nat_lit (\d+)\)'
        vals=re.findall(pat,text)
        require(len(vals)==1,'Bad constant '+name)
        sign,num=vals[0]
        return -1-int(num) if sign=='negSucc' else int(num)

    def pairs(name):
        row = text.split('def ' + name + ' : ', 1)[1].split('\n')[0]
        pat = r'Int\.(ofNat|negSucc) \(nat_lit (\d+)\)\), \(nat_lit (\d+)\)'
        return [(int(k) if s == 'ofNat' else -int(k)-1, int(f))
                for s, k, f in re.findall(pat, row)]

    out={k:scalar(k) for k in ('QDD','QD','QL','QO','S','trLit','bpLit','eiLit')}
    require((qdd,qd,ql,qo)==tuple(out[t] for t in ('QDD','QD','QL','QO')))
    out.update(DDN=ddn,DN=dn,LN=ln)
    lam, sig, cq, bq = pairs('lamD'), pairs('sigD')[0], pairs('cqD'), scalar('bq')
    require(len(lam) == 3 and len(cq) == 237)
    t = out['S'] << 52
    cm, cl = exact(t, scalar('Smom')), exact(t, scalar('Sloc'))

    # First-row corrections in chunk 00, corr and corrRow.
    def corr(c, j):
        v, e = lam[c]
        si, se = sig
        a, b = cq[j]
        base = ([t, t//2, 0][c] - (t >> (e+1))*v*(1-c)) if j == 0 else 0
        qv = (t >> (e+se))*v*si if j == bq else 0
        return base + qv + (t >> (e+b))*v*a

    cls = [defaultdict(int) for _ in range(3)]
    # 11 separately stored outputs, 14 class uses (see chunks 06,09-14).
    assignment = [(0,), (1,2), (1,), (2,), (2,), (0,), (1,2), (0,), (1,2), (1,), (2,)]
    for j, cs in enumerate(assignment):
        for k, val in blocks[j].items():
            if val:
                require(k in bounds)
                for c in cs:
                    cls[c][k] -= val * (cl if j in (2, 3, 4) else cm)
    for j, k in enumerate(codes):
        for c in range(3):
            cls[c][pair(codes[0], k)] += corr(c, j)


    out.update(cls=cls,codes=codes,cm=cm,pm=(1<<pmshift)+11400714819323198485,
               bounds=bounds,signed=signed,shift=shift,blocks=blocks,partitions=partitions,
               bits=bits,tables=packed,dims=dims,offset=offset,endbits=endbits,factors=factors,
               target=Fraction(*map(int,re.search(r'distinct16.Verified \((\d+) / (\d+)\)',parts[-1].decode()).groups())),words=words,rows=rows)
    return out

def trace(D,U):
    h=[[dot(row,col) for col in zip(*U)] for row in D['LN']]
    return sum(D['DN'][i][j]*dot(x,y) for i,x in enumerate(h) for j,y in enumerate(h))

