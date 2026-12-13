"""Generate candidate weights from the marks alone. No numerical files needed."""
import argparse
from itertools import product

def areas(p):
    if len(p) not in (5,6,7):raise ValueError("use an uncut stage")
    (b,c),(r,k),(_,v),(u,_),(d,z),*rest=p
    for i,j in product(range(5),range(4)):
        branch=int(i>=2)
        if (branch,j)==(b,c) or (i,j)==(r,k):
            yield 0
            continue
        rows=[s for s in range(3*i,3*i+3) if s!=u]
        if rest:
            x,y=rest[0]
            rows=[s for s in rows if (s,j)!=(x,y)]
        mass=len(rows)*(5-(j==v//5)-((branch,j)==(d,z//5)))
        if len(rest)>1:
            x,y=rest[1]
            mass-=len(rows)*((i,j)==(x,y//5))
        yield mass

def candidates(p):
    (b,c),(r,k),(_,v),(u,_),(d,z),*rest=p
    live=list(areas(p[:5]))
    yield 'flat',tuple(10000*int(bool(x)) for x in live)+(10000,)
    # Equal nominal mass per live block, subject to the weight ceiling.
    for depth in (5,7,6):
        if depth>len(p):continue
        row=tuple(min(10000,97500//x) if x else 0 for x in areas(p[:depth]))
        for t in (10000,9750):
            if t in row:yield 'balance'+str(depth),row+(t,)
        if v//5==z//5:
            yield 'column'+str(depth),tuple(10000 if x and j%4==v//5 else x
                                             for j,x in enumerate(row))+(10000,)
    if b!=1 or r>=2 or v//5!=z//5:return
    row=[0 if not x else 10000 if j%4==v//5 else 6900 if j>=8 else
         8500 if j//4==r else 9600 for j,x in enumerate(live)]
    hits=[4*(x//3 if n!=1 else x)+(y//5 if n in (1,3) else y)
          for n,(x,y) in enumerate(rest)]
    boost=[i for i,x in enumerate(row) if x==9600]
    if hits and 0<row[hits[0]]<9600:boost.append(hits[0])
    guess=sum(1<<j for j,i in enumerate(boost) if i in hits)
    for mask in sorted(range(1<<len(boost)),key=lambda m:((m^guess).bit_count(),m)):
        w=row.copy()
        for j,i in enumerate(boost):
            if mask>>j&1:w[i]=10000
        for t in (10000,9600):
            if t in w:yield 'bands',tuple(w)+(t,)

def propose(p):
    seen=set()
    for name,w in candidates(p):
        if w not in seen:
            seen.add(w)
            yield name,w

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('marks',nargs='+',help='five, seven, eight or nine x,y pairs')
    p=[tuple(map(int,s.split(','))) for s in parser.parse_args().marks]
    if len(p) not in (5,7,8,9):parser.error('invalid mark count')
    for name,w in propose(p):print(name,','.join(map(str,w)))
