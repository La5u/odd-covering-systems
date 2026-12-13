"""Direct scalar verification. Run via verify.sh, or inspect a leaf with --show N."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse,fcntl,os,subprocess,threading,time

def require(test,*details):
    if not test:raise ValueError(' '.join(map(str,details)))

DEPTH=((1,1),(2,1),(0,2),(3,0),(1,2),(3,1),(2,2),(3,1),(3,2))
END=(5,7,8,9)
MARK=(15,45,25,27,75,135,225,405,675)

def extend(p):
    # Every active position has a witness (subrow u, atom v). At 405
    # choose child zero. This removes one of three lifts, never all three.
    i=len(p)
    dx,dy=DEPTH[i]
    rows={0:set(),1:set()}; children=[set() for _ in range(5)]
    cols=set(); atoms=[set() for _ in range(4)]
    for (x,y),(a,b) in zip(p,DEPTH):
        if a>=2:
            r=x if a==2 else x//3
            rows[int(r>=2)].add(r)
            if a==3: children[r].add(x)
        if b:
            c=y if b==1 else y//5
            cols.add(c)
            if b==2: atoms[c].add(y)
    # First appearances use the next unused sibling in each fibre.
    options=set()
    for u in range(15):
        r=u//3; branch=int(r>=2)
        if dx>=2 and r>2*branch+len(rows[branch]): continue
        if dx==3 and u>3*r+len(children[r]): continue
        for v in range(20):
            c=v//5
            if dy and c>len(cols): continue
            if dy==2 and (v>5*c+len(atoms[c]) or v in atoms[c]): continue
            pos=((0,branch,r,u)[dx],(0,c,v)[dy])
            if pos in options: continue
            if any(j!=7 and (x,y)==((0,branch,r,u)[a],(0,c,v)[b])
                   for j,((x,y),(a,b)) in enumerate(zip(p,DEPTH))): continue
            options.add(pos)
    require(options,'no effective choice',p)
    return [p+(pos,) for pos in sorted(options)]

def coverage(records):
    leaves={(p,h) for p,h,w,n,r in records.values()}
    require(len(leaves)==len(records)==1654,'missing or duplicate leaf')
    current=[()]
    root_counts=[]
    for _ in range(5):
        current=[q for p in current for q in extend(p)]
        root_counts.append(len(current))
    nodes=Counter(); ends=Counter()
    def visit(p,h):
        s=END.index(len(p));nodes[s]+=1
        if (p,h) in leaves:
            leaves.remove((p,h));ends[s]+=1;return
        require(s<3,'missing terminal',p,h)
        for q in extend(p):
            if s==0:
                for r in extend(q):visit(r,0)
            elif s==1:
                visit(q,0);visit(q,1)
            else:visit(q,h)
    for p in current:visit(p,0)
    require(not leaves,'unreachable leaves',len(leaves))
    require(root_counts==[2,6,16,48,252] and sum(nodes.values())==1698 and
            [ends[i] for i in range(4)]==[244,743,364,303],'coverage counts')
    print('PASS 252 roots, 1698 charts, 1654 leaves')

def read():
    weights=[tuple(map(int,s.split())) for s in Path('weights.txt').read_text().splitlines()]
    require(len(set(weights))==len(weights)==587,'weight count')
    for w in weights:
        require(len(w)==21 and 0<w[-1] and w[-1] in w[:-1] and min(w)>=0 and max(w)<=10000,'weights')
    records={}
    for i,line in enumerate(Path('leaves.txt').read_text().splitlines(),1):
        a=line.split()
        s,h=map(int,a[:2])
        require(len(a)==14 and 0<=s<=3 and h in (0,1) and (not h or s>=2),'stage',i)
        marks=tuple(tuple(map(int,x.split(','))) for x in a[2:11])
        require(all(m==(-1,-1) for m in marks[END[s]:]),'premature mark',i)
        j,n=map(int,a[11:13])
        r=Fraction(a[-1])
        require(1<=j<=len(weights) and 0<n<=960 and 0<r<1,'claim',i)
        records[i]=marks[:END[s]],h,weights[j-1],n,r
    coverage(records)
    require(len({t[2] for t in records.values()})==587,'unused weights')
    require(sum(t[3] for t in records.values())==322532,'product count')
    return records

NX,NY=118098,1562500

def axes(p,h):
    # Counts of children mod 81 and atoms mod 25 in each live cell.
    x=[];y=[]
    cut=p[7][0] if len(p)>=8 else None
    for i in range(60):
        u,c=divmod(i,4)
        row=u//3
        branch=int(u>=6)
        a,b=3,5
        for mark,(v,j),(dx,dy) in zip(MARK,p,DEPTH):
            if (0,branch,row,u)[dx]!=v:continue
            if dy and (j if dy==1 else j//5)!=c:continue
            if mark==405:a-=1
            elif dy==2:b-=1
            else:a=0
        x.append(a*(NX//81) if b else 0)
        y.append(b*(NY//25) if a else 0)
    rows={i//4 for i,v in enumerate(x) if v}
    cols={i%4 for i,v in enumerate(y) if v}
    strips={(int(i>=24),i%4) for i,v in enumerate(y) if v}
    # Spend the full three width units, one column unit and one strip unit.
    endpoints=[0] if cut is None else ([0,2] if h==0 else [2,3])
    xx={tuple(v-(NX//162)*(k if i//4==cut else (3-k)*(i//4==u)) if v else 0
              for i,v in enumerate(x)) for k in endpoints for u in rows-{cut}}
    yy={tuple(v-(NY//100)*((i%4==j)+((int(i>=24),i%4)==b)) if v else 0
              for i,v in enumerate(y)) for j in cols for b in strips}
    for values,nom,prime,depth,scale in [(xx,x,3,10,NX),(yy,y,5,8,NY)]:
        require(values,'empty axis')
        for side,points in zip(nom,zip(*values),strict=True):
            lo,hi=min(points),max(points)
            require(0<=lo<=hi<=side and (lo>0 or side==0),'side length')
            require(not any(lo<scale//prime**k<hi for k in range(depth+1)),'breakpoint')
    return sorted(xx),sorted(yy)

def encode(i,record):
    p,h,w,n,r=record
    xx,yy=axes(p,h)
    header=(i,END.index(len(p)),*w,len(xx),len(yy),n)
    return ''.join(' '.join(map(str,v))+'\n' for v in [header,*xx,*yy])

def inspect(i,t):
    p,h,w,n,r=t
    print('Marks',dict(zip(MARK,p)),'section',h,'products',n)
    for k in range(0,20,4):print(*w[k:k+4])
    print('Threshold',w[-1],'assigned ratio',r)

def run(binary,records,selected,lanes):
    paths=[Path(p) for p in (binary,'core.cpp','verify.py','verify.sh','leaves.txt','weights.txt','rays.dat','ledger.dat')]
    def digest():return sha256(b''.join(sha256(p.read_bytes()).digest() for p in paths)).hexdigest()
    pin=digest()
    cache=Path('.run')/pin
    cache.mkdir(parents=True,exist_ok=True)
    guard=(cache/'lock').open('a')
    fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
    subprocess.run([binary,'--ledger'],check=True,timeout=900)
    target=selected or list(records)
    require(len(set(target))==len(target) and set(target)<=records.keys(),'bad selection')
    results={}
    def accept(i,line):
        j,n,r,prefix=line.split()
        require(int(j)==i and int(n)==records[i][3] and Fraction(r)==records[i][4]
                and int(prefix) in (64,95),'mismatched result',i,line)
        results[i]=int(prefix)
    for i in target:
        f=cache/str(i)
        if f.exists():accept(i,f.read_text())
    # Start with the three full-prefix witnesses and the tightest bound.
    priority=[8, 15, 17, 21, 37, 69, 116, 118, 136, 354, 473, 554, 555, 581, 606, 1027, 1526, 1548, 1550, 1553, 1596, 1599, 1607, 1618]
    pending=iter(sorted((i for i in target if i not in results),key=lambda i:(i not in priority,i)))
    start=time.monotonic()
    mutex=threading.Lock()
    def save(f,s):
        tmp=f.with_suffix('.next')
        tmp.write_text(s)
        tmp.replace(f)
    def status(msg):
        text=f'{time.strftime("%F %T %Z")} elapsed {int(time.monotonic()-start)}s\n{pin}\n{len(results)}/{len(target)} checked. {msg}\n'
        save(Path('replay.status'),text)
    status('Checking exact ratios')
    def worker(lane):
        # Optional local scheduling. A shared lock opens extra slots only
        # after an unrelated workload releases its exclusive lock.
        if lane and os.getenv('DIRECT_WAIT'):
            gate=open(os.environ['DIRECT_WAIT'])
            fcntl.flock(gate,fcntl.LOCK_SH)
        with subprocess.Popen([binary],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as proc:
            try:
                while True:
                    with mutex:i=next(pending,None)
                    if i is None:break
                    proc.stdin.write(encode(i,records[i]));proc.stdin.flush()
                    line=proc.stdout.readline()
                    with mutex:
                        accept(i,line)
                        save(cache/str(i),line)
                        status('Checking exact ratios')
                        if selected:print('PASS leaf',line.strip())
            finally:proc.stdin.close()
            require(proc.wait()==0,'worker exit')
    with ThreadPoolExecutor(max_workers=lanes) as pool:
        list(pool.map(worker,range(lanes)))
    require(results.keys()==set(target) and digest()==pin,'incomplete or changed replay')
    print('Ray counts',sorted(Counter(results.values()).items()))
    msg='PASS selected leaves' if selected else 'PASS 1654 leaves, 322532 products'
    status(msg)
    print(msg)

def trial(binary,records,i,proposal):
    # Test just this witness. It can never enter the proof cache.
    p,h,_,n,_=records[i]
    if proposal=='ones':w=(1,)*21
    elif proposal.isdecimal():
        index=int(proposal)
        require(1<=index<=587,'weight index')
        w=tuple(map(int,Path('weights.txt').read_text().splitlines()[index-1].split()))
    else:w=tuple(map(int,proposal.split(',')))
    require(len(w)==21 and 0<w[-1] and w[-1] in w[:-1] and min(w)>=0 and max(w)<=10000,'weights')
    output=subprocess.run([binary],input=encode(i,(p,h,w,n,None)),text=True,
                          stdout=subprocess.PIPE,timeout=1800,check=True).stdout
    j,count,q,prefix=output.split()
    require(int(j)==i and int(count)==n and Fraction(q)>0,'trial output')
    print('Trial only, assuming checked ledger')
    print('PASS' if Fraction(q)<1 else 'OPEN','leaf',i,'bound',q,'rays',prefix)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--show',type=int)
    parser.add_argument('--binary')
    parser.add_argument('--try',dest='trial',nargs=2,metavar=('LEAF','WEIGHTS'))
    parser.add_argument('--lanes',type=int,choices=range(1,5),default=1)
    parser.add_argument('ids',type=int,nargs='*')
    args=parser.parse_args()
    records=read()
    if args.show is not None:inspect(args.show,records[args.show])
    elif args.binary and args.trial:trial(args.binary,records,int(args.trial[0]),args.trial[1])
    elif args.binary:run(args.binary,records,args.ids,args.lanes)
    else:parser.error('use --show N or run verify.sh')
