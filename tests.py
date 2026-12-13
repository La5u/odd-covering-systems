"""Small adversarial tests. Never writes to the certificate or replay cache."""
from verify import read,coverage,axes,Path
import os,tempfile,shutil
def reject(fn):
    try:fn()
    except ValueError:return
    raise RuntimeError('invalid input accepted')

records=read()
reject(lambda:coverage({k:v for k,v in records.items() if k!=1}))
bad=records.copy()
bad[1]=bad[2]
reject(lambda:coverage(bad))
xx,yy=axes(*records[1][:2])
assert len(xx)==14
src=Path.cwd()
with tempfile.TemporaryDirectory() as d:
    os.chdir(d)
    try:
        for name in ['leaves.txt','weights.txt']:shutil.copy(src/name,name)
        for name,pos,value in [('leaves.txt',13,'1/1'),('leaves.txt',11,'0'),
                               ('leaves.txt',10,'0,0'),('leaves.txt',1,'1'),
                               ('leaves.txt',6,'0,0'),('weights.txt',20,'0'),
                               ('weights.txt',0,'10001')]:
            lines=(src/name).read_text().splitlines()
            row=lines[0].split()
            row[pos]=value
            lines[0]=' '.join(row)
            Path(name).write_text('\n'.join(lines)+'\n')
            reject(read)
            shutil.copy(src/name,name)
    finally:os.chdir(src)
print('PASS nine invalid certificates rejected')
