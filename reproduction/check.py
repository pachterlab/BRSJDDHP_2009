"""Score archived alignment masks. Check the publication separately."""
import csv,itertools,subprocess,sys
from pathlib import Path
if not __debug__:
    raise SystemExit('Run without -O so all assertions are checked.')
R=Path(__file__).resolve().parent
D=R.parent/'data'
def read(n):
    return list(csv.reader(open(D/(n+'.csv'))))[1:]
def write(n,labels,rows):
    with open(R/(n+'.csv'),'w') as f:
        w=csv.writer(f);w.writerow(labels.split());w.writerows(rows)
def masks(f):
    a=[l.split() for l in f.read_text().splitlines() if l.startswith('s')]
    assert len(set(len(v) for k,v in a))==1 and len(dict(a))==len(a)
    return dict(a)
def codes(s):
    n=0
    for c in s:
        if c=='X': n+=1
        yield n if c=='X' else 0
def project(a,i,j):
    return set(zip(codes(a[i]),codes(a[j])))-{(0,0)}
def paircount(s):return sum(0 not in z for z in s)
rows=[]
per_pair=[]
for block,m,*ref in read('cmpalign'):
    paths=[D/'masks'/(block+'.'+n+'.sto') for n in ['truth',m]]
    a,b=map(masks,paths)
    assert set(a)==set(b) and all(a[i].count('X')==b[i].count('X') for i in a)
    counts=[]
    for ix,(i,j) in enumerate(itertools.combinations(sorted(a),2)):
        x,y=project(a,i,j),project(b,i,j)
        vals=[paircount(x),paircount(y),paircount(x&y),len(x&y)-paircount(x&y),len(x)+paircount(x)]
        counts.append(vals)
        per_pair.append([block,m,str(ix),*map(str,vals)])
    p,q,h,g,n=map(sum,zip(*counts))
    scores=[(2*h+g)/n,h/p,h/q]
    assert max(abs(u-float(v)) for u,v in zip(scores,ref))<1e-6
    if '--binary' in sys.argv:
        exe=R.parent/'build/legacy/cmpalign'
        out=subprocess.check_output([exe,'-s',*paths],text=True)
        assert [float(u) for u in out.split()]==list(map(float,ref))
    rows.append([block,m,*[round(u,8) for u in scores]])
assert per_pair==read('example_counts')
write('scores','block alignment AMA SPS PPV',rows)
def bench(name):return {(int(t),m,int(j)):list(map(float,v)) for t,m,j,*v in read(name)}
t=bench('benchmarks')
old=bench('draft')
cmp=[]
for k,v in old.items():
    cmp.append([*k,*v,*t[k],sum(x==y for x,y in zip(v,t[k]))])
print('Draft scores in agreement',sum(r[-1] for r in cmp),'of',len(cmp)*3)
write('versions','table program panel old_Acc old_Sn old_PPV Acc Sn PPV matches',cmp)
for k in [1,2,3]:
    for i in sorted({p for z,m,p in t if z==k}):
        vals={m:x for (z,m,p),x in t.items() if z==k and i==p}
        print(k,i,'leaders',[[m for m,v in vals.items() if v[j]==max(a[j] for a in vals.values())] for j in range(3)])
for k in [1,2]:
    for j in range(1,4 if k==1 else 2):
        for x,y in [('FSA','(default)'),('FSA (--maxsn)','--maxsn')]:
            assert t[k,x,j]==t[k+6,y,j]
assert t[3,'FSA (--exonerate)',1]!=t[9,'--exonerate',1]
a={(int(k),m):v for k,m,*v in read('other')}
for x,y in [('FSA','(default)'),('FSA (--maxsn)','--maxsn')]:
    assert a[4,x]==a[10,y]
print('Yeast concordance',sorted((v[-1],m) for (k,m),v in a.items() if k==6)[-3:])
time={(int(k),m):v for k,m,*v in read('timings')}
out=[]
for j,n in enumerate([100,200,300,500]):
    x=int(time[12,'FSA --fast'][j]);y=int(time[12,'FSA --fast --parallelize 10'][j])
    z=time[13,str(n)] if j<2 else None
    if z: assert int(z[0])==x
    out.append([n,x,y,round(100*y/x,3),round(x/y,3),z[2] if z else ''])
print('Timings',out)
write('speed','sequences serial parallel percent speedup table13_parallel',out)
assert len(t)==131
assert t[8,'--fast',2]==t[2,'FSA',2] and t[8,'--fast --maxsn',2]==t[2,'FSA (--maxsn)',2]
assert t[3,'DIALIGN-TX',2][1]==.51>t[3,'Pecan',2][1]==.48
assert out[-1][3]==20.5
# Trace saved R summaries in the 2008 TeX source and compare to the draft.
import re
cached=[]
for n,line in enumerate((D.parent/'manuscript/manual.tex').read_text(encoding='latin1').splitlines(),1):
    m=re.search(r'"(.+?): AMA = ([\d.]+), SPS = ([\d.]+|NaN), PPV = ([\d.]+), FPR = ([\d.]+)',line)
    if not m:continue
    program,acc,sn,ppv,fpr=m.groups()
    assert abs(float(ppv)+float(fpr)-100)<.11
    cached.append([n,program,acc,sn,ppv,fpr])
write('archived_scores','line program AMA SPS PPV FPR',cached)
print('Metrics in original TeX comments',len(cached))
assert len(cached)==68
