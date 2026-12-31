from pathlib import Path
import csv,math,json,sys,hashlib,itertools,gzip,re
R=Path(__file__).resolve().parent
def need(x,why):
    if not x:raise ValueError(str(why))
def data(name):
    with (R/name).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))

from zipfile import ZipFile
alltiles=json.loads((R/'layouts.json').read_text());rows=data('improved.csv');seq=(R/'quilts.txt').read_text().splitlines();coords=data('coordinates.csv')
need(len(rows)==len(alltiles)==len(seq)==len(set(r['side'] for r in rows))==37,'count')
if len(sys.argv)>1:
    p=Path(sys.argv[1]);need(hashlib.sha256(p.read_bytes()).hexdigest()=='ea43c7728ada8bec7fe93d4ffc3dfa88f3b37f0b6be9a36e1e8ea1b1b64bb98a','baseline hash')
    with ZipFile(p) as z:original=[0]+[int(l.split()[0]) for l in z.read('MrsPerkinssQuilts.txt').splitlines()]
count=0
for row,line in zip(rows,seq):
    n=int(row['side']);tiles=alltiles[str(n)];k=len(tiles)
    need(int(row['old_count'])==k+1 and int(row['new_count'])==k and row['saved']=='1',n)
    if len(sys.argv)>1: need(original[n]==k+1,n)
    need(all(type(x)==type(y)==type(s)==int and 0<s<n and 0<=x<=n-s and 0<=y<=n-s for x,y,s in tiles),n)
    need(math.gcd(*(s for x,y,s in tiles))==1 and sum(s*s for x,y,s in tiles)==n*n,n)
    for (x,y,s),(a,b,c) in itertools.combinations(tiles,2):need(x+s<=a or a+c<=x or y+s<=b or b+c<=y,n)
    header=list(map(int,line.split()));need(header==[k,n,n]+[s for x,y,s in tiles],n)
    sky=[0]*n
    for i,(x,y,s) in enumerate(tiles,1):
        need(y==min(sky) and x==sky.index(y) and sky[x:x+s]==[y]*s,n);sky[x:x+s]=[y+s]*s
        need([int(v) for v in coords[count].values()]==[n,i,x,y,s],n);count+=1
    need(sky==[n]*n,n)
need(count==len(coords),'extra rows');print('PASS | 37 distinct sides |',count,'tiles | bounds, area, disjointness, gcd, CSV and encoding')
