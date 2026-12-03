# Global Needleman-Wunsch, BLOSUM62, affine gaps. Pure Python.
B62="""A R N D C Q E G H I L K M F P S T W Y V
A 4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
R -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
N -2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
D -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
C 0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
E -1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
G 0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
H -2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
L -1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
K -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
M -1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
F -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
S 1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
T 0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
V 0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 1 -2 -2 0 -3 -1 4"""
rows=B62.strip().split("\n"); hdr=rows[0].split()
M={}
for r in rows[1:]:
    f=r.split(); 
    for j,v in enumerate(f[1:]): M[(f[0],hdr[j])]=int(v)
def sc(a,b): return M.get((a,b),-4)
GO,GE=-11,-1
def nw(s1,s2):
    n,m=len(s1),len(s2); NEG=-10**9
    Mx=[[NEG]*(m+1) for _ in range(n+1)]; Ix=[[NEG]*(m+1) for _ in range(n+1)]; Iy=[[NEG]*(m+1) for _ in range(n+1)]
    pM=[[None]*(m+1) for _ in range(n+1)]; pX=[[None]*(m+1) for _ in range(n+1)]; pY=[[None]*(m+1) for _ in range(n+1)]
    Mx[0][0]=0
    for i in range(1,n+1): Ix[i][0]=GO+GE*(i-1); pX[i][0]='X' if i>1 else 'M'
    for j in range(1,m+1): Iy[0][j]=GO+GE*(j-1); pY[0][j]='Y' if j>1 else 'M'
    for i in range(1,n+1):
        for j in range(1,m+1):
            s=sc(s1[i-1],s2[j-1])
            cand=((Mx[i-1][j-1],'M'),(Ix[i-1][j-1],'X'),(Iy[i-1][j-1],'Y'))
            b=max(cand); Mx[i][j]=b[0]+s; pM[i][j]=b[1]
            cand=((Mx[i-1][j]+GO,'M'),(Ix[i-1][j]+GE,'X'),(Iy[i-1][j]+GO,'Y'))
            b=max(cand); Ix[i][j]=b[0]; pX[i][j]=b[1]
            cand=((Mx[i][j-1]+GO,'M'),(Ix[i][j-1]+GO,'X'),(Iy[i][j-1]+GE,'Y'))
            b=max(cand); Iy[i][j]=b[0]; pY[i][j]=b[1]
    i,j=n,m
    state=max((Mx[i][j],'M'),(Ix[i][j],'X'),(Iy[i][j],'Y'))[1]
    a1=a2=""
    while i>0 or j>0:
        if state=='M': a1=s1[i-1]+a1; a2=s2[j-1]+a2; state=pM[i][j]; i-=1; j-=1
        elif state=='X': a1=s1[i-1]+a1; a2='-'+a2; state=pX[i][j]; i-=1
        else: a1='-'+a1; a2=s2[j-1]+a2; state=pY[i][j]; j-=1
        if i==0 and j==0: break
        if i==0: state='Y'
        elif j==0: state='X'
    return a1,a2
capb=open('capb_2ved.seq').read().strip().replace('-','X')
start=int(open('capb_2ved.start').read())
ptka="".join(l.strip() for l in open('p96716.fasta') if not l.startswith('>'))
a1,a2=nw(capb,ptka)
# map
ci,pi=start-1,0; cmap={}
ident=algn=0
for x,y in zip(a1,a2):
    if x!='-': ci+=1
    if y!='-': pi+=1
    if x!='-' and y!='-':
        cmap[ci]=pi; algn+=1
        if x==y: ident+=1
print(f"CapB(2VED) {len(capb)} aa vs PtkA {len(ptka)} aa: {algn} aligned columns, {ident} identical = {100*ident/algn:.1f}%")
print()
print("CapB residue -> PtkA residue")
for c,label in [(55,'Walker A Lys (K55M mutant site)'),(221,'Tyr cluster Y221'),(222,'Y222'),(224,'Y224'),(225,'Y225 in neighbour active site'),(226,'G226')]:
    p=cmap.get(c)
    print(f"  CapB {capb[c-start]}{c:<4} -> PtkA {(ptka[p-1] if p else '?')}{p if p else '-':<5}  {label}")
print()
print("PtkA pocket residue -> CapB residue (reverse map)")
rev={v:k for k,v in cmap.items()}
for p,label in [(14,"Thr14?"),(19,'Thr19'),(59,'Lys59 Walker A'),(88,'Thr88'),(91,'Thr91'),(94,'Phe94'),(225,'Y225'),(227,'Y227'),(228,'Y228'),(223,'Ser223 PrkC site')]:
    c=rev.get(p)
    print(f"  PtkA {ptka[p-1]}{p:<4} -> CapB {(capb[c-start] if (c and 0<=c-start<len(capb)) else '?')}{c if c else '-':<5}  {label}")
