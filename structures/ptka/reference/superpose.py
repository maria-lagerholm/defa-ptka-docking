import math, json
def load(fn):
    out=[]
    for l in open(fn):
        if l.startswith(('ATOM','HETATM')):
            out.append([l[:6].strip(),l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip(),
                        float(l[30:38]),float(l[38:46]),float(l[46:54]),l])
    return out
ved=load('2ved.pdb'); af=load('ptka_af.pdb')
capbCA={a[2]-1000:a for a in ved if a[0]=='ATOM' and a[1]=='A' and a[2]>1000 and a[4]=='CA'}
afCA={a[2]:a for a in af if a[4]=='CA'}
cmap=json.load(open('cmap.json'))
pairs=[(capbCA[int(c)],afCA[p]) for c,p in cmap.items() if int(c) in capbCA and p in afCA]
def jacobi(A,n=4):
    V=[[1.0 if i==j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(200):
        off=max(((abs(A[i][j]),i,j) for i in range(n) for j in range(i+1,n)))
        if off[0]<1e-13: break
        p,q=off[1],off[2]
        th=0.5*math.atan2(2*A[p][q], A[q][q]-A[p][p]); c,s=math.cos(th),math.sin(th)
        for k in range(n):
            akp=c*A[k][p]-s*A[k][q]; akq=s*A[k][p]+c*A[k][q]; A[k][p],A[k][q]=akp,akq
        for k in range(n):
            apk=c*A[p][k]-s*A[q][k]; aqk=s*A[p][k]+c*A[q][k]; A[p][k],A[q][k]=apk,aqk
        for k in range(n):
            vkp=c*V[k][p]-s*V[k][q]; vkq=s*V[k][p]+c*V[k][q]; V[k][p],V[k][q]=vkp,vkq
    return [A[i][i] for i in range(n)],V
def fit(P,Q):
    n=len(P)
    cP=[sum(p[i] for p in P)/n for i in range(3)]; cQ=[sum(q[i] for q in Q)/n for i in range(3)]
    Pc=[[p[i]-cP[i] for i in range(3)] for p in P]; Qc=[[q[i]-cQ[i] for i in range(3)] for q in Q]
    S=[[sum(Qc[k][i]*Pc[k][j] for k in range(n)) for j in range(3)] for i in range(3)]
    (Sxx,Sxy,Sxz),(Syx,Syy,Syz),(Szx,Szy,Szz)=S
    N=[[Sxx+Syy+Szz, Syz-Szy,      Szx-Sxz,      Sxy-Syx],
       [Syz-Szy,     Sxx-Syy-Szz,  Sxy+Syx,      Szx+Sxz],
       [Szx-Sxz,     Sxy+Syx,     -Sxx+Syy-Szz,  Syz+Szy],
       [Sxy-Syx,     Szx+Sxz,      Syz+Szy,     -Sxx-Syy+Szz]]
    w,V=jacobi([r[:] for r in N])
    k=w.index(max(w)); q=[V[i][k] for i in range(4)]
    nrm=math.sqrt(sum(x*x for x in q)); q=[x/nrm for x in q]
    q0,q1,q2,q3=q
    R=[[q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3),         2*(q1*q3+q0*q2)],
       [2*(q1*q2+q0*q3),         q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)],
       [2*(q1*q3-q0*q2),         2*(q2*q3+q0*q1),         q0*q0-q1*q1-q2*q2+q3*q3]]
    rms=math.sqrt(sum(sum((sum(R[i][j]*Qc[k][j] for j in range(3))-Pc[k][i])**2 for i in range(3)) for k in range(n))/n)
    return R,cQ,cP,rms
sel=pairs[:]
for it in range(8):
    P=[(b[5],b[6],b[7]) for a,b in sel]; Q=[(a[5],a[6],a[7]) for a,b in sel]
    R,cQ,cP,rms=fit(P,Q)
    def app(x,R=R,cQ=cQ,cP=cP):
        v=[x[i]-cQ[i] for i in range(3)]
        return [sum(R[i][j]*v[j] for j in range(3))+cP[i] for i in range(3)]
    d=[(math.dist(app((a[5],a[6],a[7])),(b[5],b[6],b[7])),a,b) for a,b in sel]
    print(f"  cycle {it}: {len(sel)} CA pairs, RMSD {rms:.2f} A")
    keep=[(a,b) for dd,a,b in d if dd<=3.0]
    if len(keep)==len(sel) or len(keep)<60: break
    sel=keep
print(f"  FINAL: CapB(2VED chain A) -> AlphaFold PtkA on {len(sel)} CA pairs, RMSD {rms:.2f} A")
lig=[a for a in ved if a[0]=='HETATM' and a[1]=='A' and a[3] in ('ADP','MG')]
out=[]
for a in lig:
    x,y,z=app((a[5],a[6],a[7])); l=a[8]
    ch='C' if a[3]=='ADP' else 'D'
    out.append(l[:21]+ch+l[22:30]+"%8.3f%8.3f%8.3f"%(x,y,z)+l[54:])
open('adp_mg_in_ptka_frame.pdb','w').writelines(out)
print(f"  transplanted {len(out)} ligand atoms (ADP chain C, MG chain D)")
# neighbour tyrosine tail (chain B of 2VED, residues 1215-1228) in the PtkA frame
tail=[]
for a in ved:
    if a[0]=='ATOM' and a[1]=='B' and 1215<=a[2]<=1228:
        x,y,z=app((a[5],a[6],a[7])); l=a[8]
        tail.append(l[:21]+'E'+l[22:30]+"%8.3f%8.3f%8.3f"%(x,y,z)+l[54:])
open('neighbour_tail_in_ptka_frame.pdb','w').writelines(tail)
near={}
for a in af:
    for b in out:
        bx,by,bz=float(b[30:38]),float(b[38:46]),float(b[46:54])
        d=math.dist((a[5],a[6],a[7]),(bx,by,bz))
        if d<=4.5:
            k=(a[2],a[3])
            if k not in near or d<near[k]: near[k]=d
print("\nPtkA residues within 4.5 A of the transplanted ADP/Mg (the real ATP pocket):")
print("   "+", ".join(f"{k[1]}{k[0]}" for k in sorted(near)))
for k in sorted(near): print(f"     {k[1]}{k[0]:<5} {near[k]:.2f} A")
paper={19,59,88,91,94}
print("\n  paper's pocket residues (Thr19, Lys59, Thr88, Thr91, Phe94) that actually line the nucleotide:",
      sorted({k[0] for k in near} & paper), " not lining it:", sorted(paper-{k[0] for k in near}))
tailres=[a for a in af if 218<=a[2]<=237]
dm=min((math.dist((a[5],a[6],a[7]),(float(b[30:38]),float(b[38:46]),float(b[46:54]))),a[3],a[2]) for a in tailres for b in out)
print(f"\n  AF PtkA's OWN C-terminal tail (218-237): closest approach to its own nucleotide = {dm[0]:.1f} A ({dm[1]}{dm[2]})")

# ---- activator (CapA1 C-terminal domain) footprint on the kinase, mapped to PtkA numbering ----
rev={v:int(k) for k,v in cmap.items()}
fwd={int(k):v for k,v in cmap.items()}
capa=[a for a in ved if a[0]=='ATOM' and a[1]=='A' and a[2]<1000]
print(f"\nCapA1 activator domain in 2VED chain A: residues {min(a[2] for a in capa)}-{max(a[2] for a in capa)}")
foot={}
for a in capa:
    for b in ved:
        if b[0]=='ATOM' and b[1]=='A' and b[2]>1000:
            d=math.dist((a[5],a[6],a[7]),(b[5],b[6],b[7]))
            if d<=4.5:
                c=b[2]-1000
                if c not in foot or d<foot[c]: foot[c]=d
pt=sorted({fwd[c] for c in foot if c in fwd})
print(f"  activator contacts {len(foot)} CapB residues -> {len(pt)} PtkA-equivalent residues:")
print("   PtkA: "+", ".join(str(x) for x in pt))
# contiguous ranges
rngs=[];s=p=None
for x in pt:
    if s is None: s=p=x
    elif x==p+1: p=x
    else: rngs.append((s,p)); s=p=x
rngs.append((s,p))
print("   as ranges: "+", ".join(f"{a}-{b}" if a!=b else str(a) for a,b in rngs))
# does the activator footprint overlap the nucleotide pocket?
pocket={10,11,14,52,55,56,57,58,59,60,61,83,88,161,215,216}
print(f"   overlap with the ATP pocket: {sorted(set(pt)&pocket) or 'none'}")
# write the activator in the PtkA frame too
act=[]
for a in capa:
    x,y,z=app((a[5],a[6],a[7])); l=a[8]
    act.append(l[:21]+'T'+l[22:30]+"%8.3f%8.3f%8.3f"%(x,y,z)+l[54:])
open('tkma_site_mimic_in_ptka_frame.pdb','w').writelines(act)
print(f"  wrote {len(act)} activator-domain atoms (chain T) in the PtkA frame")
# where does the neighbour tail land relative to PtkA residues?
tl=[l for l in open('neighbour_tail_in_ptka_frame.pdb')]
tn={}
for a in af:
    for b in tl:
        d=math.dist((a[5],a[6],a[7]),(float(b[30:38]),float(b[38:46]),float(b[46:54])))
        if d<=4.5:
            if a[2] not in tn or d<tn[a[2]]: tn[a[2]]=d
print(f"\n  neighbour subunit's Tyr tail footprint on PtkA: "+", ".join(str(x) for x in sorted(tn)))
