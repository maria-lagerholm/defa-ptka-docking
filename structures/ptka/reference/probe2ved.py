import sys
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
     'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
atoms=[]
for l in open('2ved.pdb'):
    if l.startswith(('ATOM','HETATM')):
        atoms.append((l[:6].strip(),l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip(),
                      float(l[30:38]),float(l[38:46]),float(l[46:54])))
# CapB part = resnum > 1000
for ch in 'AB':
    seq={}
    for a in atoms:
        if a[0]=='ATOM' and a[1]==ch and a[2]>1000 and a[4]=='CA':
            seq[a[2]-1000]=AA3.get(a[3],'X')
    ks=sorted(seq)
    print(f"chain {ch} CapB residues {ks[0]}-{ks[-1]}, {len(ks)} modelled")
    print("  tail 215-230:", " ".join(f"{seq[k]}{k}" for k in ks if 215<=k<=230))
    if ch=='A':
        open('capb_2ved.seq','w').write("".join(seq.get(i,'-') for i in range(ks[0],ks[-1]+1)))
        open('capb_2ved.start','w').write(str(ks[0]))
# distance: ADP of one chain to Tyr tail of the other chain
adp={}
for a in atoms:
    if a[0]=='HETATM' and a[3]=='ADP': adp.setdefault(a[1],[]).append(a)
for ch in 'AB':
    other='B' if ch=='A' else 'A'
    for tch,label in ((ch,'same chain'),(other,'other chain')):
        best=None
        for a in atoms:
            if a[0]=='ATOM' and a[1]==tch and a[2]>1000 and 1215<=a[2]<=1230:
                for b in adp.get(ch,[]):
                    d=((a[5]-b[5])**2+(a[6]-b[6])**2+(a[7]-b[7])**2)**.5
                    if best is None or d<best[0]: best=(d,a[3],a[2]-1000,a[4],b[4])
        if best: print(f"  ADP(chain {ch}) -> tail 215-230 of {label} {tch}: closest {best[0]:.2f} A  {best[1]}{best[2]}:{best[3]} .. ADP:{best[4]}")
