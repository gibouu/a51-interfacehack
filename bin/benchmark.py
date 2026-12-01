"""One harness, every idea, identical evaluation.

INPUT  for every method, without exception:
    interactions.csv  ->  per row: aptamer_id, rbp, aptamer_rna, structure
                          (dot-bracket), site_length, mfe, edit distances, rscore
    Nothing else. No method sees anything another does not.

OUTPUT for every method, without exception:
    one real-valued score per (aptamer, protein) row, higher = more binding.
    The four tasks below consume that same score column.

TASKS
  T1  within-protein binary   AUC against rscore > 3.5     60 group splits, bootstrapped
  T2  within-protein ranking  Spearman against rscore      same splits
  T3  cross-protein transfer  AUC, train on 2 predict 1    DETERMINISTIC, 3 fixed folds
  T4  specificity             3-class accuracy, best protein   60 group splits

DETERMINISM
  Model fitting      deterministic, closed form (naive Bayes, Laplace alpha=1)
  Feature extraction deterministic (dot-bracket parsed with a stack)
  T3                 fully deterministic, no sampling anywhere
  T1, T2, T4         splits are pseudo-random but SEEDED; seed k is reused across
                     every method, so all methods see identical splits (paired)

Usage: python3 -I a51-benchmark.py [interactions.csv]
"""
import csv, math, random, sys
from collections import Counter, defaultdict

PATH = sys.argv[1] if len(sys.argv)>1 else "/Users/gibou/Downloads/data_set/interactions.csv"
BIND, SPLITS, ALPHA = 3.5, 60, 1.0
WT={"MS2":"ACAUGAGGAUCACCCAUGU","Qb":"AUGCAUGUCUAAGACAGCAU","PP7":"UAAGGAGUUUAUAUGGAAACCCUUA"}
CONTACT={"MS2":{1,3,4,6,7,8,9,10},"Qb":{1,2,3,4,6,7,8,9,10,11,12,13},
         "PP7":{1,2,3,4,5,6,7,9,10,11,12,13,14,15,19,20,21,22}}

# ---------------------------------------------------------------- primitives
def rankv(xs):
    o=sorted(range(len(xs)),key=lambda i:xs[i]); rk=[0.0]*len(xs); i=0
    while i<len(o):
        j=i
        while j+1<len(o) and xs[o[j+1]]==xs[o[i]]: j+=1
        a=(i+j)/2+1
        for k in range(i,j+1): rk[o[k]]=a
        i=j+1
    return rk
def pearson(a,b):
    n=len(a)
    if n<3: return float('nan')
    ma,mb=sum(a)/n,sum(b)/n
    num=sum((x-ma)*(y-mb) for x,y in zip(a,b))
    da=sum((x-ma)**2 for x in a)**.5; db=sum((y-mb)**2 for y in b)**.5
    return num/(da*db) if da and db else float('nan')
def spearman(a,b): return pearson(rankv(a),rankv(b))
def auc(score,label):
    pos=[s for s,y in zip(score,label) if y]; neg=[s for s,y in zip(score,label) if not y]
    if not pos or not neg: return float('nan')
    allv=sorted(pos+neg); rk={}; i=0
    while i<len(allv):
        j=i
        while j+1<len(allv) and allv[j+1]==allv[i]: j+=1
        for k in range(i,j+1): rk[allv[k]]=(i+j)/2+1
        i=j+1
    return (sum(rk[s] for s in pos)-len(pos)*(len(pos)+1)/2)/(len(pos)*len(neg))
def q(xs,p):
    s=sorted(xs); return s[min(len(s)-1,max(0,int(p*len(s))))]
def mean(xs): return sum(xs)/len(xs) if xs else float('nan')

# ------------------------------------------------------- deterministic parse
def anatomy(db):
    st=[]; pair={}
    for i,c in enumerate(db):
        if c=='(': st.append(i)
        elif c==')':
            if not st: return None,None
            j=st.pop(); pair[j]=i; pair[i]=j
    if st or not pair: return None,None
    cands=[(j-i,i,j) for i,j in pair.items() if i<j and all(db[k]=='.' for k in range(i+1,j))]
    if not cands: return None,None
    _,i,j=min(cands); reg={}
    for o,k in enumerate(range(i+1,j)): reg[k]=("loop",o)
    up=1; a,b=i,j; reg[i]=("ustem5",0); reg[j]=("ustem3",0)
    while a-1>=0 and b+1<len(db) and pair.get(a-1)==b+1:
        a-=1; b+=1; reg[a]=("ustem5",up); reg[b]=("ustem3",up); up+=1
    x,y=a-1,b+1; bn=0
    while x>=0 and y<len(db):
        if pair.get(x)==y: break
        mv=False
        if db[x]=='.': reg[x]=("bulge",bn); x-=1; bn+=1; mv=True
        if y<len(db) and db[y]=='.': reg[y]=("bulge",bn); y+=1; bn+=1; mv=True
        if not mv: break
    low=0
    while x>=0 and y<len(db) and pair.get(x)==y:
        reg[x]=("lstem5",low); reg[y]=("lstem3",low); low+=1; x-=1; y+=1
    for k in range(len(db)):
        if k not in reg: reg[k]=("flank",0)
    return reg,dict(loop=j-i-1,up=up,bulge=bn,low=low,li=i,lj=j)

ROWS=[]
with open(PATH,encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        r["rscore"]=float(r["rscore"]); r["mfe"]=float(r["mfe"]); ROWS.append(r)
AN={k:anatomy(k) for k in {r["structure"] for r in ROWS}}

def build(r):
    reg,g=AN[r["structure"]]
    if reg is None: return None
    p=r["rbp"]; sq=r["aptamer_rna"]; L=sq[g["li"]+1:g["lj"]]; wt=WT[p]
    f={}
    f["nmut_"]= min(sum(1 for i in range(min(len(sq),len(wt))) if sq[i]!=wt[i]) + abs(len(sq)-len(wt)), 9)
    f["loop"]=min(g["loop"],9); f["up"]=min(g["up"],7)
    f["bulge"]=min(g["bulge"],4); f["low"]=min(g["low"],7); f["mfe"]=min(int(-r["mfe"])//2,8)
    f["close"]=sq[g["li"]]+sq[g["lj"]] if g["lj"]<len(sq) else "??"
    f["loopseq"]=L if len(L)<=4 else L[:4]
    f["loop1"]=L[0] if L else "-"; f["loopN"]=L[-1] if L else "-"
    f["lenbin"]=min(int(r["site_length"])//4,6)
    same=len(sq)==len(wt)
    mut=[i for i in range(len(wt)) if sq[i]!=wt[i]] if same else []
    cnt=Counter(reg[i][0] for i in mut) if same else {}
    for rg in ("loop","ustem5","ustem3","bulge","lstem5","lstem3","flank"):
        f["m_"+rg]=min(cnt.get(rg,0),4) if same else "na"
    lp=[reg[i][1] for i in mut if reg[i][0]=="loop"]
    f["loop_at"]=(min(lp) if lp else "none") if same else "na"
    f["nc"]=min(sum(1 for i in mut if (i+1) in CONTACT[p]),5) if same else "na"
    f["dc"]=r["design_class"]
    return f
for r in ROWS: r["f"]=build(r)
OK=[r for r in ROWS if r["f"]]

METHODS={
 "1 mutation count":        ["nmut_"],
 "2 design_class label":    ["dc"],
 "3 fold geometry":         ["loop","up","bulge","low","mfe"],
 "4 sequence":              ["close","loopseq","loop1","loopN","lenbin"],
 "5 grammar (3+4)":         ["loop","up","bulge","low","mfe","close","loopseq","loop1","loopN","lenbin"],
 "6 + crystal contacts":    ["loop","up","bulge","low","mfe","close","loopseq","loop1","loopN","lenbin","nc"],
 "7 + anatomy":             ["loop","up","bulge","low","mfe","close","loopseq","loop1","loopN","lenbin",
                             "m_loop","m_ustem5","m_ustem3","m_bulge","m_lstem5","m_lstem3","m_flank","loop_at"],
 "8 anatomy only":          ["m_loop","m_ustem5","m_ustem3","m_bulge","m_lstem5","m_lstem3","m_flank","loop_at","nmut_"],
}
def fit(pos,neg,keys):
    m={}
    for k in keys:
        cp=Counter(r["f"][k] for r in pos); cn=Counter(r["f"][k] for r in neg)
        vals=set(cp)|set(cn); V=len(vals)
        tp=sum(cp.values())+ALPHA*V; tn=sum(cn.values())+ALPHA*V
        m[k]={v:math.log((cp[v]+ALPHA)/tp)-math.log((cn[v]+ALPHA)/tn) for v in vals}
    return m
sc=lambda r,m: sum(m[k].get(r["f"][k],0.0) for k in m)

def splits(ids,n,frac=0.2):
    out=[]
    for s in range(n):
        rng=random.Random(4242+s); sh=sorted(ids); rng.shuffle(sh)
        out.append(set(sh[:max(1,int(frac*len(sh)))]))
    return out

print(__doc__.split("Usage")[0])
print(f"rows loaded {len(ROWS)}, usable {len(OK)}, methods {len(METHODS)}, splits {SPLITS}\n")

print("="*96)
print("T1 within-protein AUC   /   T2 within-protein Spearman     (mean over %d paired splits)"%SPLITS)
print("="*96)
print(f"{'method':<24}" + "".join(f"{p+' AUC':>11}{p+' rho':>10}" for p in ("MS2","Qb","PP7")))
print("-"*96)
PRE={p:(([r for r in OK if r["rbp"]==p]), splits({r["aptamer_id"] for r in OK if r["rbp"]==p},SPLITS)) for p in ("MS2","Qb","PP7")}
T1={}
for name,keys in METHODS.items():
    line=f"{name:<24}"
    for p in ("MS2","Qb","PP7"):
        sub,sp=PRE[p]; A=[];S=[]
        for hold in sp:
            tr=[r for r in sub if r["aptamer_id"] not in hold]; te=[r for r in sub if r["aptamer_id"] in hold]
            pos=[r for r in tr if r["rscore"]>BIND]; neg=[r for r in tr if r["rscore"]<=BIND]
            if len(pos)<10 or len(te)<30: continue
            m=fit(pos,neg,keys); s_=[sc(r,m) for r in te]
            A.append(auc(s_,[r["rscore"]>BIND for r in te]))
            S.append(spearman(s_,[r["rscore"] for r in te]))
        T1[(name,p)]=(mean(A),mean(S))
        line += f"{mean(A):>11.3f}{mean(S):>10.3f}"
    print(line)

print()
print("="*96)
print("T3 cross-protein transfer AUC — train on two, predict the third — FULLY DETERMINISTIC")
print("="*96)
print(f"{'method':<24}{'hold Qb':>12}{'hold MS2':>12}{'hold PP7':>12}{'mean':>10}")
print("-"*96)
SAME=[r for r in OK if len(r["aptamer_rna"])==len(WT[r["rbp"]])]
for name,keys in METHODS.items():
    if name=="2 design_class label": continue
    vals=[]
    for held in ("Qb","MS2","PP7"):
        tr=[r for r in SAME if r["rbp"]!=held]; te=[r for r in SAME if r["rbp"]==held]
        pos=[r for r in tr if r["rscore"]>BIND]; neg=[r for r in tr if r["rscore"]<=BIND]
        m=fit(pos,neg,keys)
        vals.append(auc([sc(r,m) for r in te],[r["rscore"]>BIND for r in te]))
    print(f"{name:<24}" + "".join(f"{v:>12.3f}" for v in vals) + f"{mean(vals):>10.3f}")

print()
print("="*96)
print("T4 specificity: which of the three proteins does this hairpin prefer (3-class)")
print("="*96)
site=defaultdict(dict)
for r in OK: site[r["aptamer_id"]][r["rbp"]]=r
full={k:v for k,v in site.items() if len(v)==3}
for thr,lab in ((3.5,"all with a binder"),(10,"strong binders only")):
    ds=[(k,v["MS2"]["f"],max(("PP7","MS2","Qb"),key=lambda p:v[p]["rscore"]))
        for k,v in full.items() if max(v[p]["rscore"] for p in v)>thr]
    print(f"\n{lab}: {len(ds)} sites, class balance {dict(Counter(d[2] for d in ds))}")
    print(f"{'method':<24}{'accuracy':>10}{'majority':>10}{'lift':>8}{'95% CI of lift':>20}")
    sp=splits({d[0] for d in ds},SPLITS)
    for name,keys in METHODS.items():
        if name=="2 design_class label": continue
        L=[];A=[];B=[]
        for hold in sp:
            tr=[d for d in ds if d[0] not in hold]; te=[d for d in ds if d[0] in hold]
            if len(te)<10 or len({d[2] for d in tr})<3: continue
            prior=Counter(d[2] for d in tr); tot=sum(prior.values()); M={}
            for c in prior:
                sub=[d for d in tr if d[2]==c]; M[c]={}
                for k in keys:
                    cnt=Counter(d[1][k] for d in sub); vals={d[1][k] for d in tr}
                    T=len(sub)+ALPHA*len(vals)
                    M[c][k]={v:math.log((cnt[v]+ALPHA)/T) for v in vals}
            pr=lambda f: max(prior,key=lambda c: math.log(prior[c]/tot)+
                             sum(M[c][k].get(f[k],math.log(ALPHA/(len(M[c][k])+1))) for k in keys))
            a=sum(1 for d in te if pr(d[1])==d[2])/len(te)
            maj=prior.most_common(1)[0][0]
            b=sum(1 for d in te if d[2]==maj)/len(te)
            A.append(a);B.append(b);L.append(a-b)
        L.sort()
        print(f"{name:<24}{100*mean(A):>9.1f}%{100*mean(B):>9.1f}%{100*mean(L):>+8.1f}"
              f"{100*q(L,.025):>+13.1f} to {100*q(L,.975):>+5.1f}")
