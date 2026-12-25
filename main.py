# Exact set cover: dual-bound decision search over Python bitmasks.
# Bounds: greedy upper bound, dual-ascent lower bound, top-r gains pruning.
import os,sys
sys.setrecursionlimit(10000)
def solve_one(U,masks):
    full=(1<<U)-1
    ms=list({m for m in masks if m})
    union=0
    for m in ms: union|=m
    if union!=full: return -1
    if full in ms: return 1
    ms.sort(key=int.bit_count,reverse=True)
    kept=[]
    for m in ms:
        for k in kept:
            if not m&~k: break
        else: kept.append(m)
    ms=tuple(kept)
    esets=[[] for _ in range(U)]
    for i,m in enumerate(ms):
        x=m
        while x:
            l=x&-x; esets[l.bit_length()-1].append(i); x^=l
    esets=tuple(tuple(s) for s in esets)
    order=tuple(sorted(range(U),key=lambda e:len(esets[e])))
    u=full; ub=0
    while u:
        b=max(ms,key=lambda m:(m&u).bit_count()); u&=~b; ub+=1
    # dual-ascent lower bound (rarest first)
    slack=[1.0]*len(ms); tot=0.0
    for e in order:
        d=min(slack[i] for i in esets[e])
        if d>1e-12:
            tot+=d
            for i in esets[e]: slack[i]-=d
    import math
    lb=max((U+ms[0].bit_count()-1)//ms[0].bit_count(),math.ceil(tot-1e-9))
    if lb>=ub: return ub
    fail={}
    def can(unc,r,ms=ms,esets=esets,order=order,fail=fail):
        if not unc: return True
        if r<=0: return False
        if r==1:
            for m in ms:
                if not unc&~m: return True
            return False
        if fail.get(unc,-1)>=r: return False
        pc=unc.bit_count()
        # top-r gains bound via counting (gain <= 40)
        counts=[0]*41
        for m in ms:
            g=(m&unc).bit_count()
            if g: counts[g]+=1
        need=pc; slots=r
        g=40
        while g and slots:
            c=counts[g]
            if c:
                take=c if c<slots else slots
                need-=take*g; slots-=take
                if need<=0: break
            g-=1
        if need>0:
            fail[unc]=r; return False
        for e in order:
            if (unc>>e)&1: be=e; break
        cands=sorted(esets[be],key=lambda i:-(ms[i]&unc).bit_count())
        seen=[]
        for i in cands:
            inter=ms[i]&unc
            dup=False
            for s in seen:
                if not inter&~s: dup=True; break
            if dup: continue
            seen.append(inter)
            if can(unc&~ms[i],r-1): return True
        if fail.get(unc,-1)<r: fail[unc]=r
        return False
    for k in range(lb,ub):
        if can(full,k): return k
    return ub
def main():
    ind=os.environ.get('MAKEFUN_INPUT_DIR','/input'); outd=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
    name=os.listdir(ind)[0]
    data=list(map(int,open(os.path.join(ind,name),'rb').read().split()))
    it=iter(data); T=next(it); ans=[]
    for _ in range(T):
        U=next(it); M=next(it); masks=[]
        for _ in range(M):
            k=next(it); m=0
            for _ in range(k): m|=1<<next(it)
            masks.append(m)
        ans.append(str(solve_one(U,masks)))
    os.makedirs(outd,exist_ok=True)
    open(os.path.join(outd,name.rsplit('.',1)[0]+'.out'),'w').write('\n'.join(ans)+'\n')
if __name__=='__main__': main()
