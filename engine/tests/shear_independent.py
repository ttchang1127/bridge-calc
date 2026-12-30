"""抗剪獨立重算（不 import bridgecalc）：供 test_shear_tw.py 對照用，不是引擎的一部分。

連續梁用轉角位移法逐載重平衡；規範公式直接用 kgf、cm 制。MV 求彎矩剪力，live 掃描 HS20-44，section 回傳每腹板結果。"""
from math import sqrt
KG=9.80665e-3   # kN per kgf
AX=(36.0,144.0,144.0)          # HS20-44（公路橋梁設計規範 109.01 §3.6）
def ends(spans,loads):
    """loads=[(p,P)] 集中、[(a,b,w)] 均布（里程）。回傳各支承彎矩（下垂為正，兩端 0）。轉角位移法，EI=1。"""
    n=len(spans); xs=[0.0]
    for L in spans: xs.append(xs[-1]+L)
    fl=[0.0]*n; fr=[0.0]*n           # 固端彎矩大小（上拱為正值）
    for q in loads:
        for i,L in enumerate(spans):
            if len(q)==2:
                a=q[0]-xs[i]
                if 0<a<L: fl[i]+=q[1]*a*(L-a)**2/L**2; fr[i]+=q[1]*a*a*(L-a)/L**2
            else:
                a=max(q[0]-xs[i],0.0); b=min(q[1]-xs[i],L); w=q[2]
                if b>a:
                    F=lambda t:(L*L*t*t/2-2*L*t**3/3+t**4/4); G=lambda t:(L*t**3/3-t**4/4)
                    fl[i]+=w*(F(b)-F(a))/L**2; fr[i]+=w*(G(b)-G(a))/L**2
    N=n+1; K=[[0.0]*N for _ in range(N)]; f=[0.0]*N
    for i,L in enumerate(spans):
        K[i][i]+=4/L; K[i][i+1]+=2/L; K[i+1][i]+=2/L; K[i+1][i+1]+=4/L
        f[i]+=fl[i]; f[i+1]-=fr[i]       # 桿端彎矩（順時針正）左 −fl、右 +fr；節點平衡
    for c in range(N):
        p=max(range(c,N),key=lambda r:abs(K[r][c])); K[c],K[p]=K[p],K[c]; f[c],f[p]=f[p],f[c]
        for r in range(c+1,N):
            m=K[r][c]/K[c][c]; f[r]-=m*f[c]
            for k in range(c,N): K[r][k]-=m*K[c][k]
    th=[0.0]*N
    for r in reversed(range(N)): th[r]=(f[r]-sum(K[r][k]*th[k] for k in range(r+1,N)))/K[r][r]
    M=[0.0]*N
    for i,L in enumerate(spans):
        ml=4/L*th[i]+2/L*th[i+1]-fl[i]; mr=2/L*th[i]+4/L*th[i+1]+fr[i]
        M[i]=ml if i else 0.0; M[i+1]=-mr if i+1<n else 0.0
    return xs,M
def MV(spans,loads,x):
    """斷面 x（跨內）彎矩與剪力；集中載重恰在 x 時傳回 (M, 載重在左的 V, 載重在右的 V)。"""
    xs,E=ends(spans,loads); i=max(k for k in range(len(spans)) if xs[k]<=x+1e-12 and k<len(spans)); L=spans[i]; a=x-xs[i]
    R=(E[i+1]-E[i])/L; m=0.0; cut=0.0
    for q in loads:
        if len(q)==2:
            p=q[0]-xs[i]
            if 0<=p<=L:
                R+=q[1]*(L-p)/L
                if p<a-1e-9: m-=q[1]*(a-p); cut+=q[1]
        else:
            u=max(q[0]-xs[i],0.0); v=min(q[1]-xs[i],L)
            if v>u:
                R+=q[2]*(v-u)*(L-(u+v)/2)/L; b=min(v,a)
                if b>u: m-=q[2]*(b-u)*(a-(u+b)/2); cut+=q[2]*(b-u)
    at=sum(q[1] for q in loads if len(q)==2 and abs(q[0]-x)<1e-9)
    return E[i]+R*a+m, R-cut-at, R-cut
def trucks(tot,x,step):
    V=[4.25+.25*k for k in range(20)]+[9.15]
    for v in V:
        for P,d in ((AX,(0,4.25,4.25+v)),(AX[::-1],(0,v,4.25+v))):
            st=[-d[2]+step*k for k in range(int((tot+d[2])/step)+1)]+[x-t for t in d]
            for s in st:
                ld=[(s+t,p) for t,p in zip(d,P) if 0<=s+t<=tot]
                if ld: yield ld
def impact(L): return min(15.24/(L+38.1),0.3)
def live(spans,x,step=0.5):
    """每車道：{+1:(M,Vlo,Vhi), -1:…, 'V':(Vmax,Vmin)}"""
    tot=sum(spans); best={1:(0.0,0,0),-1:(0.0,0,0)}; vmax=vmin=0.0
    n=int(round(tot/0.1)); il=[]
    for k in range(n+1):
        p=tot*k/n; il.append((p,)+MV(spans,[(p,1.0)],x) if 0<p<tot else (p,0,0,0))
    for ld in trucks(tot,x,step):
        m,a,b=MV(spans,ld,x); lo,hi=min(a,b),max(a,b); vmax=max(vmax,hi); vmin=min(vmin,lo)
        for s in (1,-1):
            if s*m>s*best[s][0]+1e-9: best[s]=(m,lo,hi)
            elif s*m>0 and abs(m-best[s][0])<=1e-9: best[s]=(best[s][0],min(lo,best[s][1]),max(hi,best[s][2]))
    def lane(sel,PC,pts):   # sel(p 影響值)→該區放均布
        ld=[]
        for k in range(n):
            if sel(il[k])+sel(il[k+1])>0: ld.append((il[k][0],il[k+1][0],9.4))
        return ld+[(p,PC) for p in pts]
    xs=[0.0]
    for L in spans: xs.append(xs[-1]+L)
    for s in (1,-1):
        pk=[]
        for i in range(len(spans)):
            c=[(s*MV(spans,[(p,1.0)],x)[0],p) for p in [xs[i]+spans[i]*k/800 for k in range(1,800)]+([x] if xs[i]<x<xs[i+1] else [])]
            pk.append(max(c))
        pk=[p for v,p in sorted(pk,reverse=True) if v>1e-9][:1 if s>0 else 2]
        ld=lane(lambda r:s*r[1],80.0,pk)
        if len(ld)>len(pk):
            m,a,b=MV(spans,ld,x)
            if s*m>s*best[s][0]: best[s]=(m,min(a,b),max(a,b))
    up=sum(9.4*max(0,(il[k][3 if il[k][0]>=x-1e-9 else 2]+il[k+1][3 if il[k][0]>=x-1e-9 else 2])/2)*(il[k+1][0]-il[k][0]) for k in range(n))
    dn=sum(9.4*min(0,(il[k][3 if il[k][0]>=x-1e-9 else 2]+il[k+1][3 if il[k][0]>=x-1e-9 else 2])/2)*(il[k+1][0]-il[k][0]) for k in range(n))
    a,b=MV(spans,[(x,1.0)],x)[1:]
    hi=max(max(r[2],r[3]) for r in il[1:-1]); lo=min(min(r[2],r[3]) for r in il[1:-1])
    best['V']=(max(vmax,up+116*max(hi,a,b)),min(vmin,dn+116*min(lo,a,b)))
    return best
def section(spans,x,wdc,wdw,lanes,P,e,Ps,X,sec,fc,bw,n):
    """每腹板 (Vu,d,Vp,Vcw,Vci,控制側)；sec=(A,I,yb,h) mm；X 各支承 M2。只取 |Vu| 最大方向。"""
    A,I,yb,h=sec; xs=[0.0]
    for L in spans: xs.append(xs[-1]+L)
    i=max(k for k in range(len(spans)) if xs[k]<=x); Ls=spans[i]; a=x-xs[i]; tot=xs[-1]
    M2=X[i]+(X[i+1]-X[i])*a/Ls; V2=(X[i+1]-X[i])/Ls
    D,VD,_=MV(spans,[(0,tot,wdc+wdw)],x); lv=live(spans,x); fac=lanes
    Iv=impact(max(a,Ls-a)); ln=len(spans)
    if ln==1: Lneg=Ls
    else:
        near=i if (i>=1 and (i>ln-2 or a<=Ls-a)) else i+1; Lneg=(spans[near-1]+spans[near])/2
    LM={1:(1+impact(Ls))*fac,-1:(1+impact(Lneg))*fac}
    c=[1.3*(VD+1.67*v*(1+Iv)*fac) for v in lv['V']]; Vu=max(c+[t+V2 for t in c],key=abs); s=1 if Vu>0 else -1
    # kgf、cm 制
    f=fc/0.0980665; sf=sqrt(f); Ac=A/100; Ic=I/1e4; b=bw/10*n; Pk=P/KG
    side=-1 if D+M2<0 else 1; dep=lambda m:max((h-yb+e) if m>0 else (yb-e),0.8*h)/10
    Vp=abs(Ps)/KG*(1 if Ps*s>=0 else -1); d=dep(side)
    Vcw=(0.93*sf+0.3*Pk/Ac)*b*d+Vp; Vci=[]
    for m in (1,-1):
        M,lo,hi=lv[m]; U=1.3*(D+1.67*M*LM[m]); Mm=m*(U-D)
        if m*(U+M2)<=0 or Mm<=0: continue
        yt=(yb if m>0 else h-yb)/10; T=1e2/KG
        fpe=Pk/Ac+m*(Pk*e/10-M2*T)*yt/Ic; fd=m*D*T*yt/Ic; Mcr=Ic/yt*(1.6*sf+fpe-fd)
        for v in (lo,hi):   # 軸重在斷面上：左、右兩側各算一次
            Vi=s*(1.3*(VD+1.67*v*LM[m])-VD)/KG
            Vci.append((max(0.16*sf*b*dep(m)+s*VD/KG+Vi*Mcr/(Mm*T),0.45*sf*b*dep(m)),m))
    vci=min(Vci) if Vci else (float('inf'),0)
    k=KG/n
    return dict(Vu=abs(Vu)/n,d=d*10,Vp=Vp*k,Vcw=Vcw*k,Vci=vci[0]*k,side=vci[1],Mpos=lv[1],Mneg=lv[-1],Vlive=lv['V'])
