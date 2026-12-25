"""Level-1 MOSFET nodal simulator for the two-stage Miller op-amp (DC, AC, transient)."""
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

VDD, VCM = 1.8, 0.9
KP = {'n':300e-6,'p':60e-6}; VT={'n':0.45,'p':0.45}; LAM={'n':0.1,'p':0.1}
COX, COV, L = 8.63e-3, 3e-10, 0.5e-6
WL = dict(M1=1.1,M2=1.1,M3=5,M4=5,M5=4,M6=58,M7=23.2,M8=4)
MOS = [('M1','n','x','inn','tail'),('M2','n','o1','inp','tail'),('M3','p','x','x','vdd'),
       ('M4','p','o1','x','vdd'),('M5','n','tail','bias','0'),('M6','p','out','o1','vdd'),
       ('M7','n','out','bias','0'),('M8','n','bias','bias','0')]
N = ['x','o1','tail','out','bias','z','inn']; I={n:i for i,n in enumerate(N)}

def ids(t,wl,vd,vg,vs,dvt=0.0):
    """current flowing into the drain terminal"""
    s = 1 if t=='n' else -1
    vd,vg,vs = s*vd,s*vg,s*vs
    sw = 1
    if vd < vs: vd,vs,sw = vs,vd,-1
    vov, vds = vg-vs-VT[t]-dvt, vd-vs
    if vov<=0: i=0.0
    elif vds<vov: i=KP[t]*wl*(vov*vds-vds**2/2)*(1+LAM[t]*vds)
    else: i=KP[t]*wl/2*vov**2*(1+LAM[t]*vds)
    return s*sw*i

def stamps(p):
    R=[('o1','z',p['Rz'])]
    C=[('z','out',p['Cc']),('out','0',p['CL'])]
    for name,t,d,g,s in MOS:
        w=WL[name]*L
        C += [(g,s,2/3*w*L*COX+COV*w),(g,d,COV*w)]
    return R,C

def volt(v,src,n):
    return v[I[n]] if n in I and not (n=='inn' and not src['fb']) else src.get(n,0.0)

def residual(v,src,p,cap=None):
    f=np.zeros(len(N))
    def add(n,i):
        if n in I: f[I[n]]+=i
    V=lambda n:volt(v,src,n)
    for name,t,d,g,s in MOS:
        i=ids(t,WL[name],V(d),V(g),V(s),p.get('dvt',{}).get(name,0.0)); add(d,i); add(s,-i)
    R,C=stamps(p)
    for a,b,r in R: add(a,(V(a)-V(b))/r); add(b,(V(b)-V(a))/r)
    add('bias',-p['Iref']); add('out',1e-12*V('out'))
    if cap:
        vold,sold,h=cap
        for a,b,c in C:
            i=c*((V(a)-V(b))-(volt(vold,sold,a)-volt(vold,sold,b)))/h; add(a,i); add(b,-i)
    if src['fb']: f[I['inn']]=v[I['inn']]-v[I['out']]
    else: f[I['inn']]=v[I['inn']]-src['inn']
    return f

def solve(src,p,v0=None,cap=None):
    v=np.array([1.3,1.1,0.3,0.9,0.6,1.1,0.9]) if v0 is None else v0.copy()
    for _ in range(300):
        f=residual(v,src,p,cap)
        J=np.array([(residual(v+1e-7*e,src,p,cap)-f)/1e-7 for e in np.eye(len(N))]).T
        dv=np.linalg.solve(J+1e-12*np.eye(len(N)),-f)
        v+=np.clip(dv,-0.1,0.1)
        if np.max(np.abs(dv))<1e-9: return v
    raise RuntimeError("no convergence")

BASE=dict(Cc=1e-12,CL=2e-12,Rz=1.43e3,Iref=12e-6)

def bias_point(p):
    """find differential input that puts the open-loop output at mid-supply"""
    v=solve(dict(fb=True,inp=VCM,vdd=VDD),p)
    src=dict(fb=False,inp=VCM,inn=v[I['out']],vdd=VDD)
    for _ in range(30):
        v=solve(src,p,v); e=v[I['out']]-VCM
        src2=dict(src,inn=src['inn']+1e-6); g=(solve(src2,p,v)[I['out']]-v[I['out']])/1e-6
        src['inn']-=e/g
        if abs(e)<1e-6: break
    return solve(src,p,v),src

def ac(p,freqs,mode='dm'):
    v,src=bias_point(p); R,C=stamps(p)
    dx={'dm':dict(inp=.5,inn=-.5),'cm':dict(inp=1,inn=1),'ps':dict(vdd=1)}[mode]
    d=1e-6
    G=np.array([(residual(v+d*e,src,p)-residual(v,src,p))/d for e in np.eye(len(N))]).T
    bg=sum((residual(v,dict(src,**{k:src[k]+d*a}),p)-residual(v,src,p))/d*a/a for k,a in dx.items())
    out=[]
    for f in freqs:
        s=2j*np.pi*f; Y=G.astype(complex); b=bg.astype(complex)
        for a,c_,c in C:
            for n,m in ((a,c_),(c_,a)):
                if n not in I or n=='inn': continue
                for node,sign in ((n,1),(m,-1)):
                    if node in I and node!='inn': Y[I[n],I[node]]+=sign*s*c
                    else: b[I[n]]+=sign*s*c*dx.get(node,0)
        # 'inn' row is a source constraint, its value is carried by b
        col=Y[:,I['inn']].copy(); Y[:,I['inn']]=0; Y[I['inn'],I['inn']]=1
        vin=dx.get('inn',0); b=b+col*vin; b[I['inn']]=-vin
        out.append(np.linalg.solve(Y,-b)[I['out']])
    return np.array(out)

def metrics(p):
    f=np.logspace(1,9,401); h=ac(p,f); db=20*np.log10(abs(h)); ph=np.degrees(np.unwrap(np.angle(h)))
    k=np.argmax(db<0); fu=10**np.interp(0,[db[k],db[k-1]],np.log10([f[k],f[k-1]]))
    pm=180+np.interp(np.log10(fu),np.log10(f),ph)
    return f,h,db,ph,db[0],fu,pm

def tran(p,t,vin):
    src=dict(fb=True,inp=vin[0],vdd=VDD); v=solve(src,p); y=[v[I['out']]]
    for k in range(1,len(t)):
        new=dict(src,inp=vin[k]); v=solve(new,p,v,(v,src,t[k]-t[k-1])); src=new; y.append(v[I['out']])
    return np.array(y)

def save(name,xl,yl):
    plt.xlabel(xl); plt.ylabel(yl); plt.grid(True,which='both',alpha=.3); plt.tight_layout()
    plt.savefig(f'docs/images/{name}.png',dpi=130); plt.close()

if __name__=="__main__":
    p=BASE; v,src=bias_point(p)
    print("OP:",{n:round(float(v[I[n]]),3) for n in N if n!='inn'},"offset mV",round(float(src['inp']-src['inn'])*1e3,3))
    V=lambda n:volt(v,src,n)
    for name,t,d,g,s in MOS:
        sg=1 if t=='n' else -1
        vov=sg*(V(g)-V(s))-VT[t]; vds=sg*(V(d)-V(s))
        print(name,f"I={abs(ids(t,WL[name],V(d),V(g),V(s)))*1e6:.2f}uA vov={vov:.3f} vds={vds:.3f}","sat" if vds>vov>0 else "NOT SAT")
    f,h,db,ph,a0,fu,pm=metrics(p)
    print(f"gain {a0:.1f} dB, UGF {fu/1e6:.2f} MHz, PM {pm:.1f} deg")
    plt.subplot(211); plt.semilogx(f,db); plt.ylabel('Gain (dB)'); plt.grid(True)
    plt.subplot(212); plt.semilogx(f,ph); save('bode','Frequency (Hz)','Phase (deg)')
    cm=20*np.log10(abs(ac(p,[10],'cm')[0])); ps=20*np.log10(abs(ac(p,[10],'ps')[0]))
    print(f"CMRR {a0-cm:.1f} dB, PSRR+ {a0-ps:.1f} dB, power {VDD*(12+sum(abs(ids(t,WL[n],V(d),V(g),V(s))) for n,t,d,g,s in MOS if n in('M5','M7'))*1e6):.0f} uW")
    t=np.linspace(0,1e-6,1001); vin=np.where((t>0.1e-6)&(t<0.55e-6),1.2,0.6); y=tran(p,t,vin)
    d=np.gradient(y,t)/1e6; print(f"SR+ {d.max():.1f}  SR- {-d.min():.1f} V/us")
    plt.plot(t*1e6,vin,label='in'); plt.plot(t*1e6,y,label='out'); plt.legend(); save('step','Time (us)','V')
    x=np.linspace(0,1.8,91); g=None; o=[]
    for vi in x:
        g=solve(dict(fb=True,inp=vi,vdd=VDD),p,g); o.append(g[I['out']])
    good=x[np.abs(np.array(o)-x)<0.01]; print(f"unity-gain tracking range {good.min():.2f}-{good.max():.2f} V")
    plt.plot(x,o); plt.plot(x,x,'--'); save('icmr','Vin (V)','Vout (V)')
    for key,vals,lab in (('Cc',[0.5e-12,1e-12,2e-12],'Cc'),('CL',[1e-12,2e-12,5e-12],'CL'),('Rz',[1,1.43e3,4.3e3],'Rz')):
        for val in vals:
            f,h,db,ph,a0,fu,pm=metrics(dict(p,**{key:val})); print(f"{lab}={val:g}: UGF {fu/1e6:.2f} MHz PM {pm:.1f}")
            plt.semilogx(f,ph,label=f'{val:g}')
        plt.legend(); save(f'sweep_{lab}','Frequency (Hz)','Phase (deg)')
