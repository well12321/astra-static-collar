"""Certify a decreasing angular strip by working backward from the last patch.
The choices of strip width and energy coefficient are adjustable guesses.
Each accepted inequality is checked after the choices are made.
"""
from slopes import *
from model import metadata
from algebra import ratup,real
from math import prod
DELTA=Q(1,32)
STOCK=Q('0.000000001')
ACC=Q('0.000002')
OMEGA=[1,1,1,1,1]
KANG=4
def certify(path,datafile,steps=3,num=28,quiet=False,angular=KANG,terminal=Q("0.0075"),fine=False):
    start=time.perf_counter()
    rho=terminal
    assert rho>0 and num>0 and steps>0
    records=[]
    growth=real(1)
    for i in range(num-1,-1,-1):
        seg=Patch(path,i)
        n=20 if fine and i>=30 else 10 if fine and i>=27 else steps
        if i>=14 and i<=25:n+=2
        if i==0:n+=1
        r0=rho
        for j in range(n-1,-1,-1):
            left,right=Q(j,n),Q(j+1,n)
            h=seg.h/n
            if not records:speed=Q(32,10)
            else:speed=records[-1]['lam']*Q(11,10)+Q(1,1000)
            for k in range(5):
                r=ratup(rho+h*speed,10**8)
                out=bounds(seg,left,right,r,angular,DELTA,STOCK,ACC,OMEGA)
                if out['lam']*h+rho<=r:break
                speed=out['lam']*Q(11,10)
            assert out['lam']*h+rho<=r
            out.update(ileft=left,iright=right,segment=i,rhoend=rho)
            records.append(out)
            growth*=(real(h)*real(out['growth'])).exp()
            # A downward reset of Fourier radius is harmless in forward time.
            rho=ratup(out['lam']*h+rho,10**8)
            out['rhobegin']=rho
            assert rho<=r
        if not quiet:msg(i,out)
    records=records[::-1]
    old=Q(1)
    for i,u in enumerate(records):
        assert u['b']>u['a']>=0
        if i:assert records[i-1]['b']==u['a'] and records[i-1]['rhoend']==u['rhobegin']
        assert u['rho']>=u['rhobegin']>=u['rhoend']+u['lam']*(u['b']-u['a'])
        growth*=real(max(Q(1),u['beta']/old));old=u['beta']
    if not quiet:print('strip, amp, seconds',float(rho),growth,time.perf_counter()-start,flush=True)
    out=dict(subdivisions=steps,angular=angular,terminal=terminal,stock=STOCK,acc=ACC,delta=DELTA,weights=OMEGA,
             rho_start=rho,growth=ratup(growth,1000),records=records,**metadata())
    if datafile:Path(datafile).write_text(json.dumps(out,default=str,indent=1),encoding='utf8')
    return out
def read_atlas(fn):
    def recover(x):
        if isinstance(x,str):return Q(x)
        if isinstance(x,list):return [recover(t) for t in x]
        if isinstance(x,dict):return {k:(v if k in ('form','params') else recover(v)) for k,v in x.items()}
        return x
    return recover(json.loads(Path(fn).read_text('utf8')))
if __name__=='__main__':certify(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 3)

