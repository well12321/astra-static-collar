"""A posteriori proof on the shrinking angular Taylor disk."""
import csv,sys,time,json
from pathlib import Path
from fractions import Fraction as Q
from flint import arb
import hodograph as h
import fold_defect as defects
from fold_bounds import Part,box,solve,Ball
from patch import Patch
from algebra import real,ratup
from depth import cover,upper,lower,symmetric,show
from atlas import read_atlas
from model import metadata,ell

def entry_time():
    assert ell in (Q(1),Q('0.90'))
    return Q('2.5452') if ell==1 else Q('2.484')
if not __debug__:raise RuntimeError('Assertions required.')

weights=list(map(Q,'1 .14 .05 .05 .15 .02 .075 .67 .67 27 .21 .05 3.8 3.8 205 .14'.split()))
D=Q('0.01')
R0=Q('0.142')
CAP=Q('0.000003')
PIECES=8
SUB=6

def normsum(values):return sum(v*w for v,w in zip(values,weights))
def envelope(p,l,r,R,delta=D,cap=CAP):
    x,z=box(p,l,r,R,delta,6,[cap/w for w in weights])
    J,q,im=solve(x,z,True)
    b=Ball.S
    M=[[Q(v.norm(),b) for v in row] for row in J]
    # Two independent column tests. M uses the same norm and
    # derivative-on-predictor convention as the Fourier proof.
    row=[normsum(x) for x in zip(*M)]
    L=max(c/w for c,w in zip(row[:16],weights))
    rate=max(c/w for c,w in zip(row[16:],weights))
    coeff=[max((m[i]+m[16+i]/delta)/w for i,w in enumerate(weights)) for m in M]
    transfer=[[Q(v.norm(),b) for v in row] for row in im]
    factors=[v.bound() for v in x[6:11]]+[v.bound() for v in z[6:11]]+[z[0].bound()]
    return dict(growth=ratup(L,10**9),rate=ratup(rate,10**9),sensitivity=[ratup(u,10**9) for u in coeff],
                inverse=[[ratup(x,10**12) for x in v] for v in transfer],
                factors=[ratup(x,10**11) for x in factors],i=p.i,l=l,r=r,disk=R)
def rembudget(env,res):
    # F of the predictor differs from its formal derivative both through
    # the implicit solve and through its ten compatibility equations.
    cost=[sum(a*b for a,b in zip(row,res[:5])) for row in env['inverse']]
    tau=cost[3]
    cost[3]=Q(0)
    v=env['factors']
    eff=[tau]+[x*tau for x in v[:5]]+cost+[x*tau+v[-1]*s for x,s in zip(v[5:10],cost)]
    full=[x+y for x,y in zip(eff,res[5:])]
    return [ratup(x,10**25) for x in full]
def make(predict,folder,subs=SUB,debug=False,size=PIECES,end=Q(1),offset=Q(0)):
    out=Path(folder);out.mkdir(exist_ok=True,parents=True)
    records=[];R=R0;old=None
    for i in range(size):
        p=Part(predict,i,even=not offset)
        assert (p.lo,p.hi)==(end*Q(i,size),end*Q(i+1,size))
        if old:
            assert p.K==old.K
            cost=normsum(defects.jumps(defects.endpoint(p,0),defects.endpoint(old,1),R,D))
        else:cost=Q(0)
        if not debug:res=defects.residual(p,R,D)
        else:res=[Q(0)]*21
        for j in range(subs):
            l,r=Q(j,subs),Q(j+1,subs)
            h0=p.h*(r-l)
            info=envelope(p,l,r,R)
            beta=info['rate']
            info.update(defect=res,forcing=rembudget(info,res),jump=ratup(cost,10**26) if not j else Q(0))
            R=R-ratup(h0*beta,10**13)
            info['enddisk']=R
            assert R>0
            records.append(info)
        old=p
        print('fold',i,'end_radius',float(R),'growth',float(info['growth']),'rate',float(beta),
              'forcing',float(normsum(info['forcing'])),flush=True)
    if not debug:(out/'disk.json').write_text(json.dumps(records,default=str,indent=1),encoding='utf8')
    return records
def initial_error(path,regular,predict,offset=Q(0)):
    atlas=read_atlas(Path(regular)/'atlas.json')
    with (Path(regular)/'energy.csv').open('r',encoding='utf-8-sig',newline='') as f:
        records=list(csv.DictReader(f))
    rec=records[-1]
    assert Q(rec['strip_right'])>=R0 and atlas['delta']>=D
    t=Q(rec['right'])
    b=Q(rec['beta']);E=Q(rec['energy_upper'])
    assert t==entry_time() and b>=1 and E<atlas['stock']
    assert all(atlas[k]==v for k,v in metadata().items())
    w=atlas['weights']
    idx=int(rec['patch'])
    p=Patch(path,idx)
    assert t==p.hi
    # Embed each Fourier wave into the Taylor algebra at angle zero.
    mult=t**3*max(max(weights[1+i]*t/3,weights[6+i],weights[11+i]/b)/w[i] for i in range(5))
    jump=normsum(defects.initial_cost(p,Part(predict,0,even=not offset),R0,D,offset))
    return ratup(jump+E*mult,10**26),ratup(mult,10**8),ratup(jump,10**26)
def propagate(predict,records,start,folder,end=Q(1),offset=Q(0)):
    prev=Q(0);R=R0;E=start;bound=[];trials=[]
    for info in records:
        p=Part(predict,info['i'],even=not offset)
        l,r=info['l'],info['r']
        a,b=p.trange(l,r)
        assert info['disk']==R and a==prev
        u=b-a
        prev=b;R=info['enddisk']
        assert info['disk']-R>=info['rate']*u and R>0
        E=ratup(real(E+info['jump']+u*normsum(info['forcing']))*(real(info['growth']*u)).exp(),10**24)
        assert E<CAP,(a,b,float(E))
        # If only pointwise values are needed at theta zero, use the
        # difference between F(true) and the polynomial derivative.
        v=[ratup(e*E+f,10**23) for e,f in zip(info['sensitivity'],info['forcing'])]
        bound.append(dict(i=p.i,l=l,r=r,a=a,b=b,E=E,velocity=v,disk=R))
        trials.append([p.i,str(a),str(b),show(lower(R)),show(upper(info['rate'])),show(upper(info['growth'])),
                       show(upper(info['jump'])),show(upper(normsum(info['forcing']))),show(upper(E)),show(upper(v[0]))])
    assert prev==end
    print('disk complete',float(E),float(max(t['velocity'][0] for t in bound)),flush=True)
    if folder:
        out=Path(folder)
        (out/'dynamics.json').write_text(json.dumps(bound,default=str,indent=1),encoding='utf8')
        with (out/'steps.csv').open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow('piece left right R_end lambda growth jump forcing E Tr_error'.split());w.writerows(trials)
    return bound
def verify(path,regular,predict,folder,size=PIECES,end=Q(1),offset=Q(0),sub=SUB):
    records=make(predict,folder,sub,False,size,end,offset)
    start,factor,jump=initial_error(path,regular,predict,offset)
    bounds=propagate(predict,records,start,folder,end,offset)
    result=dict(initial=start,multiplier=factor,start_jump=jump,final=bounds[-1]['E'],radius=bounds[-1]['disk'],
                segments=size,steps=sub,limit=CAP,weights=weights,delta=D,initial_radius=R0,**metadata())
    if offset:result.update(offset=str(offset),end=str(end))
    (Path(folder)/'bridge.json').write_text(json.dumps(result,default=str,indent=1),encoding='utf8')
    return bounds
if __name__=='__main__':verify(*sys.argv[1:])

