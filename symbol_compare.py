"""Off-shell numerical check of the four-dimensional principal symbol.
Evaluate the reduced two-dimensional Euler operator and the covariant
tensor expressions separately at fully non-flat reflection jets. No on-shell
condition is assumed. Numbers in this check are doubles, not certificates.
"""
import sys,csv
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import equations as e
from fast import compile_array,potential
from model import a
from symbol import coefficients,coeffs,real

def test_data(n=128):
    rng=np.random.default_rng(301)
    z=lambda size=n:rng.uniform(-1,1,size)
    d={k:np.zeros(n) for k in e.names}
    for i in e.fields:
        for end in ('','t','tt','bb'):
            d[i+end]=z()
    d['s']*=.013
    d['st']=z()*.069*np.exp(d['u'])
    d['y']=.64+.59*z();d['yt']*=4.1
    d['V'],d['Vp']=potential(d['y'])
    return d
def convert(x):
    q=np.exp(-x['u'])
    u=x['ut'];s=x['st'];p=x['pt'];n=x['nt']
    v=s*q
    H=[x['stt']-u*s,x['sbb']+u*s,p*s,n*s]
    sec=np.zeros((4,4))
    for i,j,y in [(0,1,-x['utt']-x['ubb']),(0,2,-x['ptt']-p*p+u*p),
                  (1,2,-x['pbb']-u*p),(0,3,-x['ntt']-n*n+u*n),
                  (1,3,-x['nbb']-u*n),(2,3,-p*n)]:
        sec[i,j]=sec[j,i]=y*q*q
    return (real(x['s']),real(v),real(x['y']),real(q*x['yt']),[real(float(v*q*q)) for v in H],
            [list(map(real,map(float,row))) for row in sec])
def tensor(x,d):
    inp=convert(x)
    s,v,Y,w,H,sec=inp
    M=v*v
    sd,mu,dG,dY,cost=coefficients(*inp)
    A,As,B1,B2,B3,B1s,B1ss,B2s,L,I,J,JM,JMM,LM,Qs,QM,QMs,QMM,PM,PMM=coeffs(s,M,Y,w*w)
    res=np.zeros((5,5))
    h=H[0];tr=sum(H)
    g=As/2-B1s*M-2*B2*M*h-B1*tr
    trids=[1-d,3,2]
    for i,j in enumerate(trids):
        for k,r in enumerate(trids):
            term=(A-2*B1*M*int(d==0))*(int(j==r)-1)
            term+=2*B1*M*(int(j==0)+int(r==0)-2*int(j==r==0))
            res[i,k]=float(term)
        z=-2*g-2*B1*(H[d]+H[j])
        z-=M*(int(j==0)+int(d==0))*(4*B1s+8*B2*h+2*QM)
        z+=4*B2*M*((tr-H[j])*int(d==0)+(tr-H[d])*int(j==0))
        res[i,3]=res[3,i]=float(z)
    res[3,3]=float(sd[d]);res[4,4]=float(L if d==0 else I)
    res[3,4]=res[4,3]=float((2*LM if d==0 else J)*v*w)
    return res
def graph(args,d):
    expr=[e.reverse(y)[name+('tt' if d==0 else 'bb')] for y in e.rhs for name in e.fields]
    outputs=compile_array(expr,14)(args)
    n=len(args['u'])
    J=np.array([np.broadcast_to(t,(n,)) for t in outputs]).reshape(5,5,n).transpose(2,0,1)
    C=float(a)+args['s'];F=1+float(a)*args['s']+args['s']**2/2
    Z=np.zeros_like(J)
    Z[:,:3,:3]=-F[:,None,None]*(np.ones((3,3))-np.eye(3))
    Z[:,3,:3]=-C[:,None];Z[:,:3,3]=-C[:,None]
    Z[:,3,3]=Z[:,4,4]=1
    return Z@(np.eye(5)-J)
def main(dest):
    args=test_data()
    rows=[]
    for d in (0,1):
        expected=graph(args,d)
        actual=np.array([tensor({k:float(v[i]) for k,v in args.items()},d) for i in range(len(expected))])
        error=np.max(abs(expected-actual),axis=0)
        print('direction',d,'n',len(actual),'absolute errors\n',error,flush=True)
        assert np.max(error)<1e-10
        for i in range(5):
            for j in range(5):
                rows.append([d,i,j,len(actual),error[i,j]])
    with Path(dest).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp);w.writerow('direction row column jets max_err'.split());w.writerows(rows)
if __name__=='__main__':main(sys.argv[1])

