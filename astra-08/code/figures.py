"""Vector artwork generated from the archived equations and data.
Typeset axes are shared by the two editions. Captions are in the manuscript.
"""
import os,sys,csv,json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
mpl.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.family':'STIXGeneral',
 'mathtext.fontset':'stix','font.size':10.8,'axes.labelsize':11.5,
 'axes.linewidth':.70,'axes.edgecolor':'#262c33','axes.labelcolor':'#171c20',
 'xtick.major.size':3.0,'ytick.major.size':3.0,'xtick.major.width':.65,
 'ytick.major.width':.65,'xtick.labelsize':9.6,'ytick.labelsize':9.6,
 'axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,
 'legend.frameon':False,'legend.fontsize':9.1,'legend.borderpad':0,
 'legend.handletextpad':.48,'legend.handlelength':1.9,'legend.labelspacing':.24,
 'lines.linewidth':1.3,'scatter.marker':'o','legend.framealpha':1.})
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,NullLocator,FuncFormatter
from dipole import geometry,invert
pi=np.pi
blue='#164c82'
teal='#007862'
red='#b7401e'
ochre='#a26504'
black='#202629'
faint='#e3e6e8'
other='#6b468c'

def read(name):
    with (source/(name+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))

def col(rows,key):return np.array([float(r[key]) for r in rows])
def series(rows,case):return [r for r in rows if r['case']==case]

def panels(h=2.55,wspace=.35):
    fig,(a,b)=plt.subplots(1,2,figsize=(6.25,h))
    fig.subplots_adjust(left=.106,right=.972,bottom=.205,top=.955,wspace=wspace)
    for ax in [a,b]:
        ax.yaxis.grid(True,color=faint,linewidth=.5)
    return fig,a,b

def save(fig,name):
    fig.savefig(output/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,
                'Title':name,'Creator':'Astra 08 / Matplotlib'},facecolor='white',
                bbox_inches='tight',pad_inches=.035)
    plt.close(fig)

def tick(ax):
    ax.set(xlim=(0,320),xticks=[0,80,160,240,320],xlabel=r'$t/(2\pi)$')
def impulses(m):
    tr=read('resonance_traces')
    fig,a,b=panels(2.65,.44)
    for tag,lb,color,sty in [('odd',r'$w_*$',blue,'-'),('lower',r'$w_*-0.025$',red,'-.'),
                             ('upper',r'$w_*+0.025$',teal,':')]:
        r=series(tr,tag)
        y=col(r,'T')[:-1].reshape(-1,32)
        a.plot(np.arange(320)+.5,np.max(abs(y),axis=1),color=color,label=lb,ls=sty,lw=1.12)
    a.plot([0,320],[0,2*pi*320*pi*m/4],'--',color=black,lw=1.0,label=r'$\pi Mt/4$')
    a.set(ylabel=r'$\max\,|T_-|$',ylim=(-.4,61.5),yticks=[0,15,30,45,60])
    a.legend(loc='upper left',borderaxespad=.48)
    r=series(tr,'odd')[8::32]
    x=col(r,'t')
    for label,field,v,co in [('T','T',pi*m/4,blue),('E','E',-m/2,red)]:
        b.plot(x/(2*pi),col(r,field)/x,lw=.74,color=co)
        b.axhline(v,color=black,ls='--',lw=.95)
        b.text(260,v+(.004 if label=='T' else -.009),
               '$'+label+r'_-/t$',ha='center',va='baseline',color=co,fontsize=10.6)
    b.set(ylim=(-.037,.045),yticks=[-.03,-.015,0,.015,.03])
    b.yaxis.set_major_formatter(FuncFormatter(lambda val,_:'0' if val==0 else f'{val:.3f}'.replace('-','−')))
    for ax in (a,b):tick(ax)
    b.set_xlim(6,320);b.set_xticks([20,80,160,240,320])
    save(fig,'resonance')

def reception():
    r=read('reception_peaks')
    fig,a,b=panels(2.6,.34)
    for tag,lb,co,st in [('retained','0',blue,'-'),('leak-0.002','0.002',red,'-.'),
             ('leak-0.01','0.01',teal,'--'),('removed','1',other,':')]:
        t=series(r,tag)
        a.plot(col(t,'period'),col(t,'T'),st,label=r'$\eta='+lb+'$',lw=1.,color=co)
    a.legend(loc='upper left',borderaxespad=.5)
    a.set(ylim=(0,60),ylabel=r'$\max\, |T_-|$',yticks=[0,15,30,45,60])
    for tag,lb,co in [('algebraic-0.5','1/2',blue),('algebraic-1','1',red)]:
        t=series(r,tag)
        x=col(t,'period')
        b.plot(x,col(t,'T'),color=co,lw=.78,label=r'$\beta='+lb+'$')
        b.plot(x,col(t,'prediction'),color=black,ls='--',lw=1.15)
    b.set(ylim=(0,5),yticks=list(range(6)))
    b.legend(loc='upper left',borderaxespad=.6)
    for ax in (a,b):tick(ax)
    save(fig,'reception')

def dipole():
    fig,a,b=panels(2.8,.37)
    m3=float(invert(3*pi,.6,160)[0][0])
    e=np.linspace(-1,1,1601)
    for m in [m3,.11,.15,.24,.4,.65,.90]:
        xi=(1-e*e+np.hypot(1-e*e,2*m*e))/(2*m)
        z=xi*e/2
        rho=.5*np.sqrt(np.maximum(0.,(xi**2-1)*(1-e*e)))
        a.plot(z,rho,color=red if m==m3 else blue,lw=1.2 if m==m3 else .94)
    a.scatter([-.5,.5],[0,0],c=black,s=14,zorder=5,clip_on=False)
    a.set(xlabel=r'$z/d_{\rm sep}$',ylabel=r'$\rho_{\rm cyl}/d_{\rm sep}$',xlim=(-3.3,3.3),
          ylim=(0,6.35),xticks=[-3,-1.5,0,1.5,3],yticks=[0,2,4,6])
    a.set_aspect('equal',adjustable='box')
    a.text(0,5.04,r'$r=3\pi$',fontsize=10,color=red,ha='center')
    m=np.geomspace(.0125,1.,420)
    y=.6*geometry(m,160)[0]/pi
    b.loglog(m,y,color=blue,lw=1.3)
    b.set(xlim=(.0125,1.),ylim=(.155,26),xlabel=r'$m$',ylabel=r'$r(m)/\pi$')
    for tag in [1,3,5]:
        x=float(invert(pi*tag,.6,160)[0][0])
        co=red if tag==3 else teal
        b.plot([.0125,x,x],[tag,tag,.155],ls='--',color=co,lw=.7)
        b.plot([x],[tag],'o',color=co,ms=4)
    b.set_xticks([.02,.05,.1,.25,.5,1],['0.02','0.05','0.1','0.25','0.5','1'])
    b.set_yticks([.2,1,3,5,10,20],['0.2','1','3','5','10','20'])
    b.xaxis.set_minor_locator(NullLocator());b.yaxis.set_minor_locator(NullLocator())
    save(fig,'dipole')

def mesh():
    fig,a,b=panels(2.65,.48)
    rt=[i for i in read('mesh') if i['order']=='256' and int(i['N'])>=256]
    cp=read('continuum')[-1]
    lim=float(cp['scaled_mass'])
    x=col(rt,'N')
    a.loglog(x,col(rt,'mass'),'o',ms=4.9,mfc='white',mec=blue,label=r'$M_N$')
    a.plot(x,lim/x,'--',color=red,lw=1.16,label=r'$0.118390/N$')
    a.set(xlabel='$N$',ylabel=r'$M_N$',ylim=(5e-6,6.2e-4))
    a.legend(loc='upper right',borderaxespad=.6)
    b.semilogx(x,col(rt,'scaled_mass'),'-o',ms=4.3,color=blue,lw=1.)
    b.axhline(lim,ls='--',color=red,lw=1.)
    b.set(ylabel=r'$N M_N$',xlabel='$N$',ylim=(.118,.118465))
    b.set_yticks([.118,.1181,.1182,.1183,.1184],['0.1180','0.1181','0.1182','0.1183','0.1184'])
    for ax in (a,b):
        ax.set_xticks([256,1024,4096,16384],[r'$2^8$',r'$2^{10}$',r'$2^{12}$',r'$2^{14}$'])
        ax.xaxis.set_minor_locator(NullLocator());ax.set_xlim(219,19200)
    save(fig,'mesh')

def packets():
    # Dimensionless limiting equation. The leading arrival time comes from
    # (q_f)'s strictly positive margin, equivalent to two integral moments.
    from scipy.integrate import cumulative_simpson
    fig,a,b=panels(2.7,.4)
    zeta=.005
    x=np.linspace(0.,8.,8193)
    f=.4*np.sin(pi*x/8)**6
    h=sum(k*x**(2-j)*cumulative_simpson(x**j*f,x=x,initial=0.)
        for j,k in enumerate([1,-2,1]))
    from scipy.optimize import minimize_scalar
    for ell,co,sty in [(0.,red,'-.'),(.5,teal,'--'),(1.,blue,'-')]:
        y=.25*((3-x)**2+ell*h)
        A=y-zeta
        a.plot(x,A,color=co,ls=sty,label=r'$\eta='+('%g'%ell)+'$')
        if ell==0.:continue
        # Independent horizontal samples for amplification against the margin.
        from scipy.interpolate import CubicSpline
        from scipy.integrate import quad
        g=CubicSpline(x,y)
        loc=minimize_scalar(g,bounds=(2.6,3.1),method='bounded',options={'xatol':1e-13}).x
        margins=np.logspace(-5,-1.95,82)
        gain=[]
        for margin in margins:
            q=lambda z:g(z)-g(loc)+margin
            f0=-1/q(0)
            val=lambda z:.5*(3-z)/q(z)**2
            B=f0-quad(val,0.,8.,points=[loc],epsabs=1e-9,epsrel=1e-10)[0]
            gain.append(abs(B/f0))
        b.loglog(margins,gain,color=co,ls=sty,label=r'$\eta='+('%g'%ell)+'$')
        mg=g(loc)-zeta
        peak=lambda z:.5*(3-z)/(g(z)-zeta)**2
        G=1+(2.25-zeta)*quad(peak,0.,8.,points=[loc],epsrel=1e-10)[0]
        b.plot(mg,G,'o',color=co,ms=4.2)
    a.set(xlim=(2.6,3.3),ylim=(-.007,.062),xlabel=r'$y$',ylabel=r'$q(y)$')
    a.axhline(0,lw=.8,c=black)
    a.legend(loc='upper center',ncol=3,columnspacing=.62,borderaxespad=.5,fontsize=8.5,handlelength=1.45)
    b.plot([1.45e-5,1.45e-4],[5.e5,5.e5/10**1.5],':',color=black,
           label=r'$\Delta^{-3/2}$',lw=1.25)
    b.set(xlabel=r'$\Delta=\zeta_*-\zeta$',ylabel=r'$|C_{\rm b}/C_{\rm f}|$',
          xlim=(.77e-5,.014),ylim=(68,1.32e7))
    b.legend(loc='upper right',borderaxespad=.6)
    save(fig,'packet')


def budget():
    # Independent evaluation of the continuous front and back integral.
    from scipy.integrate import quad
    data=read('prepared')
    def sample(case,a):
        return [row for row in data if row['case']==case and float(row['a'])==a]
    def rate(y):
        b=np.arange(1,4)*pi/4
        return ((3-y)**2+(y**3/3+np.sum(np.array([-1.5,.6,-.1])*2*
            (b*y-np.sin(b*y))/b**3))/8)/4
    def back(z):
        return 2*np.arctanh(2*np.sqrt(z)/3)/np.sqrt(z)+quad(
            lambda y:1/(rate(y)-z),0,8,points=[2.93605521053],epsrel=5e-11)[0]
    fig,p,r=panels(h=2.6,wspace=.40)
    for a,co,lbl in [(.08,red,r'$\epsilon$'),(0.,blue,r'$\epsilon+E_{\rm p}$')]:
        rows=sample('same-probe' if a else 'same-total',.08)
        p.plot(col(rows,'h'),col(rows,'Xback'),'-o' if a else '-s',
               label=lbl,color=co,ms=4,lw=1.)
        lim=back(.005+pi**2*a*a/16)
        p.scatter([0],[lim],marker='o' if a else 's',fc='white',ec=co,s=24,zorder=3)
        print('budget limit',a,lim)
    p.set(xlim=(-.006,.106),xlabel='$h$',ylabel=r'$h t_{\rm b}$',ylim=(51,97))
    p.set_xticks([0,.025,.05,.075,.1],['0','0.025','0.05','0.075','0.1'])
    p.legend(loc='upper right',borderaxespad=.55)
    for label,co,m in [('vacuum-critical',blue,'o'),('half-critical',teal,'s'),('cost-critical',red,'^')]:
        row=series(data,label)
        x=np.sqrt(col(row,'h'))
        r.plot(x,col(row,'scaled_back')/col(row,'target'),'-'+m,color=co,lw=.9,ms=4.5,
               label={'vacuum-critical':r'$\eta=1,\ a_{\rm p}=0$',
                     'half-critical':r'$\eta=1/2,\ a_{\rm p}=0$',
                     'cost-critical':r'$\eta=1,\ a_{\rm p}=a_*$'}[label])
    r.plot([0],[1.],'o',mfc='white',mec=black,ms=5)
    r.set(xlim=(-.015,.34),xlabel=r'$\sqrt{h}$',ylabel=r'$h^{3/2} t_{\rm b}\sqrt{A_*\Xi}/(2\pi)$',
          ylim=(.949,1.004))
    r.set_xticks([0,.1,.2,.3])
    r.legend(loc='lower left',fontsize=8.4,borderaxespad=.46)
    save(fig,'budget')

if __name__=='__main__':
    source=Path(sys.argv[1])
    output=Path(sys.argv[2]) if len(sys.argv)>2 else source.parent/'fig'
    output.mkdir(parents=True,exist_ok=True)
    m=float(json.loads((source/'certificate.json').read_text())['nu_one'].split()[0].lstrip('['))
    impulses(m);reception();dipole();mesh();budget();packets()
    print('Six vector figures written.')
