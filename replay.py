"""Recompute Astra from polynomial predictor data in new directories.
No scripts retrieve data from the network. Run this file with ordinary Python.
The full proof ignores results/ as input, then compares them to the new files.
"""
from pathlib import Path
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
import csv,hashlib,sys,os,subprocess,argparse,time,json,platform
from datetime import datetime
if not __debug__:raise RuntimeError("Please enable assertions. Do not use -O.")
root=Path(__file__).resolve().parent
pred=root/'predictors'
model2='20,.01,.90,64/81'

def fingerprint(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def hashes():
    manifest=root/'SHA256SUMS.txt'
    rows=manifest.read_text('utf8').splitlines()
    for line in rows:
        h,n=line.split('  ',1)
        path=root/n
        if path.resolve().is_relative_to(root) and path.is_file() and fingerprint(path)==h:continue
        raise ValueError('Fingerprint mismatch: '+n)
    print('SHA256 OK',len(rows),'files. Integrity check only.',flush=True)
def stats():
    import numpy,scipy,flint
    return dict(python=sys.version,system=platform.system(),numpy=numpy.__version__,scipy=scipy.__version__,flint=flint.__version__)
def check_csv(p,name,lim):
    with p.open(encoding='utf-8-sig',newline='') as fd:
        a=list(csv.DictReader(fd))
    assert a and max(abs(float(row[name])) for row in a)<lim
    return a
def data(p):return json.loads(p.read_text('utf8'))
def summarize(run):
    for key in ('fold','foldother'):
        if (run/key/'limit.json').is_file():
            r=data(run/key/'limit.json')
            print(key,'proper length',r['proper_length'],'lapse',r['tip']['N'],'Y',r['tip']['Y'])
            assert Q(r['tip']['tide'][0])>0 and Q(r['tip']['Trr'][1])<0
    for k in ['ring','ringother']:
        loc=run/k/'whole.json'
        if loc.exists():
            q=data(loc)
            assert Q(q['cost']['gap'])>0 and Q(q['normal']['J_error'])<1
            assert q['wings']==22
            print(k,'angular gap',q['cost']['gap'],'chart error',q['normal']['J_error'])
            a=data(run/k/'foliation.json')
            assert all(Q(a[i]['H'][1])<Q('-.93') for i in ['early','late'])
            b=data(run/k/'matter_energy.json')
            assert Q(b['negative'])<1 and Q(b['quotient'])>0
            print(k,'uniformly negative mean curvature, bulk matter quotient above',b['quotient'])
    diff=[];n=0
    for dest in sorted(run.rglob('*')):
        if not dest.is_file():continue
        rel=dest.relative_to(run)
        if rel.parts[0] in ('checks','logs'):continue
        if rel.suffix not in ('.csv','.json'):continue
        reference=root/'results'/rel
        if not reference.exists():continue
        n+=1
        if fingerprint(dest)!=fingerprint(reference):diff.append(rel.as_posix())
    print('Same bytes in',n-len(diff),'of',n,'compared certificate files.',flush=True)
    if diff:print('Recomputed bounds may differ on other versions. Review differing files in report.json.')
    return n,diff

def execute(mode,target,workers):
    dest=Path(target).resolve()
    if dest.exists() and any(dest.iterdir()):raise ValueError('Select a fresh output directory.')
    logs=dest/'logs';results=dest/'checks'
    for d in (dest,logs,results):d.mkdir(exist_ok=True,parents=True)
    info=stats();start=time.perf_counter();stages=[]
    def run(tag,script,*argv,model='base',quiet=False,form='short'):
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
                 PYTHONUTF8='1',ASTRA_EARLY='0',ASTRA_MODEL=model,ASTRA_FORM=form)
        path=logs/(tag+'.log')
        args=[sys.executable,'-B','-u',str(root/script),*map(str,argv)]
        then=time.perf_counter()
        if not quiet:print('starting',tag,flush=True)
        with path.open('w',encoding='utf8') as stream:
            rc=subprocess.run(args,cwd=dest,env=env,stdout=stream,stderr=stream).returncode
        if rc:
            print(path.read_text('utf8')[-1800:],flush=True)
            raise RuntimeError(f'{tag} failed, see {path}')
        dt=round(time.perf_counter()-then,2)
        stages.append((tag,dt))
        if not quiet:print('PASS',tag,dt,'s',flush=True)
    def first(k):
        run(k,'validate.py',k,pred/k,dest/k,workers)
    def trial(which):
        a,b,c,d=('other','other','foldother','ringother') if which else ('sharp','deep','fold','ring')
        model=model2 if which else 'base'
        if a!=b:first(b)
        run(a,'early_stage.py' if which else 'sharp_stage.py',pred/a,dest/a,workers,model=model)
        run(c,'fold_verify.py',pred/a,dest/a,pred/c,dest/c,model=model)
        run(c+'_tip','fold_tip.py',pred/c,dest/c,dest/b,32,model=model)
        run(c+'_extension','tip_extension.py',pred/c,dest/c,32,model=model)
        def sector(i):
            run(f'{d}_{i:02d}','sectors.py','verify',pred/a,dest/a,pred/d,dest/d,i,model=model,quiet=True)
            return i
        with ThreadPoolExecutor(workers) as pool:
            for i in pool.map(sector,range(22)):
                print(d,'sector',i+1,'/ 22',flush=True)
        run(d,'panorama.py',pred/d,dest/d,pred/c,dest/c,pred/b,dest/b,dest/d,model=model)
        run(d+'_foliation','foliation.py',pred,dest,dest/d,model=model)
        run(d+'_matter','matter_energy.py',pred,dest,dest/d,model=model)
        run(c+'_cones','radial_cones.py',pred/c,dest/c,model=model)
    if mode in ('all','base'):trial(False)
    if mode in ('all','contrast'):trial(True)
    if mode in ('all','main'):
        first('main')
        run('long','validate.py','main',pred/'main',dest/'long',workers,'long')
    if mode in ('all','others'):
        for name in ('matter','weak','wide','bend','early'):first(name)
    if mode in ('all','checks','quick'):
        run('independent','independent.py',pred,results/'independent.csv')
        run('symbol','symbol_compare.py',results/'symtest.csv')
        run('var','variation_check.py',results/'variation_check.csv')
        run('tilted','tilted.py',results/'tilted.csv')
        if mode!='quick':
            run('original','direct_action.py',pred/'deep',results/'direct.csv')
            assert len(check_csv(results/'direct.csv','max_step13',2e-9))==32
    if mode in ('all','survey'):
        run('survey','survey.py',results/'survey2.csv',workers)
        with (results/'survey2.csv').open(encoding='utf-8-sig') as fh:
            rows=list(csv.DictReader(fh))
        assert len(rows)==100 and all(row['event']!='error' for row in rows)
    n,diff=summarize(dest)
    report=dict(mode=mode,versions=info,jobs=workers,stages=sorted(stages),elapsed=round(time.perf_counter()-start,2),
                compared=n,different=diff)
    (dest/'report.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('done',mode,report['elapsed'],'s',str(dest),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',nargs='?',default='quick',choices=['integrity','quick','checks','main','base','contrast','others','survey','all'])
    p.add_argument('--jobs',type=int,default=3,help='separate processes for the expensive independent subproblems')
    p.add_argument('--out',default=str(root/('new_run_'+datetime.now().strftime('%Y%m%d_%H%M%S'))))
    p.add_argument('--skip-hash',action='store_true',help='for modified sources, omit integrity check only')
    args=p.parse_args()
    if not args.skip_hash or args.mode=='integrity':hashes()
    if args.mode!='integrity':execute(args.mode,args.out,max(args.jobs,1))
if __name__=='__main__':main()

