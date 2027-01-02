"""Regenerate the JHEP manuscript results in a new directory.
Python 3.12. See README.md for scope, dependencies and expected diagnostics.
"""
import argparse,os,sys,shutil,subprocess
from pathlib import Path

root=Path(__file__).resolve().parent
def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--pdf",action="store_true",help="Also compile the bilingual source with Tectonic.")
    parser.add_argument("--cached",action="store_true",help="Pass -C to Tectonic. Requires a warm cache.")
    args=parser.parse_args()
    target=args.destination.resolve()
    if target.is_relative_to(root):raise SystemExit("Use a new directory outside the input tree.")
    target.mkdir(parents=True,exist_ok=False)
    for name in ("ms","code"):
        shutil.copytree(root/name,target/name,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    for f in root.iterdir():
        if f.suffix in ('.bst','.bib','.tex','.sty','.py') or f.name=='requirements.txt':
            shutil.copyfile(f,target/f.name)
    (target/'results').mkdir()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
             NUMBA_NUM_THREADS='2',PYTHONDONTWRITEBYTECODE='1',
             NUMBA_CACHE_DIR=str(target/'.cache'/'numba'),MPLCONFIGDIR=str(target/'.cache'/'mpl'))
    for name in ('transport','spectrum','reception','dipole','mesh','continuum_zero','vacuum','consistency',
                 'packet_bounds','correction','prepared','figures'):
        print("Computing",name,flush=True)
        subprocess.run([sys.executable,'-B','-u',str(Path('code')/(name+'.py')),'results'],
                      cwd=target,check=True,env=env)
    subprocess.run([sys.executable,'-B',str(target/'check.py'),'--data-only'],cwd=target,check=True,env=env)
    for part in ('results','fig'):
        files=sorted((root/part).glob('*.*'))
        if {f.name for f in files}!={f.name for f in (target/part).glob('*.*')}:
            raise SystemExit('Missing or additional files in '+part)
        different=[p.name for p in files if p.read_bytes()!=(target/part/p.name).read_bytes()]
        print(part,len(files),'files. Byte differences (platform dependent)',different,flush=True)
    if args.pdf:
        for lang in ('EN','ZH'):
            subprocess.run(['tectonic','-X','compile','--untrusted','-k','--keep-logs']+
                           (['-C'] if args.cached else [])+['Astra-08-'+lang+'.tex'],
                           cwd=target,check=True,env=env)
    print('Rebuilt in',target)
if __name__=='__main__':run()
