"""Distribution and numerical smoke checks. Standard library only.
Does not execute any bundled notebook, run external commands, or use the web.
"""
import sys,csv,json,hashlib
from pathlib import Path
base=Path(__file__).resolve().parent
def number(q):return float(q.split()[0].lstrip('['))
def data():
    root=base/'results'
    def read(tag):
        with (root/(tag+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
    def obj(tag):return json.loads((root/(tag+'.json')).read_text(encoding='utf8'))
    c=obj('certificate');p=obj('packet_certificate')
    assert c['terms']==208 and 0<number(c['tail_T'])<2.e-6
    assert abs(number(c['slope_time'])-.02787164327062798)<2.e-14
    assert len(read('spectral_comparison'))==9
    assert all(float(r['T_diff'])<float(r['T_tail_bound']) for r in read('spectral_comparison'))
    assert max(abs(float(r['dT'])) for r in read('trace_audit'))<5.e-6
    assert len(read('resonance_traces'))==4*10241
    assert max(abs(float(r['relative'])) for r in read('dipole_checks'))<1.e-9
    assert abs(float(read('continuum')[-1]['scaled_mass'])-.118389921)<2.e-7
    assert abs(float(read('mesh')[-1]['scaled_mass'])-.118388636)<2.e-7
    assert len(read('noise'))==81 and max(float(r['error_T']) for r in read('noise'))<5.e-7
    assert max(float(r['T_resid']) for r in read('reception'))<1.01
    for name,n in [('symbolic',21),('packet_identities',12)]:
        assert len(obj(name))>=n and all(obj(name).values())
    assert abs(number(p['times']['full']['G_absolute'])-296.717269533)<2.e-8
    assert abs(number(p['full']['time'])-35.12618126)<2.e-8
    zeros=obj('continuum_zero')
    assert [number(v['alpha']) for v in zeros]==[.5,1,2]
    for v,expected in zip(zeros,[.12590533485745,.023237758578196,.00957643403994]):
        assert .56<number(v['S'])<.58 and .3769<number(v['long'])<.3771
        assert abs(number(v['time_coefficient'])-expected)<1.e-13
        last=v['vertical_checks'][-1]
        assert len(v['vertical_checks'])==4 and number(last['eps'])==1.e-12
        assert abs(number(last['ratio'])-1)<2.e-6
        assert abs(number(last['T_over_E_real'])+1.570796326794897)<1.5e-12
    assert abs(number(zeros[0]['vertical_checks'][-1]['response_coefficient'])-
               number(zeros[0]['energy_coefficient']))<1.6e-7
    peaks=zeros[0]['finite_time']
    assert number(peaks['B_at_width'])<37 and number(peaks['lip_bound'])<10
    p20,p26,p32,p42=peaks['peaks']
    assert p20['n']==2**20 and number(p20['lower'])>79
    assert 20356<number(p32['lower'])<number(p32['upper'])<21010
    assert number(p42['relative'])<.00060
    rows=read('prepared')
    assert len(rows)==47 and max(float(r['wronskian']) for r in rows)<1.e-7
    repeats=[r for r in rows if r['case']=='vacuum-critical']
    assert len(repeats)==5 and abs(float(repeats[-1]['scaled_back'])-34.98465)<.0001
    assert max(abs(float(r['error'])) for r in read('preparation_energy'))<1.e-13
    print('PASS numerical regression tests, 33 symbolic checks, 12 frequency checks, 4 finite-time certificates, 81 covariance comparisons and 47 pulse trajectories')
def integrity():
    manifest=(base/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines()
    for item in manifest:
        sha,name=item.split('  ',1)
        p=(base/name).resolve()
        if not p.is_relative_to(base) or hashlib.sha256(p.read_bytes()).hexdigest()!=sha:
            raise AssertionError('Mismatch '+name)
    print('PASS',len(manifest),'distributed files by SHA-256')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Please run without -O.')
    if '--data-only' not in sys.argv:integrity()
    data()
