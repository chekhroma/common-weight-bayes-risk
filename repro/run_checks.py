from pathlib import Path
import argparse, json, subprocess, sys
from fractions import Fraction as F
base=Path(__file__).resolve().parent
def run(*args):
    print('\n>>>',' '.join(args),flush=True)
    subprocess.run([sys.executable,'-X','utf8',*args],cwd=base,check=True)
def data(f):return json.loads((base/f).read_text(encoding="utf8"))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    options=argparse.ArgumentParser(description=__doc__)
    options.add_argument('--with-timings',action='store_true',
                        help='Repeat the optional machine-dependent transport benchmark.')
    opts=options.parse_args()
    for name in ['certificates','enumerate_masks','transport','verify','stress','enclose']:
        run(name+'.py')
    run('enclose.py','--res','512','--precision','384','--tol','1/1000000','--file','fine.json')
    run('check_continuous.py')
    run('figures.py')
    run('export_table.py')
    if opts.with_timings:
        run('scaling.py')
    assert data('certified.json')['blocks']==28464
    assert data('masks.json')['covered_patterns']==147745
    assert data('transport.json')['grid']==320
    assert data('evidence.json')['experiments']==28
    assert data('stress.json')['layouts']==1118
    assert len(data('fine.json')['results'])==8
    if opts.with_timings:
        assert len(data('scaling.json')['results'])==5
    assert all(F(x['upper'])-F(x['lower'])<F(1,10**6) for x in data('fine.json')['results'])
    assert all(F(x['pair_upper'])-F(x['pair_lower'])<F(1,10**6) for x in data('fine.json')['results'])
    check=data('fine.json')['results'][1]
    assert F(check['delta'])==1 and F(check['lower'])-F(check['pair_upper']) > F(648,10000)
    gap=F(check['lower'])-F(check['pair_upper'])
    print('Certified gain at delta=1:',float(100*gap),'percentage points')
    for artifact in ('Figure_1.pdf','Figure_2.pdf','table1_rows.tex'):
        assert (base.parent/artifact).stat().st_size>0
    for x in data('fine.json')['results']:
        assert 0<F(x['pair_lower'])<=F(x['pair_upper'])<=1
        assert 0<F(x['lower'])<=F(x['upper'])<=1
        assert (F(x['lower'])>F(x['pair_upper']))==(F(x['delta'])<=3)
    print('All checks passed.',flush=True)
