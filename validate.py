"""Exercise the distribution in an extracted copy, writing logs and data locally."""
import os,sys,subprocess,csv,platform
from pathlib import Path
import numpy as np
from collections import Counter
os.chdir(Path(__file__).resolve().parent)
assert __debug__, 'Enable Python assertions.'
print(platform.python_version(),platform.platform(),flush=True)
for job in ['identities','reproduce','feedback','clock_domain','stress_tests','tables']:
    print('Running',job,flush=True)
    with open(job+'.txt','w') as log:
        subprocess.run([sys.executable,'-u',job+'.py'],check=True,stdout=log)
def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
scan=read('scan')
assert len(scan)==56
assert Counter(r['stop'] for r in scan)=={'fluid':14,'end':40,'curvature':1,'initial_fluid':1}
d={r['case']:r for r in scan}
def val(key,s):return float(d[key][s])
assert abs(val('matched','turn_z')-.379903935436)<1e-10
assert abs(val('matched','cross_z')-.497075158408)<1e-10
assert abs(val('matched','peak')-.00069543274)<1e-10
for key in ('supply0_0','supply1_0','supply2_0','supply3_0'):
    assert d[key]['stop']=='fluid'
for key in ('matched_finite','eos0_0','eos1_0','eos2_0','eos3_0','eos4_0','toy','toy_shift'):
    assert val(key,'min_fluid')>0
for key in ('max_constraint','scaled_constraint','event_difference','radau_event_difference','scalar_integral_residual','fluid_integral_residual','refine_z','refine_peak','root_change','state_difference','radau_state_difference','grid_change','peak_phase_step'):
    mx=max(abs(float(r[key])) for r in scan if r[key])
    tol={'state_difference':1e-9,'radau_state_difference':1e-9,'grid_change':4.1e-7,'peak_phase_step':.4}.get(key,1e-10)
    print(key,mx,'limit',tol)
    assert mx<tol
for r in scan:
    if r['stop']=='initial_fluid': continue
    for k in ['min_fluid','min_W','min_scalar','min_total','min_nec_fluid','min_nec_total','min_nec_scalar']:
        assert float(r[k])>=-1e-11,(r['case'],k,r[k])
for r in read('static'):
    assert .49996<float(r['rate2'])<=float(r['rate1'])<.50004
for r in read('transfer'): assert float(r['end_fd_error'])<2e-7
assert len(read('transfer'))==10 and len(read('static'))==12
assert len(read('trajectory'))==1201 and len(read('events'))==5
assert len(read('toy'))==4801 and len(read('toy_shift'))==4801
print('PASS: accepted runs, rejected initial data, event counts, energy conditions, numerical quality, transfer tests and five manuscript tables')

clock=read('clock_domain')
assert len(clock)==1204
bnd=min(clock,key=lambda r:abs(float(r['B_clock_over_s2'])))
assert abs(float(bnd['z'])-.127295682079)<1e-10
assert abs(float(bnd['F'])-.283962873037)<1e-10
print('PASS: exterior clock transition, added events and rate data')
