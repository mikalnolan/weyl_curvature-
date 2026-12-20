"""Regenerate manuscript tables from the raw results. Embedded table blocks
are replaced only when --update is passed. Default mode compares them."""
from pathlib import Path
import csv,sys,re
root=Path(__file__).resolve().parent
def read(file):
    return list(csv.DictReader((root/file).open()))
D={r['case']:r for r in read('scan.csv')}
def f(r,k,d=6):return f'{float(r[k]):.{d}f}'
def power(x):
    x=abs(float(x))
    if x==0:return '$0$'
    if x<1e-11:return '$<10^{-11}$'
    a,b=f'{x:.2e}'.split('e')
    return '$'+a+r'\times10^{'+str(int(b))+'}$'
def table(name,label,caption,cols,header,rows):
    out=[r'\begin{table}[!htbp]',r'\centering\small',r'\caption{'+caption+r'}\label{tab:'+label+'}',
         r'\begin{tabular}{@{}'+cols+'@{}}',r'\toprule',header+r'\\',r'\midrule']
    out+=[' & '.join(row)+r'\\' for row in rows]
    out += [r'\bottomrule',r'\end{tabular}',r'\end{table}']
    block='% START '+name+'\n'+'\n'.join(out)+'\n% END '+name+'\n'
    if '--generate' in sys.argv:
        (root/(name+'.tex')).write_text(block)
    else:
        file=root/'Weyl_Scalar_Dynamics.tex'
        s=file.read_text()
        if '--update' in sys.argv:
            s,n=re.subn('% START '+name+'.*?% END '+name+'\n',lambda m:block,s,flags=re.S)
            assert n==1
            file.write_text(s)
        assert block in s,name
rows=[]
for stage,r in zip(['Initial','Expanding','Turnaround','Crossing','Trapped'],read('events.csv')):
    rows.append([stage]+[f(r,k) for k in ['z','T','c','P_over_s','balance','clock']])
table('events_table','events',r'Evolution for $\bar\mu=\bar\mu_0 e^z$. The last column gives the curvature clock. Turnaround and crossing are located by root finding.', 'lrrrrrr',r'Stage & $z$ & $\vartheta$ & $c$ & $\bar P$ & $\B$ & $\T$',rows)
rows=[]
for name in ['matched','toy','eta1e-08','eta1e-06','matched_finite']:
    r=D[name]
    eta=float(r['eta'])
    rows.append([('$10^{'+str(int(f'{eta:e}'.split('e')[1]))+'}$' if eta else '$0$')]+
               [power(r[k]) if eta else '$0$' for k in ['delta_turn','delta_cross','da']]+[f(r,'min_fluid')])
table('feedback_table','feedback',r'Prescribed transfer \eqref{fluid} at fixed initial geometry for $0\le z\le0.6$. Shifts use the $\eta=0$ control. The maximum change in $a$ uses 1,201 samples. The minimum fluid density uses 4,801 samples.', 'ccccc',r'$\eta$ & $|\Delta z_{\rm turn}|$ & $|\Delta z_{\rm cross}|$ & $\max|\Delta a|$ & $\min\bPf$',rows)
rows=[]
for name in ['matched','plus01','plus05','minus05','vel1','vel10']:
    r=D[name]
    rows.append([r['x'],r['v'],f(r,'peak',7),f(r,'interior',7),f(r,'interior_fraction',7),f(D[name+'_finite'],'interior',7)])
table('sensitivity','sensitivity',r'Initial data at $g=10^4$, $n=k=0$. Columns 3--5 use a probe. The final column uses \eqref{fluid} at $\eta=10^{-5}$. Interior extrema include the crossing endpoint.', 'rrrrrr',r'$\chi_0$ & $\chi_{\vartheta,0}$ & $\max|\chi|$ & $\max_{\rm in}|\chi|$ & $\max_{\rm in}|e^\chi-1|$ & $\max_{\rm in}|\chi|_{\rm finite}$',rows)
rows=[]
for i,label in enumerate(['0','10^{-5}',r'8\times10^{-5}','10^{-4}','10^{-3}']):
    rows.append(['$'+label+'$']+[f(D[f'supply{i}_{j}'],k) for j in (0,1) for k in ('z_stop','T_stop')])
table('depletion','depletion',r'First fluid zero under \eqref{fluid} with the appropriate work term for $n=k=0$, $g=10^4$ and matched scalar data. The two pairs refer to the original and minimum-subtracted potentials. $\vartheta$ measures elapsed proper time in units of $s^{-1}$.','crrrr',r'$\eta$ & $z_{\rm dep}$ & $\vartheta_{\rm dep}$ & $\widetilde z_{\rm dep}$ & $\widetilde \vartheta_{\rm dep}$',rows)
rows=[]
for i,label in enumerate(['-1','-0.9','-2/3','0','1/3']):
    r=D[f'eos{i}_0']
    rows.append(['$'+label+'$']+[f(r,k) for k in ['turn_z','cross_z','min_fluid']]+[f(r,'peak',7),f(D[f'eos{i}_1'],'cross_z')])
table('eos','eos',r'Fluid dependence under \eqref{fluid} at $\eta=10^{-5}$, $k=0$ and $g=10^4$ through $z=0.6$. The final column uses the shifted potential. Each run starts at the same geometry and relative scalar data.', 'crrrrr',r'$w$ & $z_{\rm turn}$ & $z_{\rm cross}$ & $\min\bPf$ & $\max|\chi|$ & $\widetilde z_{\rm cross}$',rows)
print('Table checks complete.')
