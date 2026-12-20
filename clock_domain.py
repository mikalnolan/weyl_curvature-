"""Domain of the temporal function along the reference brane.
All plotted coordinates are dimensionless. T in the data denotes vartheta.
"""
import csv
import numpy as np
from scipy.optimize import brentq
from reproduce import OUT,adv_run,proper_run,quantities,mu0,grid,end,plt,ink,colors

def domain(z,a):
    return a/2-(1-mu0*np.exp(z)/a**2)

def clock_test():
    A=adv_run()
    turn,cross=[events[0] for events in A.t_events]
    C=lambda z:domain(z,A.sol(z)[0])
    zero=brentq(C,0,turn,xtol=1e-14)
    assert 0<zero<turn<cross<end
    # Independently bracket the gradient switch in the proper-time integrations.
    for method,tol in [('DOP853',2e-12),('Radau',1.e-10)]:
        B,_,_=proper_run(0,method,tol)
        z,a=B.y[:2]
        mask=domain(z,a)
        i=np.flatnonzero(np.diff(np.signbit(mask)))
        assert len(i)==1
        i=i[0]
        assert z[i]<zero<z[i+1]
    z=np.unique(np.r_[grid,zero,turn,cross])
    q=quantities(A,z)
    a,d,p,U,X,rate=q[:,[2,3,4,5,8,9]].T
    F=1-mu0*np.exp(z)/a**2
    b=domain(z,a)/a**2
    v=1/np.sqrt(d)
    bound=np.where(b>=0,np.sqrt(np.maximum(0,b)),np.nan)
    err=rate-(1/(2*a*v)+a*v*b/2)
    assert max(abs(err))<2e-13 and min(rate[b>0]-bound[b>0])>-1e-12
    assert np.all(b[z<zero]<0) and np.all(b[z>zero]>0)
    print('max clock rate identity residual',max(abs(err)))
    print('name, z, vartheta, a, F, B/s^2, clock, clock rate, a/R_h(scaled)')
    for name,zz in [('start',0.),('temporal boundary',zero),('turnaround',turn),
                    ('trapping horizon',cross),('endpoint',end)]:
        i=np.searchsorted(z,zz)
        print(name,*[f'{r:.12g}' for r in (zz,q[i,1],a[i],F[i],b[i],X[i],rate[i],q[i,6])])
    ic=np.searchsorted(z,cross)
    print('interior increments',end-cross,q[-1,1]-q[ic,1],X[-1]-X[ic])
    print('fractional grid peak, g=10000',np.max(abs(np.expm1(q[:,-1]))))
    # The high-density diagnostic below uses the actual fluid-only k/s=1e-4 solution.
    B,_,_=proper_run(1e-4,'DOP853',2.e-12)
    print('min P/s and peak 2k/P at solver nodes',min(B.y[3]),2.e-4/min(B.y[3]))
    # Two positive domain roots exist at the crossing slice of this history.
    crit=2/(3*np.sqrt(3))
    zeta=np.sqrt(mu0*np.exp(cross))/2
    assert zeta<crit
    f=lambda y: (1-y**-2)/y-zeta
    lo=brentq(f,1,np.sqrt(3))
    hi=brentq(f,np.sqrt(3),10)
    print('crossing slice, zeta and two c roots',zeta,lo,hi)
    with (OUT/'clock_domain.csv').open('w',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['z','T','a','F','a_over_2','B_clock_over_s2','clock','clock_rate','lower_bound'])
        for row in zip(z,q[:,1],a,F,a/2,b,X,rate,bound):
            w.writerow([r if np.isfinite(r) else '' for r in row])
    fig,(ax,bx)=plt.subplots(1,2,figsize=(6.55,2.6),layout='constrained')
    for panel in (ax,bx):
        panel.axvspan(zero,cross,color='#f6edda')
        panel.axvspan(cross,end,color='#deebf1')
        for t,ls in [(zero,'-.'),(turn,':'),(cross,'--')]:
            panel.axvline(t,lw=.95,c='#566574',ls=ls)
        panel.set(xlim=(0,end),xticks=[0,.15,.30,.45,.6],xlabel=r'$z=s(v-v_0)$')
    ax.set_title('(a)  Exterior and trapped regions')
    ax.axhline(0,color='#667984',lw=.7)
    ax.plot(z,F,label=r'$F$',c=colors[1])
    ax.plot(z,a/2,label=r'$a/2$',c=colors[0],ls='--')
    ax.set_ylim(-.2,.4)
    ax.legend(loc='lower left',fontsize=9)
    bx.set_title('(b)  Clock rate on the brane')
    bx.plot(z,rate,label=r'$\mathrm{d}\mathcal{T}/\mathrm{d}\vartheta$',color=ink)
    bx.plot(z[z>=zero],np.sqrt(np.maximum(0,b[z>=zero])),ls='--',color=colors[2],
            label=r'$\sqrt{B_{\mathcal{T}}}/s$')
    bx.set_ylim(-.03,1.33)
    bx.legend(loc='upper left',fontsize=9)
    fig.savefig(OUT/'clock_domain.pdf')
    plt.close(fig)
if __name__=='__main__':
    clock_test()
