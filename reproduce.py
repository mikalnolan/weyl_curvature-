"""Reproduce the reference trajectories and figures. Python 3.10+.
Run python reproduce.py in a writable directory with numpy, scipy and matplotlib.
The output is written beside this script. No network access is needed.
"""
from pathlib import Path
import sys
import numpy as np
import scipy
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
G=np.array([1.,100.,1.e4])
Q0=2/3
W0=np.sqrt(Q0)
U0=np.sqrt(2*Q0-1)
d0=(W0-U0)**2
a0=4*U0*np.sqrt(d0)
mu0=Q0*a0**2
D0=Q0/a0**2
end=.60
grid=np.linspace(0,end,1201)
colors=['#A54C26','#2360A2','#007566']
ink='#142D42'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#8594a1','axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,
 'ytick.color':ink,'legend.frameon':False,'lines.linewidth':1.7,'pdf.fonttype':42,
 'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlesize':10,
 'mathtext.fontset':'stix','font.family':'Liberation Serif'})

def advanced(z,y):
    """k=0, n=0. Variables a,d,T, three pairs of psi and its proper-time velocity."""
    a,d,T=y[:3]
    q=mu0*np.exp(z)/a**2
    u=(1-q-d)/2
    b=np.sqrt(d)
    H=u/(a*b)
    D=q/a**2
    psi,p=y[3::2],y[4::2]
    accel=-3*H*p+G/4*(D0*np.exp(-4*psi)-D)
    return np.r_[u,d/a*(2*q-(1-q+d)),b,np.column_stack([p,accel]).ravel()*b]

def adv_run(tol=2.e-12,x=0.,v=0.):
    def turn(z,y): return (1-mu0*np.exp(z)/y[0]**2-y[1])/2
    def cross(z,y): return 1-mu0*np.exp(z)/y[0]**2
    res=solve_ivp(advanced,(0,end),[a0,d0,0]+[x,v]*len(G),rtol=tol,atol=tol/100,
        method='DOP853',dense_output=True,events=(turn,cross))
    assert res.success and all(len(e)==1 for e in res.t_events)
    return res

def proper_run(k,method,tol):
    """T=s*tau, z=s*(v-v0), a=s*r, U, p=P/s. This branch retains the tension."""
    def rhs(T,y):
        z,a,U,p=y[:4]
        V=1/(a*(k+p)-U)
        mu=mu0*np.exp(z)
        D=mu/a**4
        psi,vel=y[4::2],y[5::2]
        f=-3*U/a*vel+G/4*(D0*np.exp(-4*psi)-D)
        return np.r_[V,U,a*(p*p+2*k*p-D)-mu*V**2/(2*a*a),
                     -mu*V**2/(2*a**3),np.column_stack([vel,f]).ravel()]
    def turn(T,y): return y[2]
    def cross(T,y): return 1-mu0*np.exp(y[0])/y[1]**2+(k*y[1])**2
    def finish(T,y): return y[0]-end
    finish.terminal=True
    p0=np.hypot(W0/a0,k)-k
    y0=[0,a0,U0,p0]+[0,0]*len(G)
    res=solve_ivp(rhs,(0,1),y0,events=(turn,cross,finish),rtol=tol,atol=tol/100,
                  method=method,max_step=.003)
    assert res.success and all(len(e)==1 for e in res.t_events)
    z,a,U,p=res.y[:4]
    assert min(p)>0 and min(a*(k+p)-U)>0
    err=np.max(abs(U**2+1-mu0*np.exp(z)/a**2+(k*a)**2-a**2*(k+p)**2))
    times=np.array([e[0,0] for e in res.y_events[:2]])
    print(f"proper {method:6s} k/s={k:g} rtol={tol:g} turn={times[0]:.12f} "
          f"cross={times[1]:.12f} max constraint error={err:.2e}")
    return res,times,err

def quantities(sol,z):
    y=sol.sol(z)
    a,d,T=y[:3]
    mu=mu0*np.exp(z)
    q=mu/a**2
    W=(1-q+d)/(2*np.sqrt(d))
    p=W/a
    U=(1-q-d)/(2*np.sqrt(d))
    V=1/np.sqrt(d)
    clock=z/4-np.log(a/a0)
    psi=y[3::2]
    lag=psi+clock
    return np.column_stack([z,T,a,d,p,U,a/np.sqrt(mu),W**2/q,clock,
                            V/4-U/a,psi.T,lag.T])

def crossing_test():
    high=adv_run()
    events=np.array([e[0] for e in high.t_events])
    print("Event columns z,T", [(t,high.sol(t)[2]) for t in events])
    print("Interior grid peaks",np.max(abs(quantities(high,grid[grid>=events[1]])[:,-3:]),axis=0))
    low=adv_run(1.e-8)
    print('advanced turn and crossing',events,'coarser tolerance changes',
          np.array([e[0] for e in low.t_events])-events)
    for k,method,tol in [(0,'DOP853',1e-9),(0,'DOP853',2e-12),(0,'Radau',1e-10),
                         (1e-4,'DOP853',2e-12)]:
        sol,times,err=proper_run(k,method,tol)
        if k==0:
            z=sol.y[0].clip(0,end)
            ref=high.sol(z)
            diff=np.max(abs(ref[3::2]-sol.y[4::2]))
            print(f"  max abs psi difference at proper solver nodes = {diff:.3e}")
            assert np.max(abs(times-events))<1e-8 and err<1e-8 and diff<1e-7
    labels='z,T,a,d,P_over_s,U,c,balance,clock,clock_rate,psi1,psi100,psi10000,lag1,lag100,lag10000'
    sample=quantities(high,np.array([0.,.2,*events,end]))
    data=quantities(high,grid)
    np.savetxt(OUT/'trajectory.csv',data,delimiter=',',header=labels,comments='')
    np.savetxt(OUT/'events.csv',sample,delimiter=',',header=labels,comments='')
    print(labels)
    for row in sample: print(' '.join(f'{x:.9f}' for x in row))
    print("max absolute log errors on plotting grid",np.max(abs(data[:,-3:]),axis=0))
    z,T,a,d,p,U,c,bal,clock,rate=data[:,:10].T
    assert np.min(p)>0 and np.min(d)>0 and np.min(rate[1:])>0
    D=mu0*np.exp(z)/a**4
    vel=high.sol(z)[4::2]
    psi=data[:,10:13].T
    rho=.5*vel**2+G[:,None]*(D0*np.exp(-4*psi)/16+D*(1+psi)/4)
    transfer=G[:,None]*D*(1+psi)*rate
    print("max |rho_phi/rho| divided by eta",np.max(abs(rho/(6*p)),axis=1))
    print("max |source/Q| divided by eta",np.max(abs(transfer/(3*D*a/d)),axis=1))
    fig,axs=plt.subplots(2,2,figsize=(6.55,4.55),layout='constrained')
    for ax in axs.ravel():
        ax.axvspan(events[1],end,color='#E7EFF2')
        for t,ls in zip(events,[':', '--']): ax.axvline(t,color='#65727D',ls=ls,lw=1.15)
        ax.set_xlim(0,end)
        ax.set_xticks([0,.15,.3,.45,.60])
    ax=axs[0,0]
    ax.set_title('(a)  Brane and marginal radii')
    ax.plot(z,a,color=ink,label=r'$s r$')
    ax.plot(z,np.sqrt(mu0*np.exp(z)),color=colors[0],label=r'$s R_h$')
    ax.legend(loc='lower right',fontsize=9,ncol=2,handlelength=1.5,columnspacing=1)
    ax=axs[0,1]
    ax.set_title('(b)  Instantaneous force balance')
    ax.plot(z,bal,color=colors[1])
    ax.set_ylabel(r'$P^2/D$')
    ax.set_ylim(0,1.06)
    ax=axs[1,0]
    ax.set_title('(c)  Equilibrium and scalar length')
    ax.plot(z,np.exp(-clock),color=ink,ls='--',lw=2.6,label=r'$R_*/R_{*,0}$',zorder=4)
    for i,g in enumerate(G):
        ax.plot(z,np.exp(psi[i]),color=colors[i],label=fr'$g={g:g}$')
    ax.legend(fontsize=7.8,loc='lower left',handlelength=1.4,labelspacing=.23)
    ax=axs[1,1]
    ax.set_title('(d)  Absolute logarithmic lag')
    for i,g in enumerate(G):
        ax.semilogy(z[1:],abs(psi[i,1:]+clock[1:]),color=colors[i])
    ax.set_ylim(1e-6,.4)
    ax.set_ylabel(r'$|\ln(R/R_*)|$')
    for ax in axs[1,:]: ax.set_xlabel(r'$z=s(v-v_0)$')
    fig.savefig(OUT/'crossing.pdf')
    plt.close(fig)

def similarity():
    def flow(L,y):
        x,d=y
        q=(2/125)/x**2
        return np.array([(1-q-d)/2-x,d/x*(2*q-(1-q+d))])
    center=np.array([.2,.2])
    jac=np.column_stack([(flow(0,center+e)-flow(0,center-e))/2e-6
                          for e in np.eye(2)*1e-6])
    assert np.linalg.norm(flow(0,center))<1e-12
    assert np.allclose(np.sort(np.linalg.eigvals(jac)),[-np.sqrt(7),np.sqrt(7)])
    print('numerical Jacobian',jac,'eigenvalues',np.linalg.eigvals(jac))
    fig,(ax,bx)=plt.subplots(1,2,figsize=(6.55,2.62),layout='constrained')
    L=np.linspace(0,2,401)
    for sign,col in zip([1,-1],colors[:2]):
        start=center+sign*1e-5*np.array([1,2*(1-np.sqrt(7))])
        out=solve_ivp(flow,(0,2),start,t_eval=L,rtol=2e-12,atol=1e-14,method='DOP853')
        assert out.success
        ax.plot(L,1e3*(out.y[0]/center[0]-1),color=col)
    ax.set_title('(a)  Perturbed brane trajectories')
    ax.set_xlabel(r'$\ln(v/v_0)$')
    ax.set_ylabel(r'$10^3(c/c_*-1)$')
    ax.axhline(0,c=ink,lw=.7)
    ax.set_xlim(0,2)
    bx.set_title('(b)  Scalar on the exact orbit')
    L=np.linspace(0,7,1001)
    for g,col in zip([1,10,100],colors):
        def lag(L,y):
            return [y[1],-2*y[1]-1+g/2*np.expm1(-4*y[0])]
        eq=-np.log1p(2/g)/4
        out=solve_ivp(lag,(0,7),[0,0],t_eval=L,rtol=1e-11,atol=1e-13,method='DOP853')
        assert out.success and abs(out.y[0,-1]-eq)<.001
        bx.plot(L,np.exp(out.y[0]),color=col,label=fr'$g={g}$')
        bx.axhline(np.exp(eq),ls=':',lw=.8,color=col)
    bx.set_ylim(.64,1.025)
    bx.set_xlim(0,7)
    bx.legend(loc='lower right',fontsize=7.6,ncol=3,handlelength=1.2,columnspacing=.9)
    bx.set_ylabel(r'$R/R_*$')
    bx.set_xlabel(r'$\ln(\tau/\tau_0)$')
    fig.savefig(OUT/'similarity.pdf')
    plt.close(fig)

if __name__=='__main__':
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__,
          'Matplotlib',matplotlib.__version__)
    print("a0,d0,mu0,D0",a0,d0,mu0,D0)
    crossing_test()
    similarity()
