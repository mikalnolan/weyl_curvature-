"""Two formulations of a driven homogeneous system. Units s=1.
The independent variable is z in advanced() and T in proper().
All tabulated solutions stop at the FIRST admissibility limit.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from reproduce import a0,U0,W0,mu0,D0

@dataclass(frozen=True)
class Case:
    g:float=1e4
    eta:float=0.
    n:float=0.
    k:float=0.
    beta:float=0.
    x:float=0.          # initial chi
    v:float=0.          # initial chi_T
    shift:int=0
    end:float=.60
    cap:float=50.       # numerical curvature guard, K^(1/4)/s

def law(z,c):
    return mu0*np.exp(z+c.beta*z*z/2),1+c.beta*z

def matter(c,D,psi,u):
    clock=np.log(D/D0)/4
    # scaled kappa^2 rho_phi/(6s), and the work factor at fixed psi
    chi=psi+clock
    if c.shift:
        pot=c.g*D/16*(np.expm1(-4*chi)+4*chi)
        fac=chi
    else:
        pot=c.g*(D0*np.exp(-4*psi)/16+D*(1+psi)/4)
        fac=1+psi
    return c.eta/6*(u*u/2+pot),fac

def initial(c):
    W=np.hypot(W0,c.k*a0)
    b=W-U0
    u=c.v-(1/(4*b)-U0/a0)
    p=W/a0-c.k-matter(c,D0,c.x,u)[0]
    return np.array([a0,b*b,c.x,u,0.]),np.array([0.,a0,U0,p,c.x,u])

def fields(z,Y,c):
    a,d,psi,u,T=Y
    m,L=law(z,c)
    b=np.sqrt(d)
    F=1-m/a**2+(c.k*a)**2
    U=(F-d)/(2*b)
    W=(F+d)/(2*b)
    D=m/a**4
    P=W/a-c.k
    ps,fac=matter(c,D,psi,u)
    p=P-ps
    J=c.n*p+c.eta*u*u/2
    return b,U,W,D,P,p,J,fac

def flow(z,Y,c):
    a,d,psi,u,T=Y
    b,U,W,D,P,p,J,fac=fields(z,Y,c)
    return np.array([b*U,d*(2*a*(D+c.k**2)-2*b*(c.k+P-J)),
                     b*u,b*(-3*U*u/a+c.g/4*(D0*np.exp(-4*psi)-D)),b])

def proper_fields(Y,c):
    z,a,U,p,psi,u=Y
    m,L=law(z,c)
    D=m/a**4
    ps,fac=matter(c,D,psi,u)
    P=p+ps
    W=a*(c.k+P)
    J=c.n*p+c.eta*u*u/2
    return W-U,W,D,P,J,fac

def proper_rhs(T,Y,c):
    z,a,U,p,psi,u=Y
    b,W,D,P,J,fac=proper_fields(Y,c)
    V=1/b
    L=1+c.beta*z
    H=U/a
    work=c.eta*c.g*D/6*fac*(L*V/4-H)
    loss=L*D*a*V**2/2
    return [V,U,a*((c.k+P)*(c.k+P-J)-c.k**2-D-loss),
            -c.n*H*p-loss-work,u,-3*H*u+c.g/4*(D0*np.exp(-4*psi)-D)]

names=['turn','cross','fluid','branch','lapse','curvature','radius','end']
def limits(t,y,c,proper):
    if proper:
        z,a,U,p,psi,u=y
        b,W,D,P,J,fac=proper_fields(y,c)
    else:
        z=t
        a=y[0]
        b,U,W,D,P,p,J,fac=fields(z,y,c)
    F=1-D*a*a+(c.k*a)**2
    return U,F,p,W,b-1e-6,c.cap-72**.25*np.sqrt(D),a-1e-5,c.end-z

def solve(c,proper=False,method='DOP853',fine=False):
    y=initial(c)[int(proper)]
    if min(limits(0,y,c,proper)[2:])<=0: raise ValueError('inadmissible initial data')
    ev=[]
    for i in range(8):
        def event(t,y,i=i):return limits(t,y,c,proper)[i]
        event.terminal=i>=2
        event.direction=-1
        ev.append(event)
    tol=(2e-10 if method=='Radau' else 2e-11)/(20 if fine else 1)
    step=(.001 if proper else .002)/(2 if fine else 1)
    rhs=proper_rhs if proper else flow
    sol=solve_ivp(lambda t,y:rhs(t,y,c),(0,2 if proper else c.end),y,method=method,
                  rtol=tol,atol=tol/100,max_step=step,events=ev,dense_output=True)
    times={}
    for name,ts,ys in zip(names,sol.t_events,sol.y_events):
        if len(ts): times[name]=(ys[0,0],ts[0]) if proper else (ts[0],ys[0,-1])
    # In the k=eta=0 case W=a*p. Simultaneous roots can be ordered
    # differently by the event locator. Record both at this common boundary.
    if c.k==c.eta==0 and ('fluid' in times or 'branch' in times):
        times['fluid']=times['branch']=times.get('fluid',times.get('branch'))
    sol.reason=next((k for k in names[2:] if k in times),'integration_limit')
    sol.hits=times
    if not sol.success: raise RuntimeError(sol.message)
    return sol

def advanced(c,**kw):return solve(c,**kw)
def proper(c,**kw):return solve(c,proper=True,**kw)

def compare(A,B,c):
    z,a,U,p,psi,u=B.y
    b,W,D,P,J,fac=proper_fields(B.y,c)
    err=U**2+1-D*a*a+(c.k*a)**2-W**2
    rel=abs(err)/(1+U**2+D*a*a+(c.k*a)**2+W**2)
    assert B.reason==A.reason and set(A.hits)==set(B.hits),(A.hits,B.hits)
    eventdiff=max(np.max(np.abs(np.subtract(A.hits[k],B.hits[k]))) for k in A.hits)
    idx=z<=A.t[-1]
    y=A.sol(z[idx])
    _,U2,_,_,_,p2,_,_=fields(z[idx],y,c)
    diff=np.max(abs(np.vstack([y[0],U2,p2,y[2],y[3],y[4]])-np.vstack([B.y[1:],B.t])[:,idx]))
    assert max(abs(err))<1e-8 and max(rel)<1e-9 and diff<1e-6 and eventdiff<1e-8
    return dict(max_constraint=max(abs(err)),scaled_constraint=max(rel),
                state_difference=diff,event_difference=eventdiff)

if __name__=='__main__':
    for eta in (0,1e-10,1e-8,1e-6,1e-5):
        c=Case(eta=eta)
        A=advanced(c,fine=True)
        B=proper(c,fine=True)
        print(eta,A.reason,A.hits,compare(A,B,c))
