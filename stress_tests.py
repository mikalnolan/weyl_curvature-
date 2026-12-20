"""Controlled one-factor scans, event limits, local scales and transfer matrices."""
from feedback import Case, advanced, proper, compare, initial, law, fields, flow, matter
from reproduce import D0,a0,mu0,OUT
import csv,sys
from dataclasses import asdict
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(f,keys)
        w.writeheader()
        w.writerows(rows)

def lag(A,z,c):
    a,d,x,u,T=A.sol(z)
    m,L=law(z,c)
    b=np.sqrt(d)
    U=(1-m/a**2+(c.k*a)**2-d)/(2*b)
    return x+np.log(m/a**4/D0)/4,u+L/(4*b)-U/a

def extreme(A,c,N):
    z=np.linspace(0,A.t[-1],N)
    x,v=lag(A,z,c)
    cross=A.hits.get('cross',[np.inf])[0]
    roots=[0.,A.t[-1]]
    if cross<=A.t[-1]: roots.append(cross)
    for i in np.flatnonzero(v[1:]*v[:-1]<0):
        roots.append(brentq(lambda t:lag(A,t,c)[1],z[i],z[i+1],xtol=1e-14))
    roots=np.array(roots)
    xall=lag(A,roots,c)[0]
    p=xall[roots>=cross]
    return dict(min_lag=min(xall),max_lag=max(xall),peak=max(abs(xall)),
        frac_min=np.expm1(min(xall)),frac_max=np.expm1(max(xall)),
        interior_min=min(p) if len(p) else None,interior_max=max(p) if len(p) else None,
        interior=max(abs(p)) if len(p) else None,
        interior_fraction=max(abs(np.expm1(p))) if len(p) else None,
        grid_peak=max(abs(x)),grid_interior=max(abs(x[z>=cross])) if cross<=z[-1] else None,
        velocity_min=min(v),velocity_max=max(v),candidates=len(xall))

def diagnostics(A,c,name):
    z=np.linspace(0,A.t[-1],4801)
    Y=A.sol(z)
    a,d,psi,u,T=Y
    b,U,W,D,P,p,J,fac=fields(z,Y,c)
    mu,L=law(z,c)
    H=U/a
    m=np.sqrt(c.g*D)
    clock=np.log(D/D0)/4
    chi=psi+clock
    V=1/b
    rate=L*V/4-H
    loss=L*D*a*V**2/2
    hdot=(c.k+P)*(c.k+P-J)-c.k**2-D-loss-H*H
    Vdot=V*(c.k+P-J)-a*(D+c.k**2)*V**2
    forcing=(c.beta*V**2+L*Vdot)/4-hdot+3*H*rate
    scalar=matter(c,D,psi,u)[0]
    work=c.eta*c.g*D*fac*rate/6
    # Integral balances for p and P in z, computed independently by Simpson quadrature.
    from scipy.integrate import simpson
    fb=p[-1]-p[0]+simpson(b*(c.n*H*p+loss+work),x=z)
    sb=scalar[-1]-scalar[0]+simpson(b*(c.eta*H*u*u/2-work),x=z)
    assert max(abs(fb),abs(sb))<1e-8
    mf=m*np.exp(-2*chi)
    phase=mf*b
    dz=np.diff(A.t)
    steps=max(dz*np.maximum(np.interp(A.t[1:],z,phase),np.interp(A.t[:-1],z,phase)))
    assert steps<.5
    row=dict(initial_fluid=p[0],min_fluid=min(p),min_scalar=min(scalar),min_total=min(P),
        min_nec_fluid=min(c.n*p/3),min_nec_scalar=min(c.eta*u*u/6),min_nec_total=min(J/3),
        min_W=min(W),min_lapse=min(b),fluid_integral_residual=fb,scalar_integral_residual=sb,
        peak_phase_step=steps,peak_H_m=max(abs(H/m)),peak_rate_m=max(abs(rate/m)),
        peak_mdot_m2=max(abs(2*rate/m)),peak_forcing_m2=max(abs(forcing/m**2)),
        max_scalar_total=max(abs(scalar[P>1e-14]/P[P>1e-14])),max_work_loss=max(abs(work/loss)),
        max_clock=max(clock),max_Kquarter=max(72**.25*np.sqrt(D)))
    if name in ['toy','toy_shift']:
        sm=4e-8
        R0=(4/(6.25*D0*sm**2))**.25
        R=R0*np.exp(psi)
        scales=dict(K_quarter=72**.25*np.sqrt(D)*sm,null_Ricci=np.sqrt(3*loss)*sm,
              H=abs(H)*sm,clock_rate=abs(rate)*sm,dlogD=4*abs(rate)*sm,
              dlogR=abs(u)*sm,m_star=m*sm,m_actual=mf*sm,
              fluid_energy=(6*sm*p)**.25,scalar_energy=(6*sm*abs(scalar))**.25)
        quartic=16*(mf*sm/.05)**2
        data=dict(z=z,T=T,R_M5=R,putative_gap=1/R,scalar_fraction=scalar/P,work_loss=work/loss,
                  quartic=quartic,**scales)
        np.savetxt(OUT/(name+'.csv'),np.array(list(data.values())).T,delimiter=',',header=','.join(data),comments='')
        save(name+'_scales.csv',[dict(scale=k,min_M5=min(val),max_M5=max(val),max_gap_units=max(val*R))
                                 for k,val in scales.items()])
        print(name,'R range',min(R),max(R),'max quartic',max(quartic))
    return row

def suite():
    for tag,x,v in [('matched',0,0),('plus01',.01,0),('plus05',.05,0),('minus05',-.05,0),('vel1',0,1),('vel10',0,10)]:
        for eta in [0.,1e-5]:
            yield tag+('_finite' if eta else ''),Case(x=x,v=v,eta=eta)
    for g in [1,10,100,1000]:
        for eta in [0.,1e-5]:
            yield 'mass'+str(g)+('_finite' if eta else ''),Case(g=g,eta=eta)
    for j,n in enumerate([0,.3,1,3,4]):
        for shift in [0,1]:
            yield 'eos'+str(j)+'_'+str(shift),Case(n=n,eta=1e-5,shift=shift)
    for j,eta in enumerate([0,1e-5,8e-5,1e-4,1e-3,2e-3]):
        for shift in [0,1]:
            yield 'supply'+str(j)+'_'+str(shift),Case(eta=eta,shift=shift,end=.85)
    for k in [1e-4,.1,.5]:
        yield 'tension'+str(k),Case(k=k,eta=1e-5)
    for beta in [-1.,-.5,.5,1.]:
        yield 'law'+str(beta),Case(beta=beta,eta=1e-5)
    for eta in [1e-10,1e-8,1e-6]:
        yield 'toy' if eta==1e-10 else 'eta'+str(eta),Case(eta=eta)
    yield 'toy_shift',Case(eta=1e-10,shift=1)
    yield 'guard',Case(cap=4.6)
    yield 'short',Case(end=.25)
    yield 'displaced',Case(x=.3,v=-5.,eta=1e-5)

def sweep():
    rows=[]
    base=advanced(Case(),fine=True)
    for name,c in suite():
        r=dict(case=name,**asdict(c))
        if initial(c)[1][3]<=0:
            r.update(stop='initial_fluid',initial_fluid=initial(c)[1][3])
            rows.append(r)
            continue
        A=advanced(c,fine=True)
        B=proper(c,fine=True)
        r.update(stop=A.reason,z_stop=A.t[-1],T_stop=A.y[-1,-1],steps=len(A.t)-1)
        for ev in ['turn','cross']:
            r[ev+'_z'],r[ev+'_T']=A.hits.get(ev,(None,None))
        r.update(compare(A,B,c))
        e=extreme(A,c,1201)
        fine=extreme(A,c,4801)
        coarse=advanced(c)
        assert coarse.reason==A.reason
        r.update(fine,peak1201=e['grid_peak'],interior1201=e['grid_interior'],
                 grid_change=abs(e['grid_peak']-fine['grid_peak']),
                 root_change=abs(fine['peak']-e['peak']),refine_z=abs(A.t[-1]-coarse.t[-1]),
                 refine_peak=abs(fine['peak']-extreme(coarse,c,1201)['peak']))
        assert r['root_change']<1e-8 and r['refine_peak']<1e-8 and r['refine_z']<1e-8
        if name.startswith('eos') or name in ['matched','supply3_0','displaced','toy_shift']:
            R=proper(c,method='Radau')
            r.update({'radau_'+k:v for k,v in compare(A,R,c).items()})
        if c.end==.60 and A.reason=='end':
            z=np.linspace(0,.6,1201)
            r['da']=max(abs(A.sol(z)[0]-base.sol(z)[0]))
            for key in ['turn','cross']:
                if key in A.hits:r['delta_'+key]=A.hits[key][0]-base.hits[key][0]
        r.update(diagnostics(A,c,name))
        print(name,A.reason,'stop',A.t[-1],'peak',r['peak'],'interior',r['interior'],flush=True)
        rows.append(r)
        save('scan.csv',rows)
    save('scan.csv',rows)
    for key in ['state_difference','event_difference','scaled_constraint','max_constraint',
        'radau_state_difference','radau_event_difference','refine_peak','refine_z','root_change',
        'grid_change','peak_phase_step','fluid_integral_residual','scalar_integral_residual']:
        print(key,max(abs(r[key]) for r in rows if key in r))
    print('cases',len(rows))

def static():
    data=[]
    for g in [1,100,10000]:
        eq=-np.log1p(4/g)/4
        w=np.sqrt(g+3.75)
        for dx in [0.,1e-7,-1e-7,1e-5]:
            # Clock X in [5,9]. State (chi-chi_c,chi_X), then 2x2 variation.
            def rhs(X,Y):
                h,u=Y[:2]
                j=-np.expm1(-2*X)
                a=(1-2*j)
                acc=(2*np.exp(-2*X)-a*u+(g+4)/4*np.expm1(-4*h))/j
                M=np.array([[0,1],[-(g+4)*np.exp(-4*h)/j,-a/j]])
                return np.r_[u,acc,(M@Y[2:].reshape(2,2)).ravel()]
            S=solve_ivp(rhs,(5,9),[dx,0,1,0,0,1],method='DOP853',rtol=1e-11,atol=1e-14,
                        max_step=min(.015,.17/w),dense_output=True)
            assert S.success
            Y=S.sol(np.linspace(5,9,2401))
            P=np.array([[1.,0],[-.5/w,1/w]])
            M=P@S.y[2:,-1].reshape(2,2)@np.linalg.inv(P)
            sv=np.linalg.svd(M,compute_uv=False)
            # det Phi = exp integral(2 - 1/j) dX.
            expected=np.exp(4)*np.sqrt((1-np.exp(-10))/(1-np.exp(-18)))
            assert abs(np.linalg.det(M)/expected-1)<1e-8
            data.append(dict(g=g,dx=dx,chi_c=eq,max_offset=max(abs(Y[0])),velocity_peak=max(abs(Y[1])),
                    sigma1=sv[0],sigma2=sv[1],rate1=np.log(sv[0])/4,rate2=np.log(sv[1])/4,
                    det_error=abs(np.linalg.det(M)/expected-1),
                    **dict(zip(['m11','m12','m21','m22'],M.ravel()))))
    save('static.csv',data)
    print('Static log growth / clock unit',min(x['rate2'] for x in data),max(x['rate1'] for x in data))

def transfer():
    data=[]
    for c in [Case(g=1),Case(g=100),Case(),Case(eta=1e-5),Case(eta=1e-5,n=3)]:
        A=advanced(c,fine=True)
        # Reduced coordinates enforce the constraint before differentiation.
        # Normalize perturbations in (a,d,psi,u) by (a0,d0,1,m0/s).
        scales=np.array([a0,initial(c)[0][1],1,np.sqrt(c.g*D0)])
        def matrix(z):
            y=A.sol(z)
            pert=y[:,None]+1j*1e-24*np.eye(5,4)*scales
            return flow(z,pert,c)[:4].imag/1e-24/scales[:,None]
        def rhs(z,Y):return (matrix(z)@Y.reshape(4,4)).ravel()
        test=solve_ivp(rhs,(0,.6),np.eye(4).ravel(),method='DOP853',rtol=1e-11,atol=1e-13,
                       max_step=.001,dense_output=True)
        assert test.success
        # Verify full matrix columns against centered perturbations of the reduced state.
        cols=[]
        for e in np.eye(5)[:4]:
            vals=[]
            for sign in [-1,1]:
                y=initial(c)[0]+sign*2e-6*e*np.r_[scales,1.]
                sol=solve_ivp(lambda z,y:flow(z,y,c),(0,.6),y,method='DOP853',rtol=2e-12,
                              atol=2e-14,max_step=.001)
                b,U,W,D,P,p,J,fac=fields(sol.t,sol.y,c)
                assert sol.success and min(p)>0 and min(W)>0 and min(b)>0
                vals.append(sol.y[:4,-1]/scales)
            cols.append((vals[1]-vals[0])/4e-6)
        diff=np.max(abs(np.array(cols).T-test.y[:,-1].reshape(4,4)))
        assert diff<1e-5,diff
        for z in [A.hits['cross'][0],.6]:
            M=test.sol(z).reshape(4,4)
            if not c.eta:
                M=M[2:,2:]
                assert abs(np.linalg.det(M)-(a0/A.sol(z)[0])**3)<1e-8
            sv=np.linalg.svd(M,compute_uv=False)
            data.append(dict(g=c.g,n=c.n,eta=c.eta,z=z,dim=len(M),end_fd_error=diff,
                  **{f'sigma{i+1}':x for i,x in enumerate(sv)},
                  **{f'm{i+1}{j+1}':x for (i,j),x in np.ndenumerate(M)}))
    save('transfer.csv',data)
    print('Full constrained tangent comparison',max(r['end_fd_error'] for r in data))

if __name__=='__main__':
    sweep()
    static()
    transfer()
