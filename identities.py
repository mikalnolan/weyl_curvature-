"""Symbolic checks for the five-dimensional equations. Requires SymPy.
All assertions simplify to identities. No evaluation at selected spacetime points.
"""
import sympy as S
from itertools import product
def check(expr):
    val=S.factor(S.cancel(S.trigsimp(expr)))
    assert val==0,val

def bulk():
    v,r,t,u,p,k=S.symbols('v r theta u p k',real=True)
    coords=(v,r,t,u,p)
    m=S.Function('mu')(v)
    F=1-m/r**2+k**2*r**2
    metric=S.diag(-F,0,r**2,r**2*S.sin(t)**2,r**2*S.sin(t)**2*S.sin(u)**2)
    metric[0,1]=metric[1,0]=1
    inv=metric.inv()
    I=range(5)
    def diff(i,j,l):
        return metric[i,j].diff(coords[l])
    conn={}
    for a,b,c in product(I,repeat=3):
        conn[a,b,c]=S.factor(sum(inv[a,j]*(diff(j,b,c)+diff(j,c,b)-diff(b,c,j))/2 for j in I))
    rup={}
    for a,b,c,h in product(I,repeat=4):
        rup[a,b,c,h]=S.factor(conn[a,b,h].diff(coords[c])-conn[a,b,c].diff(coords[h])+
                               sum(conn[a,c,e]*conn[e,b,h]-conn[a,h,e]*conn[e,b,c] for e in I))
    ric=S.Matrix(5,5,lambda i,j:S.simplify(sum(rup[l,i,l,j] for l in I)))
    R=S.simplify(S.trace(inv*ric))
    check(R+20*k*k)
    dust=S.zeros(5);dust[0,0]=3*m.diff(v)/(2*r**3)
    for entry in ric-R*metric/2-6*k**2*metric-dust: check(entry)
    # Lower the first index and contract all pairs of Riemann components.
    low={}
    for a,b,c,h in product(I,repeat=4):
        elem=S.factor(sum(metric[a,e]*rup[e,b,c,h] for e in I))
        if elem!=0:low[a,b,c,h]=elem
    neighbors={a:[i for i in I if inv[a,i]!=0] for a in I}
    square=0
    for key,x in low.items():
        for pair in product(*(neighbors[i] for i in key)):
            if pair in low:
                square+=x*low[pair]*S.prod(inv[i,j] for i,j in zip(key,pair))
    K=S.factor(square)
    check(K-40*k**4-72*m**2/r**8)
    check(K-S.Rational(4,3)*S.trace((inv*ric)**2)+R**2/6-72*m**2/r**8)
    # C_vrvr from the curvature tensor, with the 5D trace subtraction.
    gv=metric
    C0101=low[0,1,0,1]-(gv[0,0]*ric[1,1]-2*gv[0,1]*ric[0,1]+gv[1,1]*ric[0,0])/3+R*(gv[0,0]*gv[1,1]-gv[0,1]**2)/12
    check(C0101+3*m/r**4)
    V,U,omega=S.symbols('V U omega',positive=True)
    B=m.diff(v)/(2*m*r)-F/r**2
    ur=(F*V**2-1-r**2*omega**2)/(2*V)
    check(V*m.diff(v)/(4*m)-ur/r-((1+r**2*omega**2)/(2*r*V)+r*V*B/2))
    check(V*(F*V-U)-U*V-(F*V**2-2*U*V))
    y=S.symbols('y',positive=True)
    f=(1-y**(-2))/y
    check(f.diff(y)-(3-y*y)/y**4)
    check(f.subs(y,S.sqrt(3))-2/(3*S.sqrt(3)))
    print('PASS: electric Weyl projection, general timelike rate, exterior criterion')
    grad=S.Matrix([m.diff(v)/(4*m),-1/r,0,0,0])
    check((grad.T*inv*grad)[0]+m.diff(v)/(2*m*r)-F/r**2)
    print('PASS: full 5D Einstein tensor, Ricci scalar, Riemann square, Weyl square, clock norm')

def junction():
    # j is kappa5^2*(rho + pressure)/2, so the test includes nonzero scalar stress.
    k,r,P,U,J,mp=S.symbols('k r P U J mp')
    W=r*(k+P); V=1/(W-U)
    m=r**2*(1+U**2+k**2*r**2-W**2)
    F=1-m/r**2+k*k*r*r
    check(F*V**2-2*U*V-1)
    loss=mp*V**2/(2*r**3)
    Pd=-J*U/r-loss
    Ud=r*((k+P)*(k+P-J)-k**2-m/r**4-loss)
    md=mp*V
    check(m.diff(r)*U+m.diff(U)*Ud+m.diff(P)*Pd-md)
    Vd=V.diff(r)*U+V.diff(U)*Ud+V.diff(P)*Pd
    check(Vd+(m/r**3+k**2*r)*V**2-V*(k+P-J))
    check((Ud+m/r**3+k**2*r+mp*V**2/(2*r**2))/W-(k+P-J))
    print('PASS: angular constraint propagation, radial and advanced-time acceleration')
def stability():
    x,d,b,lam,q=S.symbols('x d b lam q',positive=True)
    Q=lam/x**2
    f=S.Matrix([(1-Q-d)/2-x,d/x*(2*Q-b*(1-Q+d))])
    jac=f.jacobian([x,d])
    xx=1-(1+1/b)*q; dd=(1+2/b)*q-1
    def fixed(expr):
        return expr.subs(lam,q*x**2).subs({x:xx,d:dd})
    for expr in f: check(fixed(expr))
    check(fixed(jac.det()+b*d/x**2*(2-3*x)))
    check(fixed(jac.trace()-(b-1)))
    check((q*xx**2).diff(q)-xx*(3*xx-2))
    g,h,H,psi,y,D,D0=S.symbols('g h H psi y D D0',positive=True)
    E=y**2/2+g*D0*S.exp(-4*psi)/16+g*D*(1+psi)/4
    acc=-3*H*y+g*(D0*S.exp(-4*psi)-D)/4
    Ed=E.diff(psi)*y+E.diff(y)*acc+E.diff(D)*4*D*h
    check(Ed+3*H*y**2-g*D*h*(1+psi))
    X=S.symbols('X')
    potential=(1+g/2)*X+g*S.exp(-4*X)/8
    root=-S.log(1+2/g)/4
    check(potential.diff(X).subs(X,root))
    check(potential.diff(X,2).subs(X,root)-(2*g+4))
    print('PASS: fixed points, determinant, trace, parameter range, work law, lag and local curvature')
def obstruction():
    # X=sqrt(tau/tau_star) on the would-be constant-ratio orbit.
    X,t,g,Dc=S.symbols('X tau_star g D_c',positive=True)
    C,L=S.symbols('C L',real=True)
    tau=t*X**2
    def dt(expr):
        return expr.diff(X)/(2*t*X)
    psi=C+L*X
    lhs=S.simplify(4*tau**2*(dt(dt(psi))+3*dt(psi)/tau)+g*Dc)
    check(lhs-(5*L*X+g*Dc))
    rhs=X**4*S.exp(-4*psi)
    polynomial=S.cancel(X*(lhs*rhs.diff(X)/rhs-lhs.diff(X)))
    check(polynomial-((4-4*L*X)*(5*L*X+g*Dc)-5*L*X))
    check(polynomial.subs(X,0)-4*g*Dc)
    print('PASS: constant-ratio obstruction, including its nonzero constant term')
def circle():
    # Recompute the 6D Ricci tensor from the 6D metric before comparing
    # it with the base, Hessian, d'Alembertian and trace formulas.
    v,r,h,t,p,y,k=S.symbols('v r h t p y k')
    m=S.Function('mu')(v)
    B=S.Function('B')(v,r)
    F=1-m/r**2+k*k*r*r
    x=[v,r,h,t,p,y]
    g=S.diag(-F,0,r**2,r**2*S.sin(h)**2,r**2*S.sin(h)**2*S.sin(t)**2,B**2)
    g[0,1]=g[1,0]=1
    inv=g.inv()
    I=range(6)
    C={}
    for a,b,c in product(I,repeat=3):
        C[a,b,c]=S.factor(sum(inv[a,d]*(g[b,d].diff(x[c])+g[c,d].diff(x[b])-g[b,c].diff(x[d]))/2 for d in I))
    def ric(i,j):
        return S.trigsimp(sum(C[a,i,j].diff(x[a])-C[a,i,a].diff(x[j])+
                sum(C[a,a,d]*C[d,i,j]-C[a,j,d]*C[d,i,a] for d in I) for a in I))
    R=S.Matrix(6,6,ric)
    R5=-4*k*k*g[:5,:5]
    R5[0,0]+=3*m.diff(v)/(2*r**3)
    H=S.Matrix(5,5,lambda i,j:B.diff(x[i],x[j])-sum(C[a,i,j]*B.diff(x[a]) for a in range(5)))
    box=S.trace(inv[:5,:5]*H)
    check(H[2,2]-r*(B.diff(v)+F*B.diff(r)))
    for z in R[:5,:5]-R5+H/B:check(z)
    for z in R[:5,5]:check(z)
    check(R[5,5]+B*box)
    s=S.trace(inv*R)
    check(s+20*k*k+2*box/B)
    G=R-g*s/2
    check(G[5,5]/B**2-10*k*k)
    for z in G[:5,:5]-R5-10*k*k*g[:5,:5]+(H-g[:5,:5]*box)/B:check(z)
    check(S.trace(inv[:5,:5]*G[:5,:5])-30*k*k-4*box/B)
    b=r*m**(-S.Rational(1,4))
    check((b.diff(v)+F*b.diff(r))/b-F/r+m.diff(v)/(4*m))
    check(H[1,1]-B.diff(r,2))
    A=S.Function("A")(v)
    C0=S.Function("C0")(v)
    affine=A*r+C0
    polynomial=S.Poly(S.expand(r**2*(affine.diff(v)+F.subs(k,0)*affine.diff(r))),r)
    check(polynomial.nth(0)+m*A)
    check(polynomial.nth(2)-C0.diff(v)-A)
    check(polynomial.nth(3)-A.diff(v))
    print('PASS: rr affine constraint and radial polynomial coefficients')
    print('PASS: direct 6D Ricci, Einstein, trace, angular Hessian, profile derivative')

def response():
    g,p,x,t=S.symbols('g p x t', positive=True)
    c=-S.log(1+4/g)/4
    force=g*(1-S.exp(-4*x))/4
    check(force.subs(x,c)+1)
    check(force.diff(x).subs(x,c)-g-4)
    l=(1+S.I*S.sqrt(4*g+15))/2
    check(l*l-l+g+4)
    # Normalization A/R0^4 = 1, matched alpha_p Lambda0 = 4/p.
    E=S.exp(-4*x)+4/p*S.exp(4*t+p*x)
    check(S.simplify(E.diff(x).subs(x,-4*t/(4+p))))
    check(E.diff(x,2).subs({x:0,t:0})-4*(4+p))
    V=S.exp(-4*x)/4+S.exp(4*t)*(1+x)
    M=V.subs(x,-t)
    check(M-S.exp(4*t)*(S.Rational(5,4)-t))
    check(S.expand_power_exp(V-M-S.exp(4*t)/4*(S.exp(-4*(x+t))-1+4*(x+t))))
    check((V-M).diff(t)-4*S.exp(4*t)*(x+t))
    # convexity and value at zero establish the shifted inequality.
    f=S.exp(-4*x)-1+4*x
    check(f.subs(x,0)); check(f.diff(x).subs(x,0));check(f.diff(x,2)-16*S.exp(-4*x))
    print('PASS: contracting exponents, power response, minimum, shifted work and convexity')

def indefinite():
    # Algebraic Weyl tensor with only distinct indices, in a 5D orthonormal frame.
    from collections import defaultdict
    C=defaultdict(int)
    for a,b,c,d,w in [(0,1,2,3,1),(0,2,3,1,-1)]:
        for i,j,s in [(a,b,1),(b,a,-1)]:
            for l,h,t in [(c,d,1),(d,c,-1)]:
                C[i,j,l,h]=C[l,h,i,j]=s*t*w
    I=range(5)
    sign=(-1,1,1,1,1)
    sq=0
    for a,b,c,d in product(I,repeat=4):
        assert C[a,b,c,d]==C[c,d,a,b]==-C[b,a,c,d]==-C[a,b,d,c]
        assert C[a,b,c,d]+C[a,c,d,b]+C[a,d,b,c]==0
        sq+=sign[a]*sign[b]*sign[c]*sign[d]*C[a,b,c,d]**2
    for b,d in product(I,repeat=2):
        assert sum(sign[a]*C[a,b,a,d] for a in I)==0
    assert sq==-16
    print("PASS: algebraic curvature symmetries, vanishing traces and Lorentzian square -16")

if __name__=='__main__': 
    print('SymPy',S.__version__)
    bulk()
    junction()
    stability()
    obstruction()
    circle()
    response()
    indefinite()
