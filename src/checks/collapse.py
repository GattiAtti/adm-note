# Spherical collapse of a massless scalar, G=c=1, slices kept flat: ds^2=-N^2dt^2+(dR+N v dt)^2+R^2 dOmega, v=sqrt(2m/R).
# K_ij=+(1/2N)(d_t h-D_i N_j-D_j N_i): K^th_th=-v/R. Pi=n.d psi, Phi=psi_R.
from sympy import *
t,R,th,ph=symbols('t R theta phi',positive=True); X=(t,R,th,ph)
def ricci(g):
    n=len(g[:,0]); x=X[:n]; gi=simplify(g.inv()); G=[[[sum(gi[i,d]*(diff(g[d,j],x[l])+diff(g[d,l],x[j])-diff(g[j,l],x[d])) for d in range(n))/2 for l in range(n)] for j in range(n)] for i in range(n)]
    return Matrix(n,n,lambda j,l: sum(diff(G[i][j][l],x[i])-diff(G[i][j][i],x[l])+sum(G[i][i][d]*G[d][j][l]-G[i][l][d]*G[d][j][i] for d in range(n)) for i in range(n)))
def ok(m,b): print(('PASS ' if b else 'FAIL ')+m,flush=True)
v,N,P,F=[Function(f)(t,R) for f in('v','N','Pi','Phi')]
g=lambda N,v: Matrix([[-N**2+N**2*v**2,N*v,0,0],[N*v,1,0,0],[0,0,R**2,0],[0,0,0,R**2*sin(th)**2]])
Ric=ricci(g(N,v)); psi_t=N*(P+v*F)
S=zeros(4,4); d=[psi_t,F,0,0]
for a in range(4):
    for b in range(4): S[a,b]=8*pi*d[a]*d[b]
# equations used by the code, with m=R v^2/2
Np=-4*pi*R*P*F*N/v
mR=4*pi*R**2*((P**2+F**2)/2+v*P*F); mt=4*pi*R**2*N*(P+v*F)*(F+v*P)
vR=(mR-v**2/2)/(R*v); vt=mt/(R*v)
Ft=diff(psi_t,R); Pt=diff(R**2*N*(F+v*P),R)/R**2
def red(e):
    for _ in range(4):
        e=e.subs({diff(N,R,2):diff(Np,R),diff(v,R,2):diff(vR,R),diff(v,t,R):diff(vt,R),diff(v,R,t):diff(vt,R),diff(N,t,R):diff(Np,t),diff(N,R,t):diff(Np,t)}).doit()
        e=e.subs({diff(N,R):Np,diff(v,R):vR,diff(v,t):vt,diff(F,t):Ft,diff(P,t):Pt}).doit()
    return simplify(e)
for a,b,n in((0,0,'tt'),(0,1,'tR'),(1,1,'RR'),(2,2,'theta theta')): ok('Einstein equation R_%s = 8 pi psi_a psi_b follows from the code equations'%n, red(Ric[a,b]-S[a,b])==0)
ok('m_t and m_R equations are compatible', red(diff(mR,t)-diff(mt,R))==0)
h=g(N,v)[:2,:2]; r2=ricci(h); ka=-diff(N*v,R)/N
ok('2d curvature = 2(n.dk + k^2 - N_RR/N), k=K^R_R', simplify((h.inv()*r2).trace()-2*((diff(ka,t)-N*v*diff(ka,R))/N+ka**2-diff(N,R,2)/N))==0)
M=symbols('M',positive=True); u=sqrt(2*M/R); s=g(Integer(1),u)
ok('N=1, m=M constant: vacuum', simplify(ricci(s))==zeros(4,4))
f=1-2*M/R; J=eye(4); J[0,1]=-u/f     # dT = dt - v/(1-v^2) dR
ok('N=1, m=M constant is Schwarzschild: -f dT^2+dR^2/f+R^2 dOmega', simplify(J.T*diag(-f,1/f,R**2,R**2*sin(th)**2)*J-s)==zeros(4,4))
ok('Schwarzschild 2d curvature = 4M/R^3', simplify((s[:2,:2].inv()*ricci(s[:2,:2])).trace()-4*M/R**3)==0)
