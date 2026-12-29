# Exact checks. Conventions: context/conventions.md, K_ab = +(1/2N) d_t h_ab (zero shift), l = 1, Lambda = -1.
from sympy import *
t,rho,ph,T,r=symbols('t rho phi T r',real=True); rp=symbols('r_p',positive=True); L=-1
def ricci(g,x):
    n=len(x); gi=g.inv()
    G=[[[sum(gi[a,d]*(diff(g[d,b],x[c])+diff(g[d,c],x[b])-diff(g[b,c],x[d])) for d in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    return Matrix(n,n,lambda b,c: sum(diff(G[a][b][c],x[a])-diff(G[a][b][a],x[c])+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(n)) for a in range(n)))
z=lambda e: simplify(trigsimp(simplify(e.rewrite(exp))))==0
ok=lambda s,b: print(('PASS ' if b else 'FAIL ')+s)
# general ADM reduction for h=diag(A(t,rho),B(t,rho)), N=N(t,rho), zero shift, against the 3d Einstein equations
A,B,N=[Function(f)(t,rho) for f in 'ABN']
h=diag(A,B); y=(rho,ph); hi=h.inv(); K=h.diff(t)/(2*N); Rab=ricci(h,y); trK=(hi*K).trace(); KK=K*hi*K
Rs=(hi*Rab).trace(); K2=(hi*K*hi*K).trace()
DDN=diag(diff(N,rho,2)-diff(A,rho)/(2*A)*diff(N,rho), diff(B,rho)/(2*A)*diff(N,rho))
g3=diag(-N**2,A,B); R3=ricci(g3,(t,rho,ph)); E=(R3-2*L*g3)
evo=K.diff(t)-(DDN-N*(Rab+trK*K-2*KK-2*L*h))
ok('evolution eq = spatial R_ab - 2 Lambda h_ab (any A,B,N)', all(simplify(evo[i,i]-N*E[i+1,i+1])==0 for i in (0,1)))
G=R3-g3*(g3.inv()*R3).trace()/2+L*g3
ok('Hamiltonian constraint = 2 G_nn (any A,B,N)', simplify(Rs+trK**2-K2-2*L-2*G[0,0]/N**2)==0)
q=sqrt(B); ok('R = -2/(sqrt A q) (q_rho/sqrt A)_rho', simplify(Rs+2/(sqrt(A)*q)*diff(diff(q,rho)/sqrt(A),rho))==0)
# initial data and the closed-form development
h0=diag(1,rp**2*cosh(rho)**2); ok('initial data: K_ab=0, R[h]=2 Lambda', z((h0.inv()*ricci(h0,y)).trace()-2*L))
g=diag(-1,cos(t)**2,rp**2*cos(t)**2*cosh(rho)**2); Rg=ricci(g,(t,rho,ph))
ok('development solves R_mn = -2 g_mn', all(z(e) for e in (Rg+2*g)))
# BTZ map, exterior: r = rp cosh(rho) cos t, tanh(rp T) = tan t/sinh rho; M = rp^2
rr=rp*cosh(rho)*cos(t); u=tan(t)/sinh(rho); dT=[diff(u,x)/(rp*(1-u**2)) for x in (t,rho,ph)]; dr=[diff(rr,x) for x in (t,rho,ph)]
f=rr**2-rp**2; pb=Matrix(3,3,lambda i,j:-f*dT[i]*dT[j]+dr[i]*dr[j]/f+(rr**2 if i==j==2 else 0))
ok('pullback of BTZ (M=rp^2, J=0) equals it', all(z(e) for e in (pb-g)))
thp=-tan(t)+tanh(rho)/cos(t); ok('theta_+ = 0 at sin t = tanh rho, there r = rp', all(simplify(simplify(e.subs(t,asin(tanh(rho)))).rewrite(exp))==0 for e in (thp,(rr/rp)**2-1)))
