# Exact check of the ADM + massless scalar system for a GENERAL 2-metric h_ij(t,x,y) and lapse N(t,x,y), zero shift.
# Conventions: context/conventions.md, K_ij=+(1/2N)d_t h_ij. Field equations R_mn = k psi_m psi_n + 2 L g_mn.
# Method: put symbols for every derivative (jets), so identities are rational in the jet variables.
from sympy import *
t,x,y,k,L=symbols('t x y k L'); X=(t,x,y)
a,b,c,s=[Function(f)(t,x,y) for f in 'abcs']
def ricci(g,X):
    n=len(X); gi=g.inv(); G=[[[sum(gi[i,d]*(diff(g[d,j],X[l])+diff(g[d,l],X[j])-diff(g[j,l],X[d])) for d in range(n))/2 for l in range(n)] for j in range(n)] for i in range(n)]
    return Matrix(n,n,lambda j,l: sum(diff(G[i][j][l],X[i])-diff(G[i][j][i],X[l])+sum(G[i][i][d]*G[d][j][l]-G[i][l][d]*G[d][j][i] for d in range(n)) for i in range(n))),G
z=lambda e: cancel(together(e.doit()))==0
def ok(m,v): print(('PASS ' if v else 'FAIL ')+m,flush=True)
N=Function('N')(t,x,y); Y=(x,y); I2=(0,1)
h=Matrix([[a,b],[b,c]]); hi=h.inv(); D=h.det(); g=Matrix([[-N**2,0,0],[0,a,b],[0,b,c]])
R3,G3=ricci(g,X); R2,G2=ricci(h,Y); R=(hi*R2).trace(); gi=g.inv()
K=h.diff(t)/(2*N); Km=hi*K; tr=Km.trace(); KK=(Km*Km).trace(); P=diff(s,t)/N; ds=Matrix([diff(s,x),diff(s,y)]); g2=(ds.T*hi*ds)[0]
DDN=Matrix(2,2,lambda i,j:diff(N,Y[i],Y[j])-sum(G2[l][i][j]*diff(N,Y[l]) for l in I2))
ok('R_ij = (R/2) h_ij in 2d',all(z(R2[i,j]-R*h[i,j]/2) for i in I2 for j in I2))
E=Matrix(3,3,lambda m,n:R3[m,n]-k*diff(s,X[m])*diff(s,X[n])-2*L*g[m,n])      # zero on solutions
evo=lambda i,j: diff(K[i,j],t)-DDN[i,j]+N*(R*h[i,j]/2+tr*K[i,j]-2*(K*hi*K)[i,j]-k*ds[i]*ds[j]-2*L*h[i,j])
ok('spatial Einstein eqs = ADM evolution of K_ij',all(z(evo(i,j)-N*E[i+1,j+1]) for i,j in((0,0),(0,1),(1,1))))
ham=R+tr**2-KK-k*(P**2+g2)-2*L; trE=E[0,0]/N**2+sum(hi[i,j]*E[i+1,j+1] for i in I2 for j in I2)
ok('Hamiltonian constraint: R+K^2-K_ij K^ij = k(Pi^2+|D psi|^2)+2L',z(ham-trE))
for i in I2:
    div=sum(diff(Km[j,i],Y[j])+sum(G2[j][j][l]*Km[l,i]-G2[l][j][i]*Km[j,l] for l in I2) for j in I2)
    ok('momentum constraint %s: D_j K^j_i - D_i K = k Pi d_i psi'%'xy'[i],z(div-diff(tr,Y[i])-k*P*ds[i]-E[0,i+1]/N))
lapN=sum(hi[i,j]*DDN[i,j] for i in I2 for j in I2)
ok('trace: dK/dt = D^2 N - N(K_ij K^ij + k Pi^2 - 2L) on solutions',z(diff(tr,t)-lapN+N*(KK+k*P**2-2*L)+E[0,0]/N))
box=sum(diff(N*hi[i,j]*ds[j],Y[i])+N*hi[i,j]*ds[j]*diff(D,Y[i])/(2*D) for i in I2 for j in I2)
b3=sum(gi[m,n]*(diff(s,X[m],X[n])-sum(G3[l][m][n]*diff(s,X[l]) for l in range(3))) for m in range(3) for n in range(3))
ok('wave equation: Pi_t = D_i(N D^i psi) - N K Pi',z(N*b3-(-diff(P,t)+box-N*tr*P)))
u,W1,W2,T=[Function(f)(x,y) for f in('u','W1','W2','T')]; tau=symbols('tau')   # conformal data h=e^{2u} delta
hc=exp(2*u)*eye(2); Rc=(hc.inv()*ricci(hc,(x,y))[0]).trace(); ok('conformal data: R = -2 e^{-2u} Lap u',z(Rc+2*exp(-2*u)*(diff(u,x,2)+diff(u,y,2))))
A=Matrix([[diff(W1,x)-diff(W2,y),diff(W2,x)+diff(W1,y)],[diff(W2,x)+diff(W1,y),diff(W2,y)-diff(W1,x)]])
Kc=A+tau*hc/2; M=hc.inv()*Kc; Gc=ricci(hc,(x,y))[1]
for i,W in enumerate((W1,W2)):
    div=sum(diff(M[j,i],(x,y)[j])+sum(Gc[j][j][l]*M[l,i]-Gc[l][j][i]*M[j,l] for l in(0,1)) for j in(0,1))
    ok('conformal data: momentum constraint = e^{-2u} Lap W_%d'%(i+1),z(div-diff(M.trace(),(x,y)[i])-exp(-2*u)*(diff(W,x,2)+diff(W,y,2))))
