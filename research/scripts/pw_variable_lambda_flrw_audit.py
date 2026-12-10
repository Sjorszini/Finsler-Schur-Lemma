import sympy as s
q=s.symbols('q',positive=True); k,C=s.symbols('k C',real=True)
p=s.Function('p')(q); U=s.Function('U')(q); V=s.Function('V')(q); m=s.Function('m')(q)
D=p*s.diff(p,q)+2*q*p*s.diff(p,q,2)-q*s.diff(p,q)**2
ginv=s.Matrix([[s.diff(p,q)+2*q*s.diff(p,q,2),2*q**s.Rational(3,2)*s.diff(p,q,2)],[2*q**s.Rational(3,2)*s.diff(p,q,2),p-q*s.diff(p,q)+2*q*q*s.diff(p,q,2)]])/D
T=2*U-2*q*s.diff(U,q)+3*V+2*q*s.diff(V,q)
N=s.Matrix([[2*U-2*q*s.diff(U,q),2*s.sqrt(q)*s.diff(U,q)],[s.sqrt(q)*(V-2*q*s.diff(V,q)),V+2*q*s.diff(V,q)]])
R=k*(2*U-T)+2*U*T+4*q*(V-U)*s.diff(T,q)-s.trace(N*N)-2*V**2
J=4*q*(U-V)
def hess2(w):return s.Matrix([[2*w-2*q*s.diff(w,q)+4*q*q*s.diff(w,q,2),-4*q**s.Rational(3,2)*s.diff(w,q,2)],[-4*q**s.Rational(3,2)*s.diff(w,q,2),2*s.diff(w,q)+4*q*s.diff(w,q,2)]])
def cov(w):return s.Matrix([-2*q*w,2*s.sqrt(q)*w])
def jac(w,deg):
 c=cov(w);return s.Matrix.hstack(deg*c-2*q*c.diff(q),2*s.sqrt(q)*c.diff(q))
tr=lambda A:s.trace(ginv*A)
P=cov(m); Pder=jac(m,0); n=k*m+J*s.diff(m,q)+(2*U-3*V+2*q*(s.diff(U,q)-s.diff(V,q)))*m
HP=hess2(U)*P[0]+hess2(s.sqrt(q)*V)*P[1]
Htan=2*s.diff(U,q)*P[0]+2*s.sqrt(q)*s.diff(V,q)*P[1]
Pcal=tr(jac(n,1)+k*P*s.Matrix([[1,0]])-Pder*N-HP)+2*(2*n-2*m*V-Htan)/s.diff(p,q)
Hric=tr(hess2(R))+4*s.diff(R,q)/s.diff(p,q)
E=6*R-p*(Hric+2*Pcal-2*C)
up=1-p*(s.diff(p,q)+2*q*s.diff(p,q,2))/(2*D); vp=1-p*q*s.diff(p,q,2)/D
tau=s.diff(p,q,2)/s.diff(p,q)+s.diff(D,q)/(2*D)
mp=4*q*(up-vp)*s.diff(tau,q)+(4*up-3*vp+2*q*s.diff(up-vp,q))*tau
coef=s.factor(s.diff(E,s.diff(U,q,4))*s.diff(up,s.diff(p,q,2))+s.diff(E,s.diff(V,q,4))*s.diff(vp,s.diff(p,q,2))+s.diff(E,s.diff(m,q,2))*s.diff(mp,s.diff(p,q,4)))
coef=s.factor(coef.subs({U:up,V:vp}));print('p6',coef,flush=True)
assert s.simplify(coef+16*q**4*p**5*s.diff(p,q)**2/D**4)==0
base={p:q-1,U:(q+1)/2,V:1,m:0}
base_E=s.factor(E.subs(base,simultaneous=True).doit())
print('quadratic E',base_E,flush=True)
j=s.symbols('j',integer=True,positive=True); dp=q**j
lin=lambda ex,fun,df: s.factor(sum(s.diff(ex,s.diff(fun,q,i))*s.diff(df,q,i) for i in range(7) if ex.has(s.diff(fun,q,i))))
base_jets={s.diff(p,q,i):s.diff(q-1,q,i) for i in range(7)}
du=s.factor(lin(up,p,dp).xreplace(base_jets));dv=s.factor(lin(vp,p,dp).xreplace(base_jets));dtau=s.factor(lin(tau,p,dp).xreplace(base_jets));dm=s.factor(4*q*((q+1)/2-1)*s.diff(dtau,q)+(4*(q+1)/2-3+2*q*s.Rational(1,2))*dtau)
basejets={s.diff(fun,q,i):s.diff(form,q,i) for fun,form in base.items() for i in range(7)}
terms=[]
for fun,pert in [(p,dp),(U,du),(V,dv),(m,dm)]:
 for i in range(5):
  jet=s.diff(fun,q,i)
  if E.has(jet):
   aa=s.factor(s.diff(E,jet).xreplace(basejets))
   if aa!=0: terms.append(aa*s.diff(pert,q,i))
linE=s.factor(s.expand(sum(terms)*q**(2-j),power_base=True,force=True))
ind=s.factor(s.limit(linE,q,0));print('axis indicial',ind,flush=True)
b=s.symbols('b'); profile=-1+q+b*q*q
axis={p:profile,U:(1+q)/2,V:1-2*b*q,m:-5*b}
print('axis E',s.factor(s.limit(E.subs(axis,simultaneous=True).doit(),q,0)),flush=True)
assert s.factor(ind.subs(j,2))==120
assert s.expand(ind.subs(j,3)-420*(9-k))==0
Cchoice=6-3*k
cchoice=s.factor(-s.diff(base_E,q).subs(C,Cchoice)/ind.subs(j,3))
print('C choice',Cchoice,'c choice',cchoice,'k=1/2',cchoice.subs(k,s.Rational(1,2)),flush=True)
assert s.simplify(cchoice-(k-1)/(35*(9-k)))==0
assert s.expand(R.subs(base,simultaneous=True).doit()-3*k*(q-1)-2*q*(1-k))==0
