import mpmath as mp, sympy as sp
mp.mp.dps=20
# vol(R_1)=pi/18
f1=mp.quad(lambda a: mp.quad(lambda b:(1+b*b)/(4*a)-a,[-a,a]),[0,0.5])
f2=mp.quad(lambda a: 2*mp.quad(lambda b:(1+b*b)/(4*a)-a,[mp.sqrt(4*a*a-1),a]),[0.5,1/mp.sqrt(3)])
print('vol R1',f1+f2,'pi/18',mp.pi/18,'parts',f1,25/mp.mpf(144),f2,(8*mp.pi-25)/144)
# identity in the attractor lemma
z,al,be,ga,de,A,B,C=sp.symbols('z alpha beta gamma delta A B C')
# x'=(alpha Q+beta P, gamma Q+delta P): A'=Q'^2, B'=Q'.P', C'=P'^2
Ap=al**2*A+2*al*be*B+be**2*C; Bp=al*ga*A+(al*de+be*ga)*B+be*de*C; Cp=ga**2*A+2*ga*de*B+de**2*C
lhs=Cp*(al*z+be)**2-2*Bp*(al*z+be)*(ga*z+de)+Ap*(ga*z+de)**2
rhs=(al*de-be*ga)**2*(C*z**2-2*B*z+A)
print('identity',sp.simplify(sp.expand(lhs-rhs))==0)
# I_1 = int over F_1 of S_1 dmu0
def eta(t):
    q=mp.exp(2j*mp.pi*t); return mp.exp(1j*mp.pi*t/12)*mp.qp(q)
def S1(u,v):
    t=mp.mpc(u,v); return -mp.log((2*v)**12*abs(eta(t))**48)
mp.mp.dps=15
I1=2*mp.quad(lambda u: mp.quad(lambda v: S1(u,v)/v**2,[mp.sqrt(1-u*u),1]),[0,0.5])
zp2=mp.diff(mp.zeta,2); g=mp.euler
print('I1 numeric',I1,' closed',4*mp.pi*mp.log(2)-8*mp.pi*g+48*zp2/mp.pi+12*mp.log(2)+12)
print('C',8*zp2/mp.pi-2*mp.pi*(1+3*g)/9,' mean const',-4-12*g+24*zp2/mp.zeta(2),' Kummer',-4-12*g+24*zp2/mp.zeta(2)-12*mp.log(2),' -12g+24z/z',-12*g+24*zp2/mp.zeta(2))
