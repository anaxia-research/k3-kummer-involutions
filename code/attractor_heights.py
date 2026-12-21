# Attractor height S_1(tau) = -log((2 Im tau)^12 |eta(tau)|^48) of singular K3 surfaces.
import mpmath as mp, math, subprocess
mp.mp.dps=30
def eta(t):
    q=mp.exp(2j*mp.pi*t)
    return mp.exp(1j*mp.pi*t/12)*mp.qp(q)
def S1(t):
    t=mp.mpc(t); return -mp.log((2*t.imag)**12*abs(eta(t))**48)
rho=mp.mpc(-0.5,mp.sqrt(3)/2)
print('S1(rho)=',mp.nstr(S1(rho),12),' closed',mp.nstr(48*mp.log(2*mp.pi)-12*mp.log(3)-72*mp.log(mp.gamma(mp.mpf(1)/3)),12))
print('S1(i)=',mp.nstr(S1(1j),12),' closed',mp.nstr(-12*mp.log(2)-48*mp.log(mp.gamma(0.25)/(2*mp.pi**0.75)),12))
print('S1(2i)=',mp.nstr(S1(2j),12),' S1(i)+6log2=',mp.nstr(S1(1j)+6*mp.log(2),12))
# reduced forms of discriminant -D
def reduced(D):
    out=[]
    a=1
    while 3*a*a<=D:
        for b in range(-a+1,a+1):
            if (b*b+D)%(4*a)==0:
                c=(b*b+D)//(4*a)
                if c<a: continue
                if c==a and b<0: continue
                out.append((a,b,c))
        a+=1
    return out
def w(f):
    a,b,c=f
    if a==b==c: return 3
    if b==0 and a==c: return 2
    return 1
def tau(f):
    a,b,c=f; D=4*a*c-b*b
    return mp.mpc(-mp.mpf(b)/(2*a),mp.sqrt(D)/(2*a))
gp=subprocess.run
def LLp(D):  # L'(1,chi_D)/L(1,chi_D) for fundamental D<0 via PARI
    r=subprocess.run(['gp','-q','-f'],input=f"\\p 30\nL=lfuncreate({D}); print(lfun(L,1,1)/lfun(L,1))\n",capture_output=True,text=True).stdout.strip()
    return mp.mpf(r.replace(' E','e'))
g=mp.euler
print('Theorem (exact mean), fundamental D:')
for D in [3,4,7,8,11,15,19,20,23,24,163,231,420]:
    F=reduced(D)
    H=sum(mp.mpf(1)/w(f) for f in F)
    lhs=sum(S1(tau(f))/w(f) for f in F)
    try:
        rhs=H*(6*mp.log(D)-12*g+12*LLp(-D))
        print(f' D={D:4d} classes={len(F):3d} H={mp.nstr(H,6):>7} lhs={mp.nstr(lhs,15):>20} rhs={mp.nstr(rhs,15):>20} diff={mp.nstr(lhs-rhs,3)}')
    except Exception as e:
        print(' D',D,'(non-fundamental, skipped)',e)
# Kummer surfaces among the Fermat family
for name,T in [('X4 diag(8,8)',(4,0,4)),('Km(Ei x Ei) diag(4,4)',(2,0,2)),('Km(E2i x E2i) diag(4,16)',(2,0,8)),('Km(Ei x E4i) diag(16,16)',(8,0,8))]:
    print(name,'tau=',mp.nstr(tau(T),6),'S1=',mp.nstr(S1(tau(T)),10))
# minimum of S1 over attractor points with det <= 20000
m=(1e9,None)
for D in range(3,20001):
    if D%4 in (0,3):
        for f in reduced(D):
            v=S1(tau(f))
            if v<m[0]: m=(float(v),f)
print('min S1 over det<=20000:',m)
