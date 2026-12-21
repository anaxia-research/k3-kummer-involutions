# Exact counts of SL2(Z)-classes of positive definite integral binary forms [a,b,c]
# (one reduced form per class) with 0 < 4ac-b^2 <= X, split by the parity class of (a,b,c).
# Kummer: a,b,c all even. No Enriques quotient: a,b,c all odd (det = 3 mod 8), plus 3 exceptional classes.
import sys, math
def count(X):
    tot=0; even=0; odd=0
    amax=int(math.isqrt(X//3))+1
    for a in range(1,amax+1):
        for b in range(-a+1,a+1):          # b=-a excluded by reduction
            cmin=a; cmax=(X+b*b)//(4*a)
            if cmax<cmin: continue
            if b<0: cmin=a+1                # a=c requires b>=0
            if cmax<cmin: continue
            n=cmax-cmin+1
            # number of c in [cmin,cmax] with c even
            ne=cmax//2-(cmin-1)//2; no=n-ne
            tot+=n
            if a%2==0 and b%2==0: even+=ne
            if a%2==1 and b%2!=0: odd+=no
    return tot,even,odd
for X in [10**3,10**4,10**5,10**6,10**7]:
    t,e,o=count(X)
    main=math.pi/18*X**1.5
    print(f"X={X:>9} classes={t:>12} pi/18 X^1.5={main:14.1f} ratio={t/main:.6f}  Kummer={e:>11} K/total={e/t:.6f}  noEnriques(odd)={o:>11} O/total={o/t:.6f}  Enriques={t-o-3:>11} E/total={(t-o-3)/t:.6f}")
