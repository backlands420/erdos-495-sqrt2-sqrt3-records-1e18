from fractions import Fraction as F
from math import isqrt
P=60; D=10**P
s2=(F(isqrt(2*D*D),D),F(isqrt(2*D*D)+1,D)); s3=(F(isqrt(3*D*D),D),F(isqrt(3*D*D)+1,D))
def nr(n,d):
    t=d*n*n; s=isqrt(t); m=s+1 if (2*s+1)**2<4*t else s; return m,abs(t-m*m)
def L(n):
    m2,a2=nr(n,2); m3,a3=nr(n,3)
    lo=F(n*a2*a3)/((n*s2[1]+m2)*(n*s3[1]+m3)); hi=F(n*a2*a3)/((n*s2[0]+m2)*(n*s3[0]+m3))
    return lo,hi,a2,a3
surv=[4628523,1104728155436,6707684845600,1746860020068409,10181446324101389,11137178718345448,11928306344169798]
cur=L(4628523)
for n in surv:
    lo,hi,a2,a3=L(n); print(n,a2,a3,"%.24f"%float(lo), "%.24e"%float(hi-lo))
    from decimal import Decimal,getcontext; getcontext().prec=30
    print("   ",Decimal(lo.numerator)/Decimal(lo.denominator), Decimal(hi.numerator)/Decimal(hi.denominator))
# records among survivors, with rigorous interval comparisons
best=L(4628523); rec=[4628523]
for n in surv[1:]:
    lo,hi,_,_=L(n)
    if hi<best[0]: rec.append(n); best=(lo,hi)
    elif lo<=best[1]: print("UNDECIDED",n)
print("records beyond 1e7 among survivors:",rec[1:])
print("L(4628523) < 0.0018489:", L(4628523)[1]<F(18489,10**7))
# part (3): A2A3 = L*(n s2+m2)(n s3+m3)/n < L*(2n s2+1/2)(2n s3+1/2)/n ; need < 0.0182 n for n>1e7
c=F(18489,10**7); n=10**7+1
# f(n)= c*(4 s2 s3 n + (s2+s3) + 1/(4n)) - 0.0182 n  is decreasing in n if 4 c s2 s3 < 0.0182
print("slope",float(4*c*s2[1]*s3[1]), 4*c*s2[1]*s3[1] < F(182,10**4))
print("f(1e7+1)<0:", c*(4*s2[1]*s3[1]*n+(s2[1]+s3[1])+F(1,4*n)) < F(182,10**4)*n)
# smallest n from which it holds
k=1
while not (c*(4*s2[1]*s3[1]*k+(s2[1]+s3[1])+F(1,4*k)) < F(182,10**4)*k): k+=1
print("inequality holds for all n >=",k)
