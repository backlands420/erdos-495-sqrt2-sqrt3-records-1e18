# exact records of L(n)=n*||n sqrt2||*||n sqrt3|| from candidate rows "n m2 A2 m3 A3" (sorted by n)
import sys
from decimal import Decimal, getcontext
getcontext().prec=80
s2=Decimal(2).sqrt(); s3=Decimal(3).sqrt()
best=None
for line in open(sys.argv[1]):
    n,m2,a2,m3,a3=map(int,line.split())
    assert abs(2*n*n-m2*m2)==a2 and abs(3*n*n-m3*m3)==a3
    L=Decimal(n)*a2*a3/((n*s2+m2)*(n*s3+m3))
    if best is None or L<best:
        best=L; print(n,m2,m3,2*n*n-m2*m2,3*n*n-m3*m3,format(L,'.30f'))
