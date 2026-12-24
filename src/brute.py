import sys,math
N=int(sys.argv[1]); c=float(sys.argv[2])
def near(n,d):
    s=d*n*n; r=math.isqrt(s); m=r+1 if 4*s>(2*r+1)**2 else r; return m,abs(s-m*m)
for n in range(1,N+1):
    m2,a2=near(n,2); m3,a3=near(n,3)
    if a2*a3<c*n: print(n,m2,a2,m3,a3)
