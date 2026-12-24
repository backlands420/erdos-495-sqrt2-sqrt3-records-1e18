// brute force: all n<=N with CD*A2*A3 < CN*n, plus strict prefix records of L(n) (long double, flags near-ties)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 A(u64 n,u64 d,u64*mo){ u64 t=d*n*n; u64 s=(u64)sqrtl((long double)t);
  while(s*s>t)s--; while((s+1)*(s+1)<=t)s++; u64 m=((2*s+1)*(2*s+1)<4*t)?s+1:s; *mo=m; return t>m*m?t-m*m:m*m-t;}
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10),CN=strtoull(argv[2],0,10),CD=strtoull(argv[3],0,10);
  long double r2=sqrtl(2.0L), r3=sqrtl(3.0L), best=1e30L;
  for(u64 n=1;n<=N;n++){ u64 m2,m3; u64 a2=A(n,2,&m2), a3=A(n,3,&m3);
    if((u128)CD*a2*a3 < (u128)CN*n) printf("H %llu %llu %llu\n",(unsigned long long)n,(unsigned long long)a2,(unsigned long long)a3);
    long double L=(long double)n*a2*a3/(((long double)n*r2+m2)*((long double)n*r3+m3));
    if(fabsl(L/best-1)<1e-12L) printf("TIE %llu\n",(unsigned long long)n);
    if(L<best){best=L; printf("R %llu %.20Lg\n",(unsigned long long)n,L);} }
  return 0; }
