// Complete enumeration of n<=N with A2(n)*A3(n) < (CN/CD)*n.
// usage: enum N CN CD d   (d = 2 or 3: case A_d(n) <= B)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef __int128 i128; typedef uint64_t u64;

static u128 isqrt128(u128 x){ u128 r=(u128)sqrtl((long double)x);
  while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }
// nearest integer to n*sqrt(d), returns A_d(n)
static u128 Ad(u64 n,int d,u128*mo){ u128 t=(u128)d*n*n; u128 s=isqrt128(t);
  u128 m = ((2*s+1)*(2*s+1) < 4*t) ? s+1 : s; if(mo)*mo=m;
  return t>m*m ? t-m*m : m*m-t; }

int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); u64 CN=strtoull(argv[2],0,10), CD=strtoull(argv[3],0,10);
  int d=atoi(argv[4]); int e=(d==2)?3:2;          // e = other root
  // B = max integer with B^2 < c N  <=> CD*B^2 < CN*N
  u64 B=(u64)sqrtl((long double)CN*N/CD)+2; while((u128)CD*B*B >= (u128)CN*N) B--;
  double sd=sqrt((double)d), se=sqrt((double)e);
  double eps = (d==2)? 3+2*sqrt(2.0) : 2+sqrt(3.0);
  int rr = (d==2)? 6:4;
  u128 S = (e==2)? (((u128)0x6a09e667f3bcc908ULL<<64)|0xb2fb1366ea957d3eULL)
                 : (((u128)0xbb67ae8584caa73bULL<<64)|0x25742d7078b83b89ULL);
  u64 X=(u64)((2.0*B*eps+0.5)/(2*sd))+3; if(X>N) X=N;
  double c=(double)CN/CD;
  fprintf(stderr,"d=%d B=%llu X=%llu\n",d,(unsigned long long)B,(unsigned long long)X);
  u64 orbits=0,steps=0,filt=0,hits=0;
  for(u64 n0=1;n0<=X;n0++){
    u64 t=(u64)d*n0*n0; u64 s=(u64)sqrtl((long double)t); while(s*s>t)s--; while((s+1)*(s+1)<=t)s++;
    u64 m=((2*s+1)*(2*s+1)<4*t)?s+1:s; u64 a= t>m*m? t-m*m : m*m-t;
    if(a>B) continue;
    double conj=(double)a/((double)m+n0*sd);
    if(conj*eps < 0.5-1e-9) continue;              // not the bottom of its orbit (superset kept)
    orbits++;
    u64 p=n0, q=(d==2)? 2*m+3*n0 : m+2*n0;          // n of beta, n of beta*eps
    double T=c/(double)a*(argc>5?atof(argv[5]):1.0);
    for(;;){
      if(p>N) break;
      steps++;
      u128 F=(u128)p*S; u64 x=(u64)(F>>64); if(x>>63) x=-x;
      double dist=(double)x*0x1p-64;
      // need ||p sqrt e|| < c p/(a(p sqrt e + m_e)) <= c/(a(2 sqrt e - 0.5/p))
      double thr=T/(2*se-0.5/(double)p);
      if(dist < thr*(1+1e-9)+1e-18){
        filt++;
        u128 Ae=Ad(p,e,0);
        u128 a2=(d==2)?a:Ae, a3=(d==2)?Ae:a;
        if((u128)CD*a2*a3 < (u128)CN*p){ hits++;
          printf("%llu %llu %llu\n",(unsigned long long)p,(unsigned long long)a2,(unsigned long long)a3); }
      }
      if(q>N) break;
      u64 r=(u64)rr*q-p; p=q; q=r;                  // q<=1e18 so rr*q fits in u64
    }
  }
  fprintf(stderr,"d=%d orbits=%llu steps=%llu filterpass=%llu hits=%llu\n",d,(unsigned long long)orbits,
    (unsigned long long)steps,(unsigned long long)filt,(unsigned long long)hits);
  return 0;
}
