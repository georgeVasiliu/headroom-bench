#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define N 178

static int Ecalc(const int8_t*a,int n){
  int e=0;
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=(int)a[i]*a[i+k]; e+=s*s; }
  return e;
}
static int bestE; static int8_t bestS[N];
static void consider(const int8_t*a,int tag){
  int e=Ecalc(a,N);
  if(e<bestE){ bestE=e; memcpy(bestS,a,N);
    printf("  new best E=%d F=%.3f tag=%d\n",e,N*N/(2.0*e),tag);
    FILE*f=fopen("alg.txt","w"); for(int i=0;i<N;i++) fputc(bestS[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  }
}
int isprime(int n){ if(n<2) return 0; for(int d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }

int main(void){
  bestE=INT_MAX;
  int8_t L[300],a[N];
  int primes[]={179,181,191,193,197,199,211,223,227,229,233,239,241,251,257};
  for(unsigned pi=0;pi<sizeof(primes)/sizeof(int);pi++){
    int p=primes[pi]; if(!isprime(p)) continue;
    char qr[300]; memset(qr,0,sizeof qr);
    for(int i=1;i<p;i++) qr[(i*i)%p]=1;
    for(int i=0;i<p;i++) L[i]= qr[i]?1:-1;
    L[0]=1;
    /* all rotations, take first N of the p-cycle */
    for(int s=0;s<p;s++){
      for(int i=0;i<N;i++) a[i]=L[(s+i)%p];
      consider(a,1000+p);
    }
    /* all rotations + single deletion (p = N+1 only meaningful) */
    if(p==N+1){
      for(int s=0;s<p;s++){
        for(int d=0;d<p;d++){
          for(int i=0;i<N;i++) a[i]=L[(s + (i<d? i : i+1))%p];
          consider(a,2000+p);
        }
      }
      /* also with L[0]=-1 variant */
      L[0]=-1;
      for(int s=0;s<p;s++) for(int d=0;d<p;d++){
        for(int i=0;i<N;i++) a[i]=L[(s + (i<d? i : i+1))%p];
        consider(a,3000+p);
      }
      L[0]=1;
    }
  }
  /* m-sequences: degree 7 (period 127) and 8 (255), several polynomials, all rotations, take N consecutive (cyclic) */
  int polys7[]={0x09,0x41,0x83,0x8f,0x91,0xa7,0xab,0xb9,0xc1,0xcb,0xd3,0xe5,0xef,0xf5,0xf9,0xfd,0x47,0x53};
  int polys8[]={0x8e,0x95,0x96,0xa6,0xaf,0xb1,0xb2,0xb4,0xb8,0xc3,0xc6,0xd4,0xd5,0xd6,0xd9,0xda};
  for(int which=0;which<2;which++){
    int m= which?8:7; int per=(1<<m)-1;
    int *pl= which?polys8:polys7; int np= which?16:18;
    int8_t seq[512];
    for(int pp=0;pp<np;pp++){
      int poly=pl[pp] | (1<<m);
      int st=1;
      for(int i=0;i<per;i++){ seq[i]= (st&1)?1:-1; int b=st&1; st>>=1; if(b) st^=poly; }
      for(int s=0;s<per;s++){
        for(int i=0;i<N;i++) a[i]=seq[(s+i)%per];
        consider(a,4000+m);
      }
    }
  }
  /* Rudin-Shapiro all shifts */
  {
    int8_t rs[400];
    for(int n=0;n<400;n++){ int x=n,c=0; while(x){ if((x&3)==3)c++; x>>=1;} rs[n]= (c&1)?-1:1; }
    for(int s=0;s<200;s++){ for(int i=0;i<N;i++) a[i]=rs[s+i]; consider(a,5000); }
  }
  printf("FINAL bestE=%d score=%ld\n",bestE,15842000000L/bestE);
  return 0;
}
