#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define N 178
#define MAXP 1400
static int s[MAXP], ext[2*MAXP], base[MAXP];
static int best[N]; static long long bestE=LLONG_MAX;
static char desc[128];

static long long evalw(int r){
  long long E=0; int *e=ext+r;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=e[i]*e[i+k]; E+=(long long)c*c; }
  return E;
}
static void tryAll(int p,const char*what){
  for(int i=0;i<2*p;i++) ext[i]=s[i%p];
  for(int r=0;r<p;r++){
    long long E=evalw(r);
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) best[i]=ext[r+i];
      printf("%s r=%d E=%lld score=%lld\n",what,r,E,15842000000LL/E); fflush(stdout);}
  }
}
static int isprime(int n){ if(n<2)return 0; for(int d=2;(long long)d*d<=n;d++) if(n%d==0) return 0; return 1; }
static int legendre(int a,int p){ if(a%p==0) return 0; long long r=1; int e=(p-1)/2, b=a%p;
  for(int t=0;t<e;t++) r=(r*b)%p; return r==1?1:-1; }
static int jacobi(int a,int n){ int r=1; a%=n; while(a){ while(!(a&1)){ a>>=1; if(((n%8)==3)||((n%8)==5)) r=-r; }
  int t=a;a=n;n=t; if((a%4==3)&&(n%4==3)) r=-r; a%=n; } return n==1?r:0; }

int main(int argc,char**argv){
  int mods[]={179,181,183,185,187,191,193,197,199,201,203,205,209,211};
  int nm=sizeof(mods)/sizeof(int);
  for(int mi=0;mi<nm;mi++){
    int p=mods[mi];
    for(int c0=0;c0<2;c0++){
      for(int i=0;i<p;i++){
        int v = isprime(p)? legendre(i,p) : jacobi(i,p);
        base[i]= v==0? (c0?-1:1) : v;
      }
      for(int q=2;q<=4;q++){
        int npat=1<<q;
        for(int pat=0;pat<npat;pat++){
          if(!(pat&1)) continue; /* remove global sign dup */
          for(int ph=0;ph<q;ph++){
            for(int i=0;i<p;i++){
              int b=(i+ph)%q;
              int m=((pat>>b)&1)?1:-1;
              s[i]=base[i]*m;
            }
            char d[96]; snprintf(d,sizeof d,"m%d c0=%d q=%d pat=%d ph=%d",p,c0,q,pat,ph);
            tryAll(p,d);
          }
        }
      }
    }
  }
  FILE*f=fopen(argv[1],"w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"BEST E=%lld\n",bestE);
  return 0;
}
