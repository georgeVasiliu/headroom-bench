#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define N 178
#define MAXP 1400
static int s[MAXP], ext[2*MAXP];
static int best[N]; static long long bestE=LLONG_MAX;
static char bestdesc[128];

static long long evalw(int r){
  long long E=0; int *e=ext+r;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=0;i+k<N;i++) c+= e[i]*e[i+k];
    E+=(long long)c*c;
  }
  return E;
}
static void build(int p){ for(int i=0;i<2*p;i++) ext[i]=s[i%p]; }
static void tryAll(int p,const char*what,int id){
  build(p);
  for(int r=0;r<p;r++){
    long long E=evalw(r);
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) best[i]=ext[r+i];
      snprintf(bestdesc,sizeof bestdesc,"%s p=%d id=%d r=%d",what,p,id,r);
      printf("%s E=%lld score=%lld\n",bestdesc,E,15842000000LL/E); fflush(stdout); }
  }
}
static int isprime(int n){ if(n<2)return 0; for(int d=2;(long long)d*d<=n;d++) if(n%d==0) return 0; return 1; }
static int legendre(int a,int p){ if(a%p==0) return 0; long long r=1; int e=(p-1)/2, b=a%p;
  for(int t=0;t<e;t++) r=(r*b)%p; return r==1?1:-1; }
static int jacobi(int a,int n){ int r=1; a%=n; while(a){ while(!(a&1)){ a>>=1; if(((n%8)==3)||((n%8)==5)) r=-r; }
  int t=a;a=n;n=t; if((a%4==3)&&(n%4==3)) r=-r; a%=n; } return n==1?r:0; }

int main(int argc,char**argv){
  int p0 = argc>1? atoi(argv[1]) : 179;
  int p1 = argc>2? atoi(argv[2]) : 600;
  /* Family A: Legendre windows, chi(0)=+1 and -1 */
  for(int p=p0;p<=p1;p++){
    if(!isprime(p)) continue;
    for(int c0=0;c0<2;c0++){
      for(int i=0;i<p;i++){ int v=legendre(i,p); s[i]= v==0? (c0?-1:1) : v; }
      tryAll(p,"LEG",c0);
    }
  }
  /* Family B: Jacobi windows n=pq */
  for(int n=p0;n<=p1;n++){
    if(isprime(n)) continue;
    int ok=1; for(int d=2;(long long)d*d<=n;d++) if(n%d==0){ if(!isprime(d)||!isprime(n/d)) ok=0; break; }
    if(!ok) continue;
    for(int c0=0;c0<2;c0++){
      for(int i=0;i<n;i++){ int v=jacobi(i,n); s[i]= v==0? (c0?-1:1): v; }
      tryAll(n,"JAC",c0);
    }
  }
  FILE*f=fopen(argv[3],"w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"BEST %s E=%lld\n",bestdesc,bestE);
  return 0;
}
