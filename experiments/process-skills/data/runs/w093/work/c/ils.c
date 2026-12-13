#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1],bestx[N+1],C[N+1][N+1];
static long long u[N+1],a[N+1],g[N+1];
static int inS[N+1],curS[N+1],bestS[N+1];
static int nd[N+1];
static long long E,bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static long long energy(){
  long long e=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i]; e+=t*t;} }
  return e;
}
static void save(const char*p){FILE*f=fopen(p,"w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int maxsteps=40;
/* returns 1 if applied an improving set */
static int step(){
  for(int i=1;i<=N;i++){ long long s=0; int*Ci=C[i]; for(int j=1;j<=N;j++) s+=(long long)Ci[j]*x[j]; u[i]=s; a[i]=(long long)x[i]*s; }
  long long bestdelta=0; int bestlen=0;
  for(int st=1; st<=N; st++){
    int s=st;
    memset(inS,0,sizeof inS);
    inS[s]=1; int len=1; curS[0]=s;
    long long delta = -4*a[s] + 4*(long long)C[s][s];
    for(int i=1;i<=N;i++) g[i]=(long long)C[i][s]*x[i]*x[s];
    if(delta<bestdelta){ bestdelta=delta; bestlen=len; memcpy(bestS,curS,sizeof(int)*len); }
    for(int k=0;k<maxsteps;k++){
      int bj=0; long long binc=0;
      for(int j=1;j<=N;j++) if(!inS[j]){
        long long inc = -4*a[j] + 4*(long long)C[j][j] + 8*g[j];
        if(bj==0||inc<binc){ bj=j; binc=inc; }
      }
      if(!bj) break;
      delta+=binc; inS[bj]=1; curS[len++]=bj;
      for(int i=1;i<=N;i++) g[i]+=(long long)C[i][bj]*x[i]*x[bj];
      if(delta<bestdelta){ bestdelta=delta; bestlen=len; memcpy(bestS,curS,sizeof(int)*len); }
    }
  }
  if(bestdelta<0){ for(int i=0;i<bestlen;i++) x[bestS[i]]=-x[bestS[i]]; E+=bestdelta; E=energy(); return 1; }
  return 0;
}
int main(int argc,char**argv){
  const char*in=argv[1]; const char*out=argv[2];
  double secs=argc>3?atof(argv[3]):10.0;
  int seed=argc>4?atoi(argv[4]):1;
  rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+12345);
  FILE*f=fopen(in,"r"); char buf[4096]; int n=0;
  while(fgets(buf,sizeof buf,f)) for(char*p=buf;*p;p++) if(*p=='+'||*p=='-'){ n++; if(n<=N) x[n]= *p=='+'?1:-1; }
  fclose(f);
  for(int d=1;d<=N;d++) nd[d]=N/d;
  for(int d=1;d<=N;d++){ int ndd=nd[d];
    for(int i=d;i<=N;i+=d){ int ii=i/d;
      for(int j=d;j<=N;j+=d){ int jj=j/d; int mx= ii>jj?ii:jj; C[i][j]+= ndd+1-mx; } } }
  E=energy(); bestE=E; memcpy(bestx,x,sizeof x); save(out);
  printf("start E=%lld\n",E);
  long long iters=0; double t0=0;
  /* count time by iterations approximation */
  long long budget=(long long)(secs*300.0); /* rounds approx 300/s */
  while(iters<budget){
    iters++;
    while(step()){}
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); save(out); printf("E=%lld at round %lld\n",E,iters); }
    /* kick: random flips, strength varies */
    int k = 2 + (int)(rnd64()%8);
    for(int i=0;i<k;i++){ int p=1+(int)(rnd64()%N); x[p]=-x[p]; }
    E=energy();
    if(E>bestE*3 && urand()<0.5){ memcpy(x,bestx,sizeof x); E=bestE; }
  }
  printf("BEST %lld\n",bestE);
  return 0;
}
