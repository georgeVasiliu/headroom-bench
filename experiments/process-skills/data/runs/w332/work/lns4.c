#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
static int N=650;
static int *c; static long long C0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static long long energy(int*x){ long long E=0; for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i-1];E+=t*t;} } return E;}
static long long bestE; static int bestx[650]; static char*outf;
static void savebest(void){FILE*f=fopen(outf,"w");for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void fields(int*x,int*F){for(int i=0;i<N;i++){long long s=0;const int*ci=c+i*N;for(int j=0;j<N;j++)s+=ci[j]*(long long)x[j];F[i]=(int)s;}}
static long long tote(int*x,int*F){long long s=C0;for(int i=0;i<N;i++)s+=(long long)x[i]*F[i];return s;}
static int x[650],F[650];
static inline void doflip(int i){int xi=x[i];const int*ci=c+i*N;for(int j=0;j<N;j++)F[j]-=2*xi*ci[j];x[i]=-xi;}
static void greedy(void){int imp=1;while(imp){imp=0;for(int i=0;i<N;i++){if(-4*x[i]*F[i]<0){doflip(i);imp=1;}}}}

int main(int argc,char**argv){
  double timelimit=atof(argv[1]); int K0=atoi(argv[2]); unsigned long long seed=strtoull(argv[3],0,10);
  char*inf=argv[4]; outf=argv[5]; int pertmax=argc>6?atoi(argv[6]):20; int mode=argc>7?atoi(argv[7]):0;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=12345;
  c=malloc(sizeof(int)*(size_t)N*N); memset(c,0,sizeof(int)*(size_t)N*N);
  for(int d=1;d<=N;d++){int n=N/d;
    for(int i=d;i<=N;i+=d)for(int j=d;j<=N;j+=d){int mx=i>j?i:j;c[(i-1)*N+(j-1)]+=n-mx/d+1;}}
  for(int i=0;i<N;i++)c[i*N+i]=0;
  C0=0;for(int d=1;d<=N;d++){long long n=N/d;C0+=n*(n+1)/2;}
  FILE*fi=fopen(inf,"r"); int k=0,ch;
  while((ch=fgetc(fi))!=EOF&&k<N){if(ch=='+')x[k++]=1;else if(ch=='-')x[k++]=-1;}
  fclose(fi); if(k!=N){printf("bad init\n");return 1;}
  fields(x,F); long long E=tote(x,F);
  bestE=E; memcpy(bestx,x,sizeof(x)); savebest();
  printf("init E=%lld\n",E);fflush(stdout);
  int S[64],z[64],g[64],zb[64];
  static int cum[651]; { int *w=calloc(N+1,sizeof(int)); for(int i=1;i<=N;i++)for(int d=1;d<=i;d++) if(i%d==0) w[i]+=N/d-i/d+1; long long t=0; for(int i=1;i<=N;i++){t+=w[i];cum[i]=(int)t;} free(w);} int *cc=malloc(sizeof(int)*64*64);
  double t0=now(); long long it=0; int notimp=0; int stall=(int)(2000.0*16/K0);
  while(now()-t0<timelimit){
    int K=K0,got=0;
    int m = (mode==2)? ((rndd()<0.5)?1:0) : (mode==4? ((rndd()<0.5)?1:3) : mode);
    if(m==1){
      int d=1+(int)(rnd()%N); int n=N/d;
      if(n>=2){ int span=K; if(span>n)span=n;
        int j0=(int)(rnd()%(n-span+1));
        for(int t=0;t<span;t++) S[t]=(j0+t+1)*d-1;
        K=span; got=1; }
    }
    if(!got && mode==3){
      for(int t=0;t<K;t++){ int ok,r; do{ int q=(int)(rnd()%cum[N]); int lo=1,hi=N; while(lo<hi){int mid=(lo+hi)>>1; if(cum[mid]<q) lo=mid+1; else hi=mid;} r=lo-1; ok=1; for(int u=0;u<t;u++) if(S[u]==r){ok=0;break;} }while(!ok); S[t]=r; }
    }
    else if(!got){ for(int t=0;t<K;t++){ int ok,r; do{ r=(int)(rnd()%N); ok=1; for(int u=0;u<t;u++) if(S[u]==r){ok=0;break;} }while(!ok); S[t]=r; } }
    for(int t=0;t<K;t++) z[t]=x[S[t]];
    for(int t=0;t<K;t++) g[t]=F[S[t]];
    for(int t=0;t<K;t++)for(int u=0;u<K;u++) cc[t*K+u]=c[S[t]*N+S[u]];
    long long Erel=0,bErel=0; int found=0;
    long long total=1LL<<K;
    for(long long st=1; st<total; st++){
      int b=__builtin_ctzll(st);
      int dE=-4*z[b]*g[b];
      int zb2=z[b];
      for(int u=0;u<K;u++) if(u!=b) g[u]-=2*zb2*cc[b*K+u];
      z[b]=-zb2; Erel+=dE;
      if(Erel<bErel){ bErel=Erel; memcpy(zb,z,sizeof(int)*K); found=1; }
    }
    it++;
    if(found){
      for(int t=0;t<K;t++) if(zb[t]!=x[S[t]]) doflip(S[t]);
      E+=bErel; notimp=0;
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); printf("  it %lld E=%lld t=%.2f\n",it,bestE,now()-t0); fflush(stdout);}
    } else notimp++;
    if(notimp>stall){
      notimp=0; greedy();
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
      memcpy(x,bestx,sizeof(x)); int P=1+(int)(rndd()*pertmax);
      for(int q=0;q<P;q++){x[rnd()%N]*=-1;}
      fields(x,F); E=tote(x,F);
    }
  }
  greedy();
  if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
  printf("FINAL %s E=%lld direct=%lld iters=%lld\n",outf,bestE,energy(bestx),it);
  return 0;
}
