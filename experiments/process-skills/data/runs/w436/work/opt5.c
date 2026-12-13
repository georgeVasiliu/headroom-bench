#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define MAXN 700
#define MAXDIV 40

static int n=650;
static int M[MAXN+1];
static int ndiv[MAXN+1];
static int dv[MAXN+1][MAXDIV];
static int x[MAXN+1];
static double G[MAXN+1];
static double Akk[MAXN+1];
static double Amat[MAXN+1][MAXN+1];   /* only used for pair deltas */

static unsigned long long rngstate;
static inline unsigned long long xrand(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline double urand(void){ return (double)(xrand()>>11)*(1.0/9007199254740992.0);}
static inline int irand(int m){ return (int)(urand()*m); }

static long long energy(void){
  long long E=0;
  for(int d=1;d<=n;d++){ long long t=0; int m=M[d];
    for(int i=1;i<=m;i++){ t+=x[i*d]; E+=t*t; } }
  return E;
}
static void build(void){
  for(int k=1;k<=n;k++) G[k]=0.0;
  static int buf[MAXN+2];
  for(int d=1;d<=n;d++){
    int m=M[d]; int t=0;
    for(int i=1;i<=m;i++){ t+=x[i*d]; buf[i]=t; }
    double run=0.0;
    for(int i=m;i>=1;i--){ run+=(double)buf[i]; G[i*d]+=run; }
  }
}
static inline double tryflip(int k){ return -4.0*x[k]*G[k] + 4.0*Akk[k]; }
static inline void doflip(int k){
  int xo=x[k]; x[k]=-xo;
  double c=-2.0*(double)xo;
  int *dl=dv[k]; int nd=ndiv[k];
  for(int a=0;a<nd;a++){
    int d=dl[a]; int i0=k/d; int m=M[d];
    double base=(double)(m-i0+1)*c;
    for(int j=d;j<=n;j+=d){
      int i=j/d;
      if(i<=i0) G[j]+=base; else G[j]+=(double)(m-i+1)*c;
    }
  }
}
static int sweep(int *order){
  int improved=0;
  for(int a=0;a<n;a++){
    int k=order[a];
    if(tryflip(k)<0.0){ doflip(k); improved=1; }
  }
  return improved;
}
static void descend(void){
  static int order[MAXN+1]; for(int i=1;i<=n;i++) order[i-1]=i;
  for(;;){
    for(int i=n-1;i>0;i--){int j=irand(i+1); int t=order[i];order[i]=order[j];order[j]=t;}
    if(!sweep(order)) break;
  }
}
/* pair descent: exhaustive passes over random pair order */
static void pairdescend(int maxpass){
  static int pi[MAXN*MAXN/2+8], pj[MAXN*MAXN/2+8];
  static int built=0; static int np=0;
  if(!built){
    for(int i=1;i<=n;i++) for(int j=i+1;j<=n;j++){ pi[np]=i; pj[np]=j; np++; }
    built=1;
  }
  for(int pass=0;pass<maxpass;pass++){
    int improved=0;
    for(int t=np-1;t>0;t--){int r=irand(t+1); int a=pi[t];pi[t]=pi[r];pi[r]=a; a=pj[t];pj[t]=pj[r];pj[r]=a;}
    for(int t=0;t<np;t++){
      int i=pi[t], j=pj[t];
      double dE = -4.0*(x[i]*G[i]+x[j]*G[j]) + 4.0*(Akk[i]+Akk[j]) + 8.0*Amat[i][j]*x[i]*x[j];
      if(dE<0.0){ doflip(i); doflip(j); improved=1; }
    }
    if(!improved) break;
  }
}
/* random triple sample descent */
static void tripledescend(long samples){
  for(long s=0;s<samples;s++){
    int i=1+irand(n), j=1+irand(n), k=1+irand(n);
    if(i==j||j==k||i==k) continue;
    double dE = -4.0*(x[i]*G[i]+x[j]*G[j]+x[k]*G[k]) + 4.0*(Akk[i]+Akk[j]+Akk[k])
      + 8.0*(Amat[i][j]*x[i]*x[j] + Amat[i][k]*x[i]*x[k] + Amat[j][k]*x[j]*x[k]);
    if(dE<0.0){ doflip(i); doflip(j); doflip(k); }
  }
}

static inline int ctz_(unsigned m){ return __builtin_ctz(m); }
/* exhaustive best-improvement over a random k-subset, via Gray code */
static int lns_once(int k, int mode){
  int S[20];
  if(mode==0){
    for(int a=0;a<k;a++){
      int t, dup;
      do{ t=1+irand(n); dup=0; for(int b=0;b<a;b++) if(S[b]==t) dup=1; }while(dup);
      S[a]=t;
    }
  } else {
    int st=irand(n-k+1);
    for(int a=0;a<k;a++) S[a]=st+a+1;
  }
  double W[20][20], c[20], y[20], w[20];
  for(int a=0;a<k;a++){ for(int b=0;b<k;b++) W[a][b]=Amat[S[a]][S[b]]; }
  for(int a=0;a<k;a++){
    double g=G[S[a]];
    for(int b=0;b<k;b++) g-=W[a][b]*x[S[b]];
    c[a]=g;
  }
  for(int a=0;a<k;a++) y[a]=1.0;
  for(int a=0;a<k;a++){ double t=0; for(int b=0;b<k;b++) t+=W[a][b]*y[b]; w[a]=t; }
  double f=0; for(int a=0;a<k;a++) f+=y[a]*(w[a]+2.0*c[a]);
  double f0=f; unsigned bestmask=0; double bestf=f;
  unsigned lim=1u<<k;
  for(unsigned m=1;m<lim;m++){
    int bit=ctz_(m);
    double ya=y[bit];
    y[bit]=-ya;
    for(int b=0;b<k;b++) w[b]-=2.0*W[b][bit]*ya;
    f=0; for(int a=0;a<k;a++) f+=y[a]*(w[a]+2.0*c[a]);
    if(f<bestf-1e-9){ bestf=f; bestmask=m; }
  }
  /* recover the flip set from Gray code index bestmask */
  unsigned gm = bestmask ^ (bestmask>>1);
  if(bestmask==0 || bestf>=f0-1e-9) return 0;
  for(int a=0;a<k;a++) if(gm>>a & 1u) doflip(S[a]);
  return 1;
}
static void lns_drive(int k, long maxmoves, int mode){
  long moves=0;
  while(moves<maxmoves){ moves++; if(!lns_once(k,mode)) return; }
}

static long long bestE;
static int bestx[MAXN+1];
static char infile[256]="best.txt", outfile[256]="best.txt";
static void savebest(long long E){
  if(E>=bestE) return;
  bestE=E; memcpy(bestx,x,sizeof(x));
  FILE *f=fopen(outfile,"w");
  for(int i=1;i<=n;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void readbest(void){
  bestE=LLONG_MAX;
  FILE *f=fopen(infile,"r");
  if(!f) return;
  int i=1,c;
  while((c=fgetc(f))!=EOF){
    if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1;
    if(i>n) break;
  }
  fclose(f);
  if(i>n){ bestE=energy(); memcpy(bestx,x,sizeof(x)); }
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  n = argc>1?atoi(argv[1]):650;
  unsigned long long seed=argc>2?strtoull(argv[2],0,10):12345;
  double tlimit=argc>3?atof(argv[3]):10.0;
  double T0=argc>4?atof(argv[4]):300.0;
  double T1=argc>5?atof(argv[5]):0.5;
  double ppert=argc>6?atof(argv[6]):0.5;
  double itersMul=argc>7?atof(argv[7]):3000.0;
  int usePair=argc>8?atoi(argv[8]):1;
  if(argc>9) snprintf(infile,sizeof(infile),"%s",argv[9]);
  if(argc>10) snprintf(outfile,sizeof(outfile),"%s",argv[10]);
  for(int d=1;d<=n;d++) M[d]=n/d;
  for(int d=1;d<=n;d++)
    for(int j=d;j<=n;j+=d){
      if(ndiv[j]<MAXDIV) dv[j][ndiv[j]++]=d;
      Akk[j]+=(double)(M[d]-j/d+1);
      for(int k=d;k<=n;k+=d) Amat[j][k]+=(double)(M[d]-(j>k?j:k)/d+1);
    }
  rngstate=seed*2654435761ULL+88172645463325252ULL; if(!rngstate) rngstate=1;
  readbest();
  double tstart=now();
  int rounds=0, improved=0;
  long long iters=(long long)(itersMul*n);
  while(now()-tstart<tlimit){
    rounds++;
    if(urand()<ppert && bestE<LLONG_MAX){
      memcpy(x,bestx,sizeof(x));
      int kk=1+irand(n/8+1);
      for(int t=0;t<kk;t++) x[1+irand(n)]*=-1;
    } else {
      for(int i=1;i<=n;i++) x[i]=(urand()<0.5)?-1:1;
    }
    build();
    double T=T0, cool=pow(T1/T0,1.0/(double)iters);
    for(long long it=0; it<iters; it++){
      int k=1+irand(n);
      double dE=tryflip(k);
      if(dE<=0.0 || urand()<exp(-dE/T)) doflip(k);
      T*=cool;
    }
    descend();
    if(usePair){ pairdescend(8); descend(); }
    if(usePair>=2){ for(int q=0;q<3;q++){ tripledescend(300000); descend(); pairdescend(8); descend(); } }
    if(usePair>=3){
      for(;;){
        int ch=0;
        for(int q=0;q<40;q++) ch|=lns_once(10,(q&1));
        if(!ch) break;
        descend(); pairdescend(4); descend();
      }
    }
    long long E=energy();
    if(E<bestE){ improved++; savebest(E); }
  }
  fprintf(stderr,"rounds=%d best=%lld improved=%d\n",rounds,bestE,improved);
  printf("%lld\n",bestE);
  return 0;
}
