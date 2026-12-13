#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static short W[N+1][N+1];
static int M[N+1];
static unsigned long long rs=1234567891234567ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int x[N+1],h[N+1],bx[N+1];
static long long E,bE=1LL<<62;
static double t0;static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static long long Eof(int*xx){int t;long long e=0;for(int d=1;d<=N;d++){t=0;for(int i=d;i<=N;i+=d){t+=xx[i];e+=(long long)t*t;}}return e;}
static void computeH(){for(int k=1;k<=N;k++){int s=0;for(int j=1;j<=N;j++)s+=W[k][j]*x[j];h[k]=s;}}
static void savebest(){if(E<bE){bE=E;memcpy(bx,x,sizeof(x));
 FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
 printf("E=%lld t=%.1f\n",E,now()-t0);fflush(stdout);}}
static void lns_apply(int b,const int*S){
  static int isin[N+1]; memset(isin,0,sizeof(int)*(N+1));
  for(int i=0;i<b;i++)isin[S[i]]=1;
  int out[40],sg[40],cur[40],bc[40];
  for(int i=0;i<b;i++){int k=S[i];int s=0;short*wk=W[k];
    for(int j=1;j<=N;j++) if(!isin[j]) s+=wk[j]*x[j];
    out[i]=s;}
  long long f=0;
  for(int i=0;i<b;i++){cur[i]=x[S[i]];f+=2LL*cur[i]*out[i];}
  for(int i=0;i<b;i++)for(int j=0;j<b;j++)if(i!=j)f+=(long long)W[S[i]][S[j]]*cur[i]*cur[j];
  for(int i=0;i<b;i++){int g=out[i];for(int j=0;j<b;j++)if(j!=i)g+=W[S[i]][S[j]]*cur[j];sg[i]=g;}
  long long bf=f; memcpy(bc,cur,sizeof(cur));
  long long tot=1LL<<b;
  for(long long t=1;t<tot;t++){
    int k=__builtin_ctzll(t);
    f-=4LL*cur[k]*sg[k];
    int xk=-cur[k];cur[k]=xk;
    for(int i=0;i<b;i++) if(i!=k) sg[i]+=2*xk*W[S[i]][S[k]];
    if(f<bf){bf=f;memcpy(bc,cur,sizeof(cur));}
  }
  for(int i=0;i<b;i++) if(bc[i]!=x[S[i]]){int k=S[i],xk=bc[i];
    x[k]=xk; E+=4LL*xk*h[k];
    short*wk=W[k];for(int j=1;j<=N;j++)h[j]+=2*xk*wk[j];}
}
static int TMIN=12,TMAX=30;
static double TLIM=60.0;
int main(int argc,char**argv){
  t0=now();
  if(argc>1)TLIM=atof(argv[1]);
  if(argc>2)rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  for(int d=1;d<=N;d++)M[d]=N/d;
  for(int d=1;d<=N;d++){int m=M[d];for(int i=1;i<=m;i++)for(int j=1;j<=m;j++){int w=m-(i>j?i:j)+1;W[i*d][j*d]+=w;}}
  for(int k=1;k<=N;k++)W[k][k]=0;
  int n=0;FILE*f=fopen("best.txt","r");
  if(f){char c;while((c=fgetc(f))!=EOF&&n<N){if(c=='+'||c=='-'){x[++n]=c=='+'?1:-1;}}fclose(f);}
  if(n<N)for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
  E=Eof(x);computeH();savebest();
  int tabu[N+1];memset(tabu,0,sizeof(tabu));
  long long iter=0,lastimp=0;
  while(now()-t0<TLIM){
    /* tabu phase */
    if(rnd()&1){int nf=5+(int)(rnd()%25);for(int i=0;i<nf;i++){int k=1+(int)(rnd()%N);int d=-4*x[k]*h[k];int xk=-x[k];x[k]=xk;E+=d;short*wk=W[k];for(int j=1;j<=N;j++)h[j]+=2*xk*wk[j];}}
    long long stop=iter+300000;
    while(iter<stop){
      iter++;
      int bk=0,bd=1<<30;
      for(int k=1;k<=N;k++){int d=-4*x[k]*h[k];if(d<bd&&(tabu[k]<=iter||E+d<bE)){bd=d;bk=k;}}
      if(!bk){bk=1+(int)(rnd()%N);bd=-4*x[bk]*h[bk];}
      {int xk=-x[bk];x[bk]=xk;E+=bd;short*wk=W[bk];for(int j=1;j<=N;j++)h[j]+=2*xk*wk[j];}
      tabu[bk]=iter+TMIN+(int)(rnd()%(unsigned)(TMAX-TMIN+1));
      if(E<bE){savebest();lastimp=iter;}
    }
    if(iter-lastimp>1500000){memcpy(x,bx,sizeof(x));int nf=30+(int)(rnd()%120);for(int i=0;i<nf;i++)x[1+(int)(rnd()%N)]*=-1;
      E=Eof(x);computeH();for(int k=0;k<=N;k++)tabu[k]=iter;lastimp=iter;}
    /* LNS descent from current best */
    memcpy(x,bx,sizeof(x));E=bE;computeH();
    int b=16,nf=0,it=0;
    static int S[40];
    while(nf<600&&now()-t0<TLIM){
      it++; b=((it&15)==0)?20:16;
      if(rnd()&1){ /* random subset */
        for(int i=0;i<b;i++){int t;int dup;do{t=1+(int)(rnd()%N);dup=0;for(int j=0;j<i;j++)if(S[j]==t)dup=1;}while(dup);S[i]=t;}
      } else { /* chain subset */
        int d=1+(int)(rnd()%N);int m=M[d];int cnt=0;
        if(m<b){for(int i=0;i<b;i++){int t;int dup;do{t=1+(int)(rnd()%N);dup=0;for(int j=0;j<i;j++)if(S[j]==t)dup=1;}while(dup);S[i]=t;}}
        else{for(int i=0;i<b;i++){int t;int dup;do{t=(1+(int)(rnd()%m))*d;dup=0;for(int j=0;j<i;j++)if(S[j]==t)dup=1;}while(dup);S[i]=t;}}
      }
      long long before=E;
      lns_apply(b,S);
      if(E<before){nf=0;if(E<bE)savebest();} else nf++;
      if((it&255)==0){long long ch=Eof(x);if(ch!=E){printf("DRIFT %lld %lld\n",E,ch);E=ch;computeH();}}
    }
    for(int k=0;k<=N;k++)tabu[k]=iter;
    lastimp=iter;
  }
  printf("FINAL bE=%lld scratch=%lld t=%.1f\n",bE,Eof(bx),now()-t0);
  return 0;
}
