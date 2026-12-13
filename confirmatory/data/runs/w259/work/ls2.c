#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N+1][N+1];
static int x[N+1];
static long long g[N+1];
static unsigned long long rngstate=1234567891234567ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long E;
static int bestx[N+1]; static long long bestE;
static void save(void){ FILE*f=fopen("best.txt","w"); int i; for(i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static void consider(void){ if(E<bestE){ bestE=E; memcpy(bestx+1,x+1,sizeof(int)*N); printf("best %lld\n",bestE); fflush(stdout); save(); } }
static int S[64], orig[64], bestloc[64], inS[N+1];
static long long hh[64], pS[64];
static void optimize_subset(int k){
  int a,b;
  for(a=0;a<k;a++){ orig[a]=x[S[a]]; inS[S[a]]=1; }
  for(a=0;a<k;a++){ long long s=g[S[a]]; for(b=0;b<k;b++) s-=(long long)A[S[a]][S[b]]*x[S[b]]; hh[a]=s; }
  for(a=0;a<k;a++){ long long s=hh[a]; for(b=0;b<k;b++) s+=(long long)A[S[a]][S[b]]*x[S[b]]; pS[a]=s; }
  long long curval=0;
  for(a=0;a<k;a++){ curval += 2*hh[a]*x[S[a]]; for(b=a+1;b<k;b++) curval += 2LL*A[S[a]][S[b]]*x[S[a]]*x[S[b]]; }
  long long bestval=curval;
  for(a=0;a<k;a++) bestloc[a]=orig[a];
  for(int step=1; step<(1<<k); step++){
    int bit=__builtin_ctz(step);
    int i=S[bit];
    long long delta = -4LL*x[i]*pS[bit] + 4LL*A[i][i];
    curval += delta;
    long long dx=-2LL*x[i];
    for(b=0;b<k;b++) pS[b]+=dx*A[S[b]][i];
    x[i]=-x[i];
    if(curval<bestval){ bestval=curval; for(a=0;a<k;a++) bestloc[a]=x[S[a]]; }
  }
  for(a=0;a<k;a++) x[S[a]]=orig[a];
  for(a=0;a<k;a++) inS[S[a]]=0;
  for(a=0;a<k;a++){
    int i=S[a];
    if(bestloc[a]!=orig[a]){
      long long delta=-4LL*x[i]*g[i]+4LL*A[i][i];
      long long dx=-2LL*x[i];
      for(b=1;b<=N;b++) g[b]+=dx*A[i][b];
      x[i]=-x[i]; E+=delta;
    }
  }
}
int main(int argc,char**argv){
  int d,i,j;
  for(d=1;d<=N;d++) for(i=d;i<=N;i+=d) for(j=d;j<=N;j+=d){ int mx=i>j?i:j; A[i][j]+= N/d-mx/d+1; }
  if(argc>2){ FILE*f=fopen(argv[2],"r"); int k=0; if(f){char c; while((c=fgetc(f))!=EOF){ if(c=='+')x[++k]=1; else if(c=='-')x[++k]=-1; if(k==N)break;} fclose(f);} if(k<N){fprintf(stderr,"bad input\n");return 1;} }
  else for(i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  for(i=1;i<=N;i++){ long long s=0; for(j=1;j<=N;j++) s+=(long long)A[i][j]*x[j]; g[i]=s; }
  E=0; for(i=1;i<=N;i++) E+=x[i]*g[i];
  bestE=E; memcpy(bestx+1,x+1,sizeof(int)*N);
  printf("start %lld\n",E); fflush(stdout);
  double TL=atof(argv[1]); clock_t start=clock();
  long long tries=0; int nonimp=0;
  int k = argc>3? atoi(argv[3]) : 16;
  while((double)(clock()-start)/CLOCKS_PER_SEC<TL){
    int strat = (int)(rnd()%100);
    if(strat<55){ /* uniform */
      for(i=0;i<k;i++){ int c,ok; do{ c=1+(int)(rnd()%N); ok=1; for(j=0;j<i;j++) if(S[j]==c){ok=0;break;} }while(!ok); S[i]=c; }
    } else if(strat<75){ /* consecutive block */
      int st=1+(int)(rnd()%(N-k+1)); for(i=0;i<k;i++) S[i]=st+i;
    } else if(strat<90){ /* multiples of random d */
      int d0=1+(int)(rnd()%(N/k)); int cnt=0; for(int m=1;m<=N/d0 && cnt<k;m++){ S[cnt++]=d0*m; } k=cnt;
    } else { /* random indices near multiples: pick d, take random m values */
      int d0=1+(int)(rnd()%(N/2)); int cnt=0;
      while(cnt<k){ int m=1+(int)(rnd()%(N/d0)); int c=d0*m,ok=1; for(j=0;j<cnt;j++) if(S[j]==c){ok=0;break;} if(ok) S[cnt++]=c; }
    }
    int kk = k;
    long long before=E;
    optimize_subset(kk);
    tries++;
    if(E<before){ nonimp=0; consider(); }
    else { nonimp++;
      if(nonimp%300==0){ double T=40.0; int t;
        for(t=0;t<150000;t++){ i=1+(int)(rnd()%N);
          long long delta=-4LL*x[i]*g[i]+4LL*A[i][i];
          if(delta<=0 || rndd()<exp(-(double)delta/T)){ long long dx=-2LL*x[i]; for(j=1;j<=N;j++) g[j]+=dx*A[i][j]; x[i]=-x[i]; E+=delta; }
          T*=0.99994; }
        consider();
        if(E>bestE){ memcpy(x+1,bestx+1,sizeof(int)*N); for(i=1;i<=N;i++){ long long s=0; for(j=1;j<=N;j++) s+=(long long)A[i][j]*x[j]; g[i]=s;} E=bestE; }
      }
    }
    k = argc>3? atoi(argv[3]) : 16;
  }
  printf("FINAL %lld tries %lld\n",bestE,tries);
  return 0;
}
