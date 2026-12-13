#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
static int A[N+1][N+1];
static int x[N+1], g[N+1], bestx[N+1], bx2[N+1];
static long long E, bestE;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned)m); }

static int nd[N+1];

static void build(void){
  for(int d=1;d<=N;d++) nd[d]=N/d;
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
    int a=i,b=j; while(b){int t=a%b;a=b;b=t;} // gcd
    int gd=a;
    int s=0;
    for(int d=1;d<=gd;d++) if(gd%d==0) s += nd[d] - (i>j?i:j)/d + 1;
    A[i][j]=s;
  }
}

static long long energy(void){
  long long e=0;
  for(int i=1;i<=N;i++){ int s=0; for(int j=1;j<=N;j++) s+=A[i][j]*x[j]; g[i]=s; e+=(long long)x[i]*s; }
  return e;
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double secs = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=strtoull(argv[2],0,10);
  if(!rs) rs=12345;
  const char*fn = argc>3?argv[3]:"best.txt";
  int ten0 = argc>4?atoi(argv[4]):60;
  int ten1 = argc>5?atoi(argv[5]):90;
  long long patience = argc>6?atoll(argv[6]):200000;
  const char *in = argc>7?argv[7]:"";
  build();
  clock_t t0=clock();
  if(in[0]){
    FILE *f=fopen(in,"r"); if(f){int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f);} 
    for(int i=1;i<=N;i++) if(!x[i]) x[i]=(rnd()&1)?1:-1;
  } else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  E=energy(); bestE=E; memcpy(bestx,x,sizeof(x));
  static long long tabu[N+1];
  long long step=0, iters=0, lastimp=0;
  int rounds=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    rounds++;
    // tabu search until patience exhausted
    while(1){
      step++; iters++;
      int bi=-1, ai=-1; long long bd=(1LL<<62), ad=(1LL<<62);
      for(int i=1;i<=N;i++){
        long long d = -4LL*x[i]*g[i] + 4LL*A[i][i];
        if(tabu[i]<=step){ if(d<bd){bd=d;bi=i;} }
        if(d<ad){ad=d;ai=i;}
      }
      if(bi<0){ bi=ai; bd=ad; }
      else if(E+ad<bestE && ad<bd){ bi=ai; bd=ad; }
      int i=bi;
      if(x[i]>0) for(int j=1;j<=N;j++) g[j]-=2*A[j][i];
      else       for(int j=1;j<=N;j++) g[j]+=2*A[j][i];
      x[i]=-x[i]; E+=bd;
      tabu[i]=step+ten0+rndi(ten1-ten0+1);
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); lastimp=iters; save(fn); }
      if(iters-lastimp>patience) break;
      if((iters&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=secs) break;
    }
    fprintf(stderr,"round %d best=%lld E=%lld t=%.2f iters=%lld\n",rounds,bestE,E,(double)(clock()-t0)/CLOCKS_PER_SEC,iters);
    // perturb from best
    memcpy(x,bestx,sizeof(x)); E=energy();
    int k=10+rndi(60);
    for(int j=0;j<k;j++){ int i=1+rndi(N); x[i]=-x[i]; }
    E=energy();
    memset(tabu,0,sizeof(tabu));
    step=0; lastimp=iters;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs) break;
  }
  memcpy(x,bestx,sizeof(x)); save(fn);
  printf("best E=%lld score=%lld iters=%lld\n",bestE,1000000000LL/bestE,iters);
  return 0;
}
