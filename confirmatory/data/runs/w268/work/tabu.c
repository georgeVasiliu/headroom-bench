#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Q[N][N];
static int Qd[N];
static signed char xs[N];
static long long g[N];
static long long dl[N];
static long long E;
static int tabu[N];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(void){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}

static void buildQ(void){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i+1,b=j+1;int gg=gcdi(a,b);int L=a>b?a:b;int s=0;
    for(int d=1;d<=gg;d++) if(gg%d==0) s += N/d - L/d + 1;
    Q[i][j]=s;
  }
  for(int i=0;i<N;i++) Qd[i]=Q[i][i];
}
static void setx(const signed char *src){
  for(int i=0;i<N;i++) xs[i]=src[i];
  for(int i=0;i<N;i++){ long long s=0; const int *row=Q[i]; for(int j=0;j<N;j++) s+=(long long)row[j]*xs[j]; g[i]=s; }
  long long e=0; for(int i=0;i<N;i++) e+=(long long)xs[i]*g[i]; E=e;
  for(int i=0;i<N;i++) dl[i]=-4LL*xs[i]*(g[i]-(long long)Qd[i]*xs[i]);
}
static inline void doflip(int i){
  int xi=xs[i];
  E += dl[i];
  xs[i]=-xi;
  for(int j=0;j<N;j++){ g[j] -= 2*(long long)Q[j][i]*xi; }
  for(int j=0;j<N;j++) dl[j]=-4LL*xs[j]*(g[j]-(long long)Qd[j]*xs[j]);
}
static long long directE(void){
  long long e=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=xs[i-1]; e+=t*t;} }
  return e;
}
static signed char bestx[N];
static long long bestE;
static void savebest(const char *path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(xs[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  buildQ();
  const char *out = argc>1?argv[1]:"best.txt";
  double timebudget = argc>2?atof(argv[2]):10.0;
  int tenureLo = argc>3?atoi(argv[3]):8;
  int tenureHi = argc>4?atoi(argv[4]):18;
  long long stall = argc>5?atoll(argv[5]):200000;
  bestE = 1LL<<60;
  signed char cur[N];
  FILE*sf=fopen("seed.txt","r");
  int haveSeed=0;
  if(sf){ int c,k=0; while((c=fgetc(sf))!=EOF && k<N){ if(c=='+'){cur[k++]=1;} else if(c=='-'){cur[k++]=-1;} } fclose(sf); if(k==N) haveSeed=1; }
  double tstart=(double)clock()/CLOCKS_PER_SEC;
  int run=0; long long iter=0;
  while(1){
    if((double)clock()/CLOCKS_PER_SEC - tstart > timebudget) break;
    if(run==0 && haveSeed) setx(cur);
    else if(bestE < (1LL<<59) && (run%3)!=0){
      memcpy(cur,bestx,N);
      int k=2+(int)(rnd()%8);
      for(int z=0;z<k;z++){int i=(int)(rnd()%N);cur[i]=-cur[i];}
      setx(cur);
    } else {
      for(int i=0;i<N;i++) cur[i]=(rnd()&1)?1:-1;
      setx(cur);
    }
    for(int i=0;i<N;i++) tabu[i]=0;
    if(E<bestE){bestE=E;memcpy(bestx,xs,N);savebest(out);}
    long long lastImp=iter;
    for(;;){
      if((iter & 1023)==0 && (double)clock()/CLOCKS_PER_SEC - tstart > timebudget) goto done;
      iter++;
      int bi=-1; long long bd=1LL<<60;
      for(int i=0;i<N;i++){
        long long d=dl[i];
        if(tabu[i]>iter){ if(E+d<bestE && d<bd){bd=d;bi=i;} }
        else if(d<bd){bd=d;bi=i;}
      }
      if(bi<0){ /* all tabu */ 
        for(int i=0;i<N;i++) if(dl[i]<bd){bd=dl[i];bi=i;}
      }
      doflip(bi);
      tabu[bi]=iter+tenureLo+(int)(rnd()%(unsigned)(tenureHi-tenureLo+1));
      if(E<bestE){bestE=E;memcpy(bestx,xs,N);savebest(out);lastImp=iter;
        if((iter&((1<<16)-1))==0) fprintf(stderr,"iter %lld best %lld t=%.2f\n",iter,bestE,(double)clock()/CLOCKS_PER_SEC-tstart);
      }
      if(iter-lastImp>stall) break;
    }
    run++;
    fprintf(stderr,"run %d best %lld t=%.2f\n",run,bestE,(double)clock()/CLOCKS_PER_SEC-tstart);
  }
done:
  setx(bestx);
  fprintf(stderr,"FINAL bestE=%lld directE=%lld iters=%lld\n",bestE,directE(),iter);
  return 0;
}
