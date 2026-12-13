#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 178

static signed char A[3*N+16];
static signed char *a = A + N;
static int C[N+1];
static long E, bestE;
static int tabu[N+1];
static long delta[N+1];
static signed char bestA[N+2];
static uint64_t rs = 88172645463325252ULL;

static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (uint32_t)(rs>>32); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void fullEval(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; }
}
static void saveSeq(const char *path){
  char buf[N+2];
  for(int i=1;i<=N;i++) buf[i-1]=a[i]>0?'+':'-';
  buf[N]='\n'; buf[N+1]=0;
  FILE*f=fopen(path,"w"); if(f){ fwrite(buf,1,N+1,f); fclose(f);} }
static void clearA(void){ for(int i=-N;i<=2*N;i++) A[N+i]=0; }
static void initRandom(void){ clearA(); for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1; fullEval(); }
static int loadSeq(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  int c, cnt=0; clearA();
  while((c=fgetc(f))!=EOF){ if(c=='+'){a[++cnt]=1;} else if(c=='-'){a[++cnt]=-1;} if(cnt==N) break; }
  fclose(f);
  if(cnt!=N) return 0;
  fullEval(); return 1;
}
static void restoreBest(void){
  clearA(); memcpy(a+1,bestA,N); fullEval();
}

/* restartMode: 0 random, 1 kick from global best, 2 kick from chain best */
static void runTS(double tlimit, int tenlo, int tenhi, long stall, int restartMode,
                  int kicklo, int kickhi, const char *out, long *iterOut)
{
  long iter=0, noimp=0, chainBest=E;
  int span = tenhi-tenlo+1;
  while(1){
    if((iter & 255)==0 && now()>tlimit) break;
    for(int i=1;i<=N;i++) delta[i]=0;
    for(int k=1;k<N;k++){
      int c=C[k];
      signed char *am=a-k, *ap=a+k;
      for(int i=1;i<=N;i++){
        int s = am[i]+ap[i];
        delta[i] += 4*s*(s - a[i]*c);
      }
    }
    long bd = 0x7fffffffffffffffL; int bi=-1;
    for(int i=1;i<=N;i++){
      long d=delta[i];
      if(tabu[i]>(int)iter && E+d>=bestE) continue;
      if(d<bd || (d==bd && (rnd()&1))){ bd=d; bi=i; }
    }
    if(bi<0){ bd=0x7fffffffffffffffL; for(int i=1;i<=N;i++) if(delta[i]<bd){bd=delta[i];bi=i;} }
    {
      int i=bi, ai=a[i], t=-2*ai;
      for(int k=1;k<N;k++){ C[k] += t*(a[i-k]+a[i+k]); }
      a[i]=-ai; E+=bd;
      tabu[i]=(int)(iter+tenlo+(int)(rnd()%span));
    }
    iter++;
    if(E<chainBest){
      chainBest=E; noimp=0;
      if(E<bestE){
        bestE=E; memcpy(bestA,a+1,N); saveSeq(out);
        fprintf(stderr,"iter %ld E=%ld t=%.2f\n",iter,E,now());
      }
    } else if(++noimp>stall){
      if(restartMode==0) initRandom();
      else {
        restoreBest();
        if(restartMode==2){ /* chain best not tracked separately; use global best */ }
        int kicks = kicklo + (int)(rnd()%(kickhi-kicklo+1));
        for(int q=0;q<kicks;q++){ int p=1+(int)(rnd()%N); a[p]=-a[p]; }
        fullEval();
      }
      memset(tabu,0,sizeof(tabu));
      noimp=0; chainBest=E;
    }
  }
  *iterOut=iter;
}

int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: %s seed secs out tenlo tenhi stall [restart kicklo kickhi] [initfile]\n",argv[0]); return 1; }
  rs = (uint64_t)strtoull(argv[1],0,10)*2862933555777941757ULL + 3037000493ULL; if(!rs) rs=1;
  double secs=atof(argv[2]);
  const char*out=argv[3];
  int tenlo=atoi(argv[4]), tenhi=atoi(argv[5]); long stall=atol(argv[6]);
  int restartMode=0, kicklo=4, kickhi=20;
  if(argc>7) restartMode=atoi(argv[7]);
  if(argc>8) kicklo=atoi(argv[8]);
  if(argc>9) kickhi=atoi(argv[9]);
  int ok=0;
  if(argc>10) ok=loadSeq(argv[10]);
  if(!ok) initRandom();
  bestE=E; memcpy(bestA,a+1,N); saveSeq(out);
  double tlimit=now()+secs;
  long iters=0;
  runTS(tlimit,tenlo,tenhi,stall,restartMode,kicklo,kickhi,out,&iters);
  fprintf(stderr,"done iters=%ld bestE=%ld\n",iters,bestE);
  return 0;
}
