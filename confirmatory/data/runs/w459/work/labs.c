#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
static int Abuf[4*N+64]; static int *a = Abuf + N + 16;
static int Rbuf[4*N+64]; static int *ar = Rbuf + N + 16;   /* ar[i] = a[-i] */
static int C[N];
static long long E;

static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int m){ return (int)(xr()%(uint64_t)m); }

#define TB 8001
static double et[TB];
static long long bestE; static int bestA[N+1];
static const char *outpath; static double TSTART;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void rebuildR(void){ for(int i=1;i<=N;i++) ar[-i]=a[i]; }

static void computeAll(void){
  long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
  E=e;
}
static inline long long deltaFlip(int j){
  const int * __restrict p = a+j, * __restrict q = ar-j;
  int aj=a[j], d=0;
  for(int k=1;k<N;k++){ int s=p[k]+q[k]; d += s*(s - aj*C[k]); }
  return 4LL*d;
}
static inline void applyFlip(int j){
  int aj=a[j]; const int * __restrict p=a+j, * __restrict q=ar-j;
  for(int k=1;k<N;k++) C[k] -= 2*aj*(p[k]+q[k]);
  a[j]=-aj; ar[-j]=-aj;
}
static void saveBest(void){
  char buf[N+2]; buf[N]='\n'; buf[N+1]=0;
  for(int i=1;i<=N;i++) buf[i-1]= a[i]>0?'+':'-';
  FILE *f=fopen(outpath,"w"); if(f){ fputs(buf,f); fclose(f);} 
}
static void checkBest(void){
  if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestA[i]=a[i]; saveBest();
    fprintf(stderr,"E=%lld F=%.4f t=%.1f\n",E,(double)(N*N)/(2.0*E),now()-TSTART); }
}
static void randSeq(void){ memset(Abuf,0,sizeof Abuf); memset(Rbuf,0,sizeof Rbuf);
  for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1; rebuildR(); }
static void loadSeq(const char *p){ memset(Abuf,0,sizeof Abuf); memset(Rbuf,0,sizeof Rbuf);
  FILE *f=fopen(p,"r"); int c,i=1;
  if(f){ while((c=fgetc(f))!=EOF){ if(c=='+')a[i++]=1; else if(c=='-')a[i++]=-1; if(i>N)break;} fclose(f);} 
  else for(int q=1;q<=N;q++) a[q]=(xr()&1)?1:-1;
  rebuildR(); }

int main(int argc,char**argv){
  /* mode seed seconds out [p1 p2 p3] [seedfile]
     mode 0 (SA): p1=T0 p2=Tf p3=steps/cycle
     mode 1 (tabu): p1=tenure_lo p2=tenure_hi p3=stagn */
  int mode=atoi(argv[1]);
  rs=0xA4093822299F31D0ULL*(uint64_t)(atoi(argv[2])+1)+17;
  for(int i=0;i<20;i++) xr();
  double limit=atof(argv[3]); outpath=argv[4];
  double p1=(argc>5)?atof(argv[5]):150; double p2=(argc>6)?atof(argv[6]):2; long long p3=(argc>7)?atoll(argv[7]):1000000;
  const char *seedfile=(argc>8)?argv[8]:NULL;
  for(int i=0;i<TB;i++) et[i]=exp(-i*0.0025);
  TSTART=now(); bestE=(long long)4e18;
  if(seedfile) loadSeq(seedfile); else randSeq();
  computeAll(); checkBest();

  long long iters=0; int restart=0;
  if(mode==0){
    double T0=p1, Tf=p2; long long steps=p3;
    for(;;){
      if(restart>0){
        if((restart%3)!=0 && bestE<(long long)4e18){
          for(int i=1;i<=N;i++) a[i]=bestA[i];
          int fl=2+rnd(6); for(int t=0;t<fl;t++){ int j=1+rnd(N); a[j]=-a[j]; }
          rebuildR();
        } else randSeq();
        computeAll();
      }
      double T0c=T0*(0.45+1.1*ur()), TfC=Tf*(0.4+1.2*ur());
      long long stepsc=(long long)(steps*(0.25+1.8*ur()));
      double T=T0c, cool=pow(TfC/T0c,1.0/(double)stepsc);
      for(long long s=0;s<stepsc;s++){
        int j=1+rnd(N);
        long long d=deltaFlip(j);
        int acc;
        if(d<=0) acc=1;
        else { double x=(double)d/T; acc=(x<20.0)&&(ur()<et[(int)(x*400.0)]); }
        if(acc){ applyFlip(j); E+=d; if(E<bestE) checkBest(); }
        iters++; T*=cool;
        if((s&8191)==0 && now()-TSTART>limit) goto done;
      }
      restart++;
      if(now()-TSTART>limit) break;
    }
  } else {
    int tlo=(int)p1, thi=(int)p2; long long stagn=p3;
    static int tabu[N+2]; static long long d[N+2];
    long long lastImp=0;
    for(;;){
      if(restart>0){
        if(bestE<(long long)4e18 && rnd(4)!=0){
          for(int i=1;i<=N;i++) a[i]=bestA[i];
          int fl=2+rnd(10); for(int t=0;t<fl;t++){ int j=1+rnd(N); a[j]=-a[j]; }
          rebuildR();
        } else randSeq();
        computeAll();
        if(E<bestE) checkBest();
      }
      memset(tabu,0,sizeof(int)*(N+2));
      long long it=0; lastImp=iters;
      for(;;){
        it++; iters++;
        long long mn=1LL<<62; int mj=0;
        for(int j=1;j<=N;j++){
          long long dj=deltaFlip(j); d[j]=dj;
          if(tabu[j] && !(E+dj<bestE)) continue;
          if(dj<mn){ mn=dj; mj=j; }
        }
        if(mj==0){ mj=1+rnd(N); mn=d[mj]; }
        applyFlip(mj); E+=mn;
        tabu[mj]=(int)(it+tlo+rnd(thi-tlo+1));
        if(E<bestE){ checkBest(); lastImp=iters; }
        if((it&63)==0 && now()-TSTART>limit) goto done;
        if(iters-lastImp>stagn) break;
      }
      restart++;
      if(now()-TSTART>limit) break;
    }
  }
 done:
  fprintf(stderr,"done iters=%lld bestE=%lld restarts=%d\n",iters,bestE,restart);
  return 0;
}
