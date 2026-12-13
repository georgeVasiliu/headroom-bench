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
  fclose(f); if(cnt!=N) return 0; fullEval(); return 1;
}
static void restoreBest(void){ clearA(); memcpy(a+1,bestA,N); fullEval(); }

/* steepest descent over 1-flip neighbourhood */
static void descent1(void){
  for(;;){
    for(int i=1;i<=N;i++) delta[i]=0;
    for(int k=1;k<N;k++){
      int c=C[k]; signed char *am=a-k,*ap=a+k;
      for(int i=1;i<=N;i++){ int s=am[i]+ap[i]; delta[i]+= 4*s*(s-a[i]*c); }
    }
    long bd=0; int bi=-1;
    for(int i=1;i<=N;i++) if(delta[i]<bd){ bd=delta[i]; bi=i; }
    if(bi<0) break;
    {long Eo=E; a[bi]=-a[bi]; fullEval(); if(E-Eo!=bd) fprintf(stderr,"M1 pred=%ld act=%ld i=%d\n",bd,E-Eo,bi);}
  }
}
/* best improving 2-flip; returns 1 if applied */
static int best2(void){
  long bd=0; int bi=-1,bj=-1;
  for(int i=1;i<N;i++){
    int ai=a[i]; signed char *im=a-i,*ip=a+i;
    for(int j=i+1;j<=N;j++){
      int aj=a[j]; long dE=0; int dij=j-i;
      for(int k=1;k<N;k++){
        int dC = -2*(ai*(im[k]+ip[k]) + aj*(a[j-k]+a[j+k]));
        if(k==dij) dC += 4*ai*aj;
        dE += 2*C[k]*dC + dC*dC;
      }
      if(dE<bd){ bd=dE; bi=i; bj=j; }
    }
  }
  if(bd<0){ long Eo=E; a[bi]=-a[bi]; a[bj]=-a[bj]; fullEval(); if(E-Eo!=bd) fprintf(stderr,"MISMATCH pred=%ld act=%ld i=%d j=%d\n",bd,E-Eo,bi,bj); return 1; }
  return 0;
}
/* best improving 3-flip; returns 1 if applied */
static int best3(void){
  long bd=0; int bi=-1,bj=-1,bk=-1;
  for(int i=1;i<N-1;i++){
    int ai=a[i];
    for(int j=i+1;j<N;j++){
      int aj=a[j]; int dij=j-i;
      for(int l=j+1;l<=N;l++){
        int al=a[l]; int dil=l-i, djl=l-j; long dE=0;
        for(int k=1;k<N;k++){
          int dC = -2*(ai*(a[i-k]+a[i+k]) + aj*(a[j-k]+a[j+k]) + al*(a[l-k]+a[l+k]));
          if(k==dij) dC += 4*ai*aj;
          if(k==dil) dC += 4*ai*al;
          if(k==djl) dC += 4*aj*al;
          dE += 2*C[k]*dC + dC*dC;
        }
        if(dE<bd){ bd=dE; bi=i; bj=j; bk=l; }
      }
    }
  }
  if(bd<0){ a[bi]=-a[bi]; a[bj]=-a[bj]; a[bk]=-a[bk]; fullEval(); return 1; }
  return 0;
}

int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: %s seed secs out [initfile] [mode]\n",argv[0]); return 1; }
  rs=(uint64_t)strtoull(argv[1],0,10)*2862933555777941757ULL+3037000493ULL; if(!rs) rs=1;
  double secs=atof(argv[2]); const char*out=argv[3];
  int mode=(argc>5)?atoi(argv[5]):0;
  int ok=0; if(argc>4) ok=loadSeq(argv[4]);
  if(!ok) initRandom();
  bestE=E; memcpy(bestA,a+1,N); saveSeq(out);
  double tlimit=now()+secs;
  long rounds=0, n2=0;
  while(now()<tlimit){
    if(rounds>0){
      /* restart */
      if(mode==1 || (rnd()&1)){ initRandom(); }
      else { restoreBest(); int kicks=2+(int)(rnd()%6); for(int q=0;q<kicks;q++){int p=1+(int)(rnd()%N); a[p]=-a[p];} fullEval(); }
    }
    descent1();
    if(E<bestE){ bestE=E; memcpy(bestA,a+1,N); saveSeq(out); fprintf(stderr,"r=%ld E=%ld 1flip\n",rounds,E); }
    for(;;){
      if(!best2()) break; n2++;
      if(E<bestE){ bestE=E; memcpy(bestA,a+1,N); saveSeq(out); fprintf(stderr,"r=%ld E=%ld 2flip\n",rounds,E); }
      descent1();
      if(E<bestE){ bestE=E; memcpy(bestA,a+1,N); saveSeq(out); fprintf(stderr,"r=%ld E=%ld 2f+1f\n",rounds,E); }
      if(now()>tlimit) break;
    }
    rounds++;
  }
  /* final 3-flip polish on best */
  restoreBest();
  for(int t=0;t<3;t++){ if(!best3()) break; descent1(); if(E<bestE){bestE=E; memcpy(bestA,a+1,N); saveSeq(out); fprintf(stderr,"3flip E=%ld\n",E);} }
  fprintf(stderr,"done rounds=%ld n2=%ld bestE=%ld\n",rounds,n2,bestE);
  return 0;
}
