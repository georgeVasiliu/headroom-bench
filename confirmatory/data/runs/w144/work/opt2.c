#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define OFF N
static int b[N];static int aa[3*N+2];static int C[N];static long long E;
static int bestb[N];static long long bestE;static double t0,tlimit;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int m){return (int)(rnd64()%(unsigned long long)m);}
static void set_a(int i,int v){b[i]=v;aa[OFF+i]=v;}
static long long computeE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=b[i]*b[i+k];C[k]=c;e+=(long long)c*c;}return e;}
static inline int deltaE(int i){const int ai=b[i];const int*p=aa+OFF+i;int de=0;
 for(int k=1;k<N;k++){int s=p[-k]+p[k];int d=-2*ai*s;int c=C[k];de+=2*c*d+d*d;}return de;}
static void doflip(int i){const int ai=b[i];const int*p=aa+OFF+i;
 for(int k=1;k<N;k++){int s=p[-k]+p[k];int d=-2*ai*s;E+=2*(long long)C[k]*d+(long long)d*d;C[k]+=d;}set_a(i,-ai);}
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void savebest(void){FILE*f=fopen("best.txt","w");for(int i=0;i<N;i++)fputc(bestb[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void record(void){if(E<bestE){bestE=E;memcpy(bestb,b,sizeof(b));savebest();fprintf(stderr,"E=%lld t=%.1f\n",bestE,now()-t0);}}
static void loadcur(void){for(int i=0;i<N;i++)aa[OFF+i]=b[i];E=computeE();}
static int opt2(void){ /* best-improvement 2-flip descent; returns 1 if improved */
  int improved=0;
  for(;;){
    int bi=-1,bj=-1,bde=0;
    for(int i=0;i<N;i++){
      doflip(i);
      for(int j=i+1;j<N;j++){int de=deltaE(j);if(de<bde){bde=de;bi=i;bj=j;}}
      doflip(i);
    }
    if(bi<0) break;
    doflip(bi);doflip(bj);improved=1;
    if(E<bestE) record();
    if(now()-t0>tlimit) break;
  }
  return improved;
}
int main(int argc,char**argv){
  if(argc>1) rs=strtoull(argv[1],0,10);
  tlimit=argc>2?atof(argv[2]):5.0;
  int pertk=argc>3?atoi(argv[3]):3;
  bestE=1LL<<60;
  FILE*fb=fopen("best.txt","r");
  if(fb){char s[512];if(fscanf(fb,"%511s",s)==1&&(int)strlen(s)==N){
    for(int i=0;i<N;i++)b[i]=s[i]=='+'?1:-1;
    for(int i=0;i<N;i++)aa[OFF+i]=b[i];
    E=computeE();bestE=E;memcpy(bestb,b,sizeof(b));fprintf(stderr,"loaded E=%lld\n",bestE);}fclose(fb);}
  t0=now();
  int rounds=0;
  while(now()-t0<tlimit){
    memcpy(b,bestb,sizeof(b));loadcur();
    for(int t=0;t<pertk;t++) doflip(rndint(N));
    opt2();
    rounds++;
    if(now()-t0>tlimit) break;
  }
  fprintf(stderr,"rounds=%d bestE=%lld\n",rounds,bestE);
  printf("%lld\n",bestE);
  return 0;
}
