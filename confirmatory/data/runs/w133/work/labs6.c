#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define MAXP 64

static int a[N], C[N], S[N], delta[N], tabu[N];
static long E;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long)s*s;}
  for(int j=0;j<N;j++){int m=(j<N-1-j)?j:N-1-j;int s=0;for(int k=1;k<=m;k++)s+=a[j+k]*a[j-k];S[j]=s;}
}
static inline void computeDeltas(void){
  const int base=4*(N-1);
  for(int j=0;j<N;j++){
    int T=0; const int *aj=a+j;
    for(int k=1;k<N-j;k++) T+=C[k]*aj[k];
    for(int k=1;k<=j;k++) T+=C[k]*aj[-k];
    delta[j]=-4*a[j]*T+base+8*S[j];
  }
}
static inline void doFlip(int t){
  int at=a[t];
  for(int k=1;k<N;k++){
    int s=0;
    if(t+k<N) s+=a[t+k];
    if(t-k>=0) s+=a[t-k];
    int d=-2*at*s;
    E+=2*(long)C[k]*d+(long)d*d;
    C[k]+=d;
  }
  int lo=(t+1)/2, hi=(t+N-1)/2;
  for(int j=lo;j<=hi;j++){
    if(j==t) continue;
    int idx=2*j-t;
    if(idx>=0&&idx<N) S[j]-=2*at*a[idx];
  }
  a[t]=-at;
}

static long bestE; static int besta[N]; static char outfile[256]="best.txt";
static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static double t0;
static long iters;

/* tabu search on current a; up to maxIt iterations, stops on stagnation of stag */
static void ts(int maxIt, int stag, int tlo, int thi){
  long it=0,lastImp=0;
  for(int i=0;i<N;i++) tabu[i]=0;
  while(it<maxIt){
    it++; iters++;
    computeDeltas();
    int bj=-1,bd=1<<30;
    for(int j=0;j<N;j++){
      int d=delta[j];
      if(tabu[j]>it && !(E+d<bestE)) continue;
      if(d<bd){bd=d;bj=j;}
    }
    if(bj<0){ for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;} }
    doFlip(bj);
    tabu[bj]=it+tlo+rnd(thi-tlo+1);
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); saveBest(); lastImp=it;
      fprintf(stderr,"E=%ld t=%.2f\n",bestE,now()-t0); }
    if(it-lastImp>stag) break;
  }
}

int main(int argc,char**argv){
  double tlimit=(argc>1)?atof(argv[1]):30.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs=(argc>3)?strtoull(argv[3],0,10):88172645463325252ULL;
  int P=(argc>4)?atoi(argv[4]):24;
  int childIt=(argc>5)?atoi(argv[5]):2000;
  int childStag=(argc>6)?atoi(argv[6]):600;
  if(!rs) rs=12345;
  for(int i=0;i<20;i++) xr();
  t0=now(); bestE=1L<<60; iters=0;
  if(P>MAXP)P=MAXP; const char*ifile=(argc>7)?argv[7]:NULL; int seedbits[64]; for(int q=0;q<64;q++)seedbits[q]=0;
  static int pop[MAXP][N]; static long popE[MAXP];
  /* init population */
  for(int p=0;p<P;p++){
    int loaded=0;
    if(ifile){ FILE*f=fopen(ifile,"r"); if(f){ int c,k=0; while((c=fgetc(f))!=EOF&&k<N){ if(c=='+')a[k++]=1; else if(c=='-')a[k++]=-1;} fclose(f); if(k==N)loaded=1; } }
    if(loaded){ int kf = (p==0)?0:(3+2*p); for(int t=0;t<kf;t++){ int j=rnd(N); a[j]=-a[j]; } }
    else for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    recompute();
    ts(20000,4000,5,15);
    memcpy(pop[p],a,sizeof(a)); popE[p]=E;
    fprintf(stderr,"init %d E=%ld\n",p,popE[p]);
  }
  int worst=0; for(int p=1;p<P;p++) if(popE[p]>popE[worst]) worst=p;
  static int child[N];
  while(now()-t0<tlimit){
    int p1=rnd(P),p2=rnd(P);
    /* tournament of 2 */
    for(int t=0;t<2;t++){ int c=rnd(P); if(popE[c]<popE[p1])p1=c; }
    for(int t=0;t<2;t++){ int c=rnd(P); if(popE[c]<popE[p2])p2=c; }
    /* uniform crossover */
    for(int i=0;i<N;i++) child[i]= (xr()&1)? pop[p1][i] : pop[p2][i];
    memcpy(a,child,sizeof(a)); recompute();
    ts(childIt,childStag,5,15);
    long ce=E;
    /* insert if better than worst and unique */
    if(ce<popE[worst]){
      int dup=0;
      for(int p=0;p<P;p++) if(popE[p]==ce && memcmp(pop[p],a,sizeof(a))==0){dup=1;break;}
      if(!dup){ memcpy(pop[worst],a,sizeof(a)); popE[worst]=ce;
        worst=0; for(int p=1;p<P;p++) if(popE[p]>popE[worst]) worst=p; }
    }
    if((iters&8191)==0 && now()-t0>tlimit) break;
  }
  /* final polish on best */
  memcpy(a,besta,sizeof(a)); recompute();
  while(now()-t0<tlimit) ts(200000,20000,5,15);
  fprintf(stderr,"final E=%ld iters=%ld\n",bestE,iters);
  saveBest();
  return 0;
}
