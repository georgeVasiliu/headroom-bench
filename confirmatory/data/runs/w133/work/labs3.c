#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define H 89            /* free variables: indices 0..88 */
#define PAIR(i) (N-1-(i))

static int a[N], C[N], S[N], delta[N], tabu[H];
static long E;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long)s*s;}
  for(int j=0;j<N;j++){int m=(j<N-1-j)?j:N-1-j;int s=0;for(int k=1;k<=m;k++)s+=a[j+k]*a[j-k];S[j]=s;}
}

static inline int singleDelta(int j){
  int T=0; const int *aj=a+j;
  for(int k=1;k<N-j;k++) T+=C[k]*aj[k];
  for(int k=1;k<=j;k++) T+=C[k]*aj[-k];
  return -4*a[j]*T+4*(N-1)+8*S[j];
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

static long bestE;
static int besta[N];
static char outfile[256]="best.txt";
static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* set a from free bits */
static void setFromFree(const int *fr){
  for(int i=0;i<H;i++){ a[i]=fr[i]; a[PAIR(i)] = ((i&1)?1:-1)*fr[i]; }
}

static int tlo=5, thi=15, stagMul=200;

/* one TS run; a must be set & recomputed */
static void tsRun(long *iterp, double t0, double tlimit){
  long it=0, lastImp=0;
  long stag=(long)stagMul*H;
  for(int i=0;i<H;i++) tabu[i]=0;
  while(it<stag){
    it++; (*iterp)++;
    /* evaluate all pair moves */
    int bd=1<<30, bi=-1;
    for(int i=0;i<H;i++){
      int d=singleDelta(i);
      int j=PAIR(i);
      doFlip(i);
      int d2=singleDelta(j);
      doFlip(i);            /* undo */
      int tot=d+d2;
      if(tabu[i]>it && !(E+tot<bestE)) continue;
      if(tot<bd){bd=tot;bi=i;}
    }
    if(bi<0){ /* all tabu */
      for(int i=0;i<H;i++){
        int d=singleDelta(i); int j=PAIR(i);
        doFlip(i); int d2=singleDelta(j); doFlip(i);
        if(d+d2<bd){bd=d+d2;bi=i;}
      }
    }
    doFlip(bi); doFlip(PAIR(bi));
    tabu[bi]=it+tlo+rnd(thi-tlo+1);
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); saveBest(); lastImp=it;
      fprintf(stderr,"E=%ld t=%.2f it=%ld\n",bestE,now()-t0,it); }
    if(it-lastImp>stag) break;
    if((it&255)==0 && now()-t0>tlimit) return;
  }
}

int main(int argc,char**argv){
  double tlimit=(argc>1)?atof(argv[1]):30.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs=(argc>3)?strtoull(argv[3],0,10):88172645463325252ULL;
  if(argc>4) tlo=atoi(argv[4]);
  if(argc>5) thi=atoi(argv[5]);
  if(argc>6) stagMul=atoi(argv[6]);
  if(!rs) rs=12345;
  for(int i=0;i<20;i++) xr();
  double t0=now();
  bestE=1L<<60;
  long totalIter=0;
  int fr[H];
  for(int i=0;i<H;i++) fr[i]=(xr()&1)?1:-1;
  setFromFree(fr); recompute();
  tsRun(&totalIter,t0,tlimit);
  while(now()-t0<tlimit){
    /* restart from best with kicks */
    if(bestE<(1L<<59)){
      memcpy(a,besta,sizeof(a));
      int k=2+rnd(6);
      for(int i=0;i<k;i++){ int p=rnd(H); a[p]=-a[p]; a[PAIR(p)]=-a[PAIR(p)]; }
      /* renormalize: keep first H as free (consistent by construction) */
      recompute();
    } else {
      for(int i=0;i<H;i++) fr[i]=(xr()&1)?1:-1;
      setFromFree(fr); recompute();
    }
    tsRun(&totalIter,t0,tlimit);
  }
  fprintf(stderr,"final E=%ld iters=%ld\n",bestE,totalIter);
  saveBest();
  return 0;
}
