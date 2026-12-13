#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define MAXN 200
static int n = 178;
static signed char a[MAXN];
static signed char z[3*MAXN];
static short C[MAXN];
static short tbuf[MAXN];

static signed char bestA[MAXN];
static int bestE;
static const char *bestfile;

static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline double now(void){ struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void rebuild(void){
  memset(z,0,sizeof(z));
  for(int i=0;i<n;i++) z[n+i]=a[i];
  for(int k=1;k<n;k++){
    int s=0;
    for(int i=0;i+k<n;i++) s+=a[i]*a[i+k];
    C[k]=(short)s;
  }
}
static int energy(void){ int e=0; for(int k=1;k<n;k++) e+=(int)C[k]*C[k]; return e; }

static inline int deltaE(int j){
  const int aj=a[j];
  const signed char *zj=z+n+j;
  int s=0;
  for(int k=1;k<n;k++){
    int t=zj[k]+zj[-k];
    s+=t*(t-aj*C[k]);
  }
  return 4*s;
}
static inline void applyFlip(int j){
  const int aj=a[j];
  const signed char *zj=z+n+j;
  for(int k=1;k<n;k++){
    int t=zj[k]+zj[-k];
    C[k]=(short)(C[k]-2*aj*t);
  }
  a[j]=(signed char)-aj;
  z[n+j]=(signed char)-aj;
}

static void saveBest(void){
  FILE *f=fopen(bestfile,"w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static int tabuUntil[MAXN];
static long long totalIter;

/* tabu search run; returns after maxNoImp non-improving iterations */
static void tabuRun(int maxNoImp){
  rebuild();
  int E=energy();
  for(int i=0;i<n;i++) tabuUntil[i]=0;
  int noimp=0;
  int baseTen = 4 + (int)(rnd()% (unsigned)(n/8+1));
  for(int iter=1;;iter++){
    int bestd=INT_MAX, bestj=-1;
    for(int j=0;j<n;j++){
      int d=deltaE(j);
      int isTabu = tabuUntil[j] > iter;
      if(isTabu && E+d >= bestE) continue;
      if(d<bestd){ bestd=d; bestj=j; }
      else if(d==bestd && (rnd()&1)) bestj=j;
    }
    if(bestj<0){
      /* everything tabu: pick best ignoring tabu */
      for(int j=0;j<n;j++){ int d=deltaE(j); if(d<bestd){bestd=d;bestj=j;} }
    }
    applyFlip(bestj);
    E+=bestd;
    tabuUntil[bestj]=iter + baseTen + (int)(rnd()%7);
    if(E<bestE){ bestE=E; memcpy(bestA,a,n); saveBest(); noimp=0; }
    else if(++noimp>maxNoImp) break;
  }
  totalIter+=maxNoImp;
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10)*2654435761ULL+12345ULL : 88172645463325252ULL;
  bestfile = argc>3? argv[3] : "/work/best.txt";
  if(rs==0) rs=1;
  n = argc>4? atoi(argv[4]) : 178;
  bestE = INT_MAX;
  double t0=now();
  int maxNoImp = 20*n;
  long long restarts=0;
  while(now()-t0 < timelimit){
    /* random init, a[0]=+1 wlog */
    for(int i=0;i<n;i++) a[i]= (signed char)((rnd()&1)?1:-1);
    a[0]=1;
    tabuRun(maxNoImp);
    restarts++;
  }
  fprintf(stderr,"bestE=%d restarts=%lld time=%.2f\n",bestE,restarts,now()-t0);
  return 0;
}
