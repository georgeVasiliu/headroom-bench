#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define MAXN 220
static int n = 178;
static short a[MAXN];
static short z[3*MAXN];
static short C[MAXN];

static short bestA[MAXN];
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
  const short *p1=z+n+j+1;
  const short *p2=z+n+j-1;
  const short *ck=C+1;
  int s1=0,s2=0;
  for(int k=1;k<n;k++){
    int t=(*p1++)+(*p2--);
    s1+=t*t;
    s2+=t*(*ck++);
  }
  return 4*(s1-aj*s2);
}
static inline void applyFlip(int j){
  const int aj=a[j];
  const short *p1=z+n+j+1;
  const short *p2=z+n+j-1;
  short *ck=C+1;
  for(int k=1;k<n;k++){
    int t=(*p1++)+(*p2--);
    *ck=(short)((*ck)-2*aj*t); ck++;
  }
  a[j]=(short)-aj;
  z[n+j]=(short)-aj;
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

static void tabuRun(int maxNoImp, int tenLo, int tenHi){
  rebuild();
  int E=energy();
  for(int i=0;i<n;i++) tabuUntil[i]=0;
  int noimp=0;
  int span = tenHi-tenLo+1;
  for(int iter=1;;iter++){
    int bestd=INT_MAX, bestj=-1;
    for(int j=0;j<n;j++){
      int d=deltaE(j);
      if(tabuUntil[j] > iter && E+d >= bestE) continue;
      if(d<bestd || (d==bestd && (rnd()&1))){ bestd=d; bestj=j; }
    }
    if(bestj<0){
      for(int j=0;j<n;j++){ int d=deltaE(j); if(d<bestd){bestd=d;bestj=j;} }
    }
    applyFlip(bestj);
    E+=bestd;
    tabuUntil[bestj]=iter + tenLo + (int)(rnd()%(unsigned)span);
    if(E<bestE){ bestE=E; memcpy(bestA,a,n*sizeof(short)); saveBest(); noimp=0; }
    else if(++noimp>maxNoImp){ totalIter+=iter; break; }
  }
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10)*2654435761ULL+12345ULL : 88172645463325252ULL;
  bestfile = argc>3? argv[3] : "/work/best.txt";
  if(rs==0) rs=1;
  int tenLo = argc>4? atoi(argv[4]) : 5;
  int tenHi = argc>5? atoi(argv[5]) : 12;
  int noImpFac = argc>6? atoi(argv[6]) : 20; n = argc>7? atoi(argv[7]) : 178;
  bestE = INT_MAX;
  double t0=now();
  int maxNoImp = noImpFac*n;
  long long restarts=0;
  while(now()-t0 < timelimit){
    for(int i=0;i<n;i++) a[i]= (short)((rnd()&1)?1:-1);
    a[0]=1;
    tabuRun(maxNoImp,tenLo,tenHi);
    restarts++;
  }
  fprintf(stderr,"bestE=%d restarts=%lld iter=%lld time=%.2f rate=%.0f/s\n",bestE,restarts,totalIter,now()-t0,totalIter/(now()-t0));
  return 0;
}
