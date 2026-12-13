#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <sys/time.h>

#define MAXN 256

static int n, np, nmoves;
static int a[MAXN];
static int C[MAXN];
static long long E, bestE;
static int bestA[MAXN];
static int moveP[MAXN][2];
static int tabuUntil[MAXN];

static double t0;
static double timelimit;

static double now(void){ struct timeval tv; gettimeofday(&tv,0); return tv.tv_sec+1e-6*tv.tv_usec; }

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void computeC(void){
  E=0;
  for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
}

static inline long long moveDelta(int m){
  long long d=0;
  int p0=moveP[m][0], p1=moveP[m][1];
  int ap=a[p0];
  if(p1<0){
    for(int k=1;k<n;k++){
      int s=0,i;
      i=p0-k; if(i>=0) s+=a[i];
      i=p0+k; if(i<n) s+=a[i];
      if(s){ int dk=-2*ap*s; d += 2*(long long)C[k]*dk + (long long)dk*dk; }
    }
  } else {
    int aq=a[p1];
    for(int k=1;k<n;k++){
      int s1=0,s2=0,i;
      i=p0-k; if(i>=0) s1+=a[i];
      i=p0+k; if(i<n) s1+=a[i];
      i=p1-k; if(i>=0) s2+=a[i];
      i=p1+k; if(i<n) s2+=a[i];
      int dk=-2*(ap*s1+aq*s2);
      if(dk) d += 2*(long long)C[k]*dk + (long long)dk*dk;
    }
  }
  return d;
}

static inline void applyMove(int m, long long d){
  int p0=moveP[m][0], p1=moveP[m][1];
  int ap=a[p0];
  if(p1<0){
    for(int k=1;k<n;k++){
      int s=0,i;
      i=p0-k; if(i>=0) s+=a[i];
      i=p0+k; if(i<n) s+=a[i];
      if(s) C[k] += -2*ap*s;
    }
    a[p0]=-ap;
  } else {
    int aq=a[p1];
    for(int k=1;k<n;k++){
      int s1=0,s2=0,i;
      i=p0-k; if(i>=0) s1+=a[i];
      i=p0+k; if(i<n) s1+=a[i];
      i=p1-k; if(i>=0) s2+=a[i];
      i=p1+k; if(i<n) s2+=a[i];
      int dk=-2*(ap*s1+aq*s2);
      if(dk) C[k]+=dk;
    }
    a[p0]=-ap; a[p1]=-aq;
  }
  E += d;
}

static void saveBest(const char* path){
  FILE* f=fopen(path,"w");
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static void setMode(int mode){
  if(mode==0){ np=1; nmoves=n; for(int m=0;m<n;m++){ moveP[m][0]=m; moveP[m][1]=-1; } }
  else { np=2; nmoves=n/2; for(int m=0;m<n/2;m++){ moveP[m][0]=m; moveP[m][1]=n-1-m; } }
}

static void fillRandom(void){
  if(np==1){ for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1; }
  else { for(int i=0;i<n/2;i++) a[i]=(xr()&1)?1:-1;
         for(int i=0;i<n/2;i++) a[n-1-i]= ((i&1)?-a[i]:a[i]); }
}

int main(int argc,char**argv){
  n=atoi(argv[1]); int mode=atoi(argv[2]); timelimit=atof(argv[3]); rs=strtoull(argv[4],0,10);
  int tmin=atoi(argv[5]), tspan=atoi(argv[6]);
  double restartFrac=atof(argv[7]);
  const char* out = argc>8? argv[8] : "best.txt";
  setMode(mode);
  bestE=LLONG_MAX;
  t0=now();
  long long totalIter=0;
  int restarts=0;
  double lastReport=0;
  while(1){
    double tn=now(); if(tn-t0>timelimit) break;
    fillRandom();
    computeC();
    for(int m=0;m<nmoves;m++) tabuUntil[m]=0;
    long long iter=0;
    long long stallLimit = (long long)(restartFrac*n);
    long long stall=0;
    while(1){
      if((iter&1023)==0){ double t=now(); if(t-t0>timelimit) break; if(t-lastReport>1.0){ lastReport=t; fprintf(stderr,"t=%.1f E=%lld best=%lld restarts=%d\n",t-t0,E,bestE,restarts);} }
      long long bestD=LLONG_MAX; int bestm=-1;
      for(int m=0;m<nmoves;m++){
        long long d=moveDelta(m);
        int allowed = (tabuUntil[m]<=iter) || (E+d<bestE);
        if(allowed){
          if(d<bestD || (d==bestD && (xr()&1))){ bestD=d; bestm=m; }
        }
      }
      if(bestm<0){ bestm=(int)(xr()%nmoves); bestD=moveDelta(bestm); }
      applyMove(bestm,bestD);
      tabuUntil[bestm]=iter + tmin + (int)(xr()%tspan);
      iter++; totalIter++;
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*n); saveBest(out); stall=0; }
      else stall++;
      if(stall>stallLimit) break;
    }
    restarts++;
  }
  fprintf(stderr,"DONE best=%lld iters=%lld restarts=%d\n",bestE,totalIter,restarts);
  printf("%lld\n",bestE);
  return 0;
}
