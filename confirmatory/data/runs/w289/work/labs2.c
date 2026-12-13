#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <sys/time.h>

#define MAXN 256

static int n, mode;
static int a[MAXN];
static int C[MAXN];
static int T[MAXN];
static int D[MAXN];
static long long E, bestE;
static int bestA[MAXN];
static int tabuUntil[MAXN];

static double t0, timelimit;
static double now(void){ struct timeval tv; gettimeofday(&tv,0); return tv.tv_sec+1e-6*tv.tv_usec; }
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void computeC(void){
  E=0;
  for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
}

static void computeD_full(void){
  /* D[j] = -4 a_j P_j + 4(n-1) + 8 T_j ; T maintained separately */
  int base = 4*(n-1);
  for(int j=0;j<n;j++){
    int s=0;
    const int* restrict cp=C; const int* restrict ap=a;
    for(int i=0;i<j;i++) s += cp[j-i]*ap[i];
    for(int i=j+1;i<n;i++) s += cp[i-j]*ap[i];
    D[j] = -4*a[j]*s + base + 8*T[j];
  }
}

static void computeT(void){
  for(int j=0;j<n;j++){ int t=0; int lim = j < n-1-j ? j : n-1-j; for(int k=1;k<=lim;k++) t+=a[j-k]*a[j+k]; T[j]=t; }
}

/* skew mode: moves flip positions p and n-1-p */
static void computeD_skew(void){
  for(int m=0;m<n/2;m++){
    int p=m, q=n-1-m; int ap=a[p], aq=a[q];
    long long d=0;
    for(int k=1;k<n;k++){
      int s1=0,s2=0,i;
      i=p-k; if(i>=0) s1+=a[i];
      i=p+k; if(i<n) s1+=a[i];
      i=q-k; if(i>=0) s2+=a[i];
      i=q+k; if(i<n) s2+=a[i];
      int dk=-2*(ap*s1+aq*s2);
      if(dk) d += 2*(long long)C[k]*dk + (long long)dk*dk;
    }
    D[m]=(int)d; /* may overflow int? use long long array instead */
  }
}

static long long Dsk[MAXN];

static void computeD_skewL(void){
  for(int m=0;m<n/2;m++){
    int p=m, q=n-1-m; int ap=a[p], aq=a[q];
    long long d=0;
    for(int k=1;k<n;k++){
      int s1=0,s2=0,i;
      i=p-k; if(i>=0) s1+=a[i];
      i=p+k; if(i<n) s1+=a[i];
      i=q-k; if(i>=0) s2+=a[i];
      i=q+k; if(i<n) s2+=a[i];
      int dk=-2*(ap*s1+aq*s2);
      if(k==q-p) dk += 4*ap*aq;
      if(dk) d += 2*(long long)C[k]*dk + (long long)dk*dk;
    }
    Dsk[m]=d;
  }
}

static void updateC_T_flip(int p){
  int ap=a[p];
  for(int k=1;k<n;k++){
    int s=0,i;
    i=p-k; if(i>=0) s+=a[i];
    i=p+k; if(i<n) s+=a[i];
    if(s) C[k] += -2*ap*s;
  }
  a[p]=-ap;
  /* update T */
  int lo = (p-(n-1)+1)/2; if(lo<0) lo=0; /* ceil((p-n+1)/2) */
  /* use exact: j >= (p-n+1)/2 */
  lo = (p-(n-1)+1)/2;
  if(lo<0) lo=0;
  int hi = (p+n-1)/2; if(hi>n-1) hi=n-1;
  for(int j=lo;j<=hi;j++){
    if(j==p) continue;
    int idx = 2*j-p;
    if(idx<0||idx>=n) continue;
    T[j] += -2*ap*a[idx];
  }
}

static void fillRandom(void){
  if(mode==0){ for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1; }
  else { for(int i=0;i<n/2;i++) a[i]=(xr()&1)?1:-1;
         for(int i=0;i<n/2;i++) a[n-1-i]= ((i&1)?-a[i]:a[i]); }
}

static void saveBest(const char* path){
  FILE* f=fopen(path,"w");
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  n=atoi(argv[1]); mode=atoi(argv[2]); timelimit=atof(argv[3]); rs=strtoull(argv[4],0,10);
  int tmin=atoi(argv[5]), tspan=atoi(argv[6]);
  long long stallLimit=atoll(argv[7]);
  const char* out = argc>8? argv[8] : "best.txt";
  int pert = argc>9? atoi(argv[9]) : 0; /* perturbation flips on restart */
  bestE=LLONG_MAX;
  t0=now();
  long long totalIter=0; int restarts=0; double lastReport=0;
  int usePert=0;
  while(1){
    if(now()-t0>timelimit) break;
    if(usePert && bestE<LLONG_MAX){
      memcpy(a,bestA,sizeof(int)*n);
      for(int i=0;i<pert;i++){ int p=(int)(xr()%n); a[p]=-a[p]; }
      if(mode==1){ /* re-impose skew symmetry */ for(int i=0;i<n/2;i++) a[n-1-i]=((i&1)?-a[i]:a[i]); }
    } else fillRandom();
    computeC();
    if(mode==0) computeT();
    for(int m=0;m<n;m++) tabuUntil[m]=0;
    long long iter=0, stall=0;
    while(1){
      if((iter&255)==0){ double t=now(); if(t-t0>timelimit) break;
        if(t-lastReport>2.0){ lastReport=t; fprintf(stderr,"t=%.1f best=%lld iter/s=%.0f restarts=%d\n",t-t0,bestE,(double)totalIter/(t-t0),restarts);} }
      int bestm=-1; long long bestD=LLONG_MAX;
      if(mode==0){
        computeD_full();
        for(int m=0;m<n;m++){
          long long d=D[m];
          if(tabuUntil[m]<=iter || E+d<bestE){ if(d<bestD||(d==bestD&&(xr()&1))){bestD=d;bestm=m;} }
        }
        if(bestm<0){ bestm=(int)(xr()%n); bestD=D[bestm]; }
        updateC_T_flip(bestm);
        { long long e2=0; for(int k=1;k<n;k++) e2+=(long long)C[k]*C[k]; E=e2; }
      } else {
        computeD_skewL();
        int nm=n/2;
        for(int m=0;m<nm;m++){
          long long d=Dsk[m];
          if(tabuUntil[m]<=iter || E+d<bestE){ if(d<bestD||(d==bestD&&(xr()&1))){bestD=d;bestm=m;} }
        }
        if(bestm<0){ bestm=(int)(xr()%nm); bestD=Dsk[bestm]; }
        int p=bestm, q=n-1-bestm;
        updateC_T_flip(p);
        updateC_T_flip(q);
        { long long e2=0; for(int k=1;k<n;k++) e2+=(long long)C[k]*C[k]; E=e2; }
      }
      tabuUntil[bestm]=iter+tmin+(int)(xr()%tspan);
      iter++; totalIter++;
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*n); saveBest(out); stall=0; usePert=1; }
      else stall++;
      if(stall>stallLimit) break;
    }
    restarts++;
  }
  fprintf(stderr,"DONE best=%lld iters=%lld restarts=%d\n",bestE,totalIter,restarts);
  printf("%lld\n",bestE);
  return 0;
}
