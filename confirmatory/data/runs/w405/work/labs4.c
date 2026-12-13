#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#include <math.h>

#define NMAX 260
static int n = 178;
static int a[NMAX];
static long long C[NMAX];      /* C[k], k=0..n-1 (C0=n) */
static long long U[2*NMAX];    /* U[S], S=0..2n-2 */
static long long R[NMAX];      /* R[p] */
static long long delta[NMAX];
static long long E;
static long long bestE;
static int bestSeq[NMAX];
static int tabu[NMAX];

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr() % (uint64_t)m); }

static void recompute_all(void){
  C[0]=n;
  for(int k=1;k<n;k++){ long long c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; }
  for(int S=0;S<=2*n-2;S++){
     long long u=0; int lo = S-n+1; if(lo<0) lo=0; int hi = S<n? S : n-1;
     for(int j=lo;j<=hi;j++) u += a[j]*a[S-j];
     U[S]=u;
  }
  for(int p=0;p<n;p++){
     long long r=0;
     for(int k=1;k<n;k++){ if(p+k<n) r+=C[k]*a[p+k]; if(p-k>=0) r+=C[k]*a[p-k]; }
     R[p]=r;
  }
  E=0; for(int k=1;k<n;k++) E+=C[k]*C[k];
  for(int p=0;p<n;p++) delta[p] = -4LL*a[p]*R[p] + 4LL*n - 8 + 4*U[2*p];
}

/* apply flip of bit q with incremental updates */
static void flip_update(int q){
  int aq=a[q];
  long long s[NMAX];
  s[0]=0;
  for(int k=1;k<n;k++){ long long t=0; if(q+k<n) t+=a[q+k]; if(q-k>=0) t+=a[q-k]; s[k]=t; }
  /* R for p != q, using old C,U,a */
  for(int p=0;p<n;p++){
     if(p==q) continue;
     int k = p>q ? p-q : q-p;
     R[p] = R[p] - 4LL*aq*C[k] - 2LL*aq*U[p+q] + 4LL*a[p] + 4LL*s[k];
  }
  R[q] = R[q] - 2LL*aq*(n-2+U[2*q]);
  for(int k=1;k<n;k++) C[k] -= 2LL*aq*s[k];
  for(int S=0;S<=2*n-2;S++){
     if(S==2*q) continue;
     int j=S-q;
     if(j>=0 && j<n) U[S] -= 4LL*aq*a[j];
  }
  a[q]=-aq;
  for(int p=0;p<n;p++) delta[p] = -4LL*a[p]*R[p] + 4LL*n - 8 + 4*U[2*p];
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}


static long long lam[NMAX];
static int ord[NMAX];
static double cw[NMAX];
static int cmp(const void*A,const void*B){
  int x=*(const int*)A, y=*(const int*)B;
  if(lam[x]!=lam[y]) return lam[x]>lam[y]? -1: 1;
  return x-y;
}
static void greedy(void){ /* steepest descent polish; returns improved E */
  for(;;){
     int bi=-1; long long bd=0;
     for(int i=0;i<n;i++) if(delta[i]<bd){ bd=delta[i]; bi=i; }
     if(bi<0) break;
     long long oldE=E; flip_update(bi); E=oldE+bd;
  }
}
int main(int argc,char**argv){
  double seconds = argc>1? atof(argv[1]):10.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*6364136223846793005ULL + 1442695040888963407ULL;
  const char*out = argc>3? argv[3]:"best.txt";
  int noImpParam = argc>4? atoi(argv[4]) : 200000;
  double tau = argc>5? atof(argv[5]) : 1.4;
  int maxPert = argc>6? atoi(argv[6]) : 10;
  if(argc>7) n = atoi(argv[7]);
  bestE = 1LL<<60;
  FILE*f=fopen(out,"r");
  if(f){ char buf[NMAX+10]; if(fscanf(f,"%s",buf)==1 && (int)strlen(buf)==n){ for(int i=0;i<n;i++) a[i]= buf[i]=='+'?1:-1; recompute_all(); if(E<bestE){bestE=E; memcpy(bestSeq,a,sizeof(int)*n);} } fclose(f);}
  cw[0]=0; for(int k=1;k<=n;k++) cw[k]=cw[k-1]+pow((double)k,-tau);
  clock_t t0=clock();
  long long steps=0, restarts=0;
  while( (double)(clock()-t0)/CLOCKS_PER_SEC < seconds ){
     restarts++;
     if(bestE < (1LL<<60) && (xr()&1)) {
        memcpy(a,bestSeq,sizeof(int)*n);
        int k = 1 + rnd(maxPert + 1);
        for(int j=0;j<k;j++){ int p=rnd(n); a[p]=-a[p]; }
     } else {
        for(int i=0;i<n;i++) a[i]= (xr()&1)?1:-1;
     }
     recompute_all();
     long long runBest=E; long long lastImp=0;
     for(long long it=1;;it++){
        for(int i=0;i<n;i++){ lam[i]= (long long)a[i]*R[i]; ord[i]=i; }
        qsort(ord,n,sizeof(int),cmp);
        double u = (double)(xr()>>11)/9007199254740992.0 * cw[n];
        int lo=1, hi=n;
        while(lo<hi){ int mid=(lo+hi)>>1; if(cw[mid]<u) lo=mid+1; else hi=mid; }
        int p = ord[lo-1];
        long long oldE=E; flip_update(p); E=oldE+delta[p];
        steps++;
        if(E<runBest){
           runBest=E; lastImp=it;
           if(E<bestE){
              /* polish */
              int sv[NMAX]; memcpy(sv,a,sizeof(int)*n);
              greedy();
              if(E<bestE){ bestE=E; memcpy(bestSeq,a,sizeof(int)*n); save(out);
                 fprintf(stderr,"E=%lld step=%lld restart=%lld t=%.1f\n",bestE,it,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC); }
              if(E<runBest) runBest=E;
              if(!(E<bestE)){ /* restore if polish was not good enough: keep polished anyway */ }
           }
        }
        if(it-lastImp>noImpParam) break;
     }
  }
  fprintf(stderr,"steps=%lld restarts=%lld bestE=%lld\n",steps,restarts,bestE);
  if(bestE < (1LL<<60)){ memcpy(a,bestSeq,sizeof(int)*n); save(out); }
  return 0;
}
