#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int Ld[N+1], off[N+1];
static int *y, *suf;
static long long dl[N+1];
static long long Ecur, Ebest;
static int divs[N+1][40], ndiv[N+1];
static int bestx[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static void setup(void){
  off[0]=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=off[d-1]+Ld[d]+1; }
  int tot=off[N]+2;
  y=malloc(sizeof(int)*tot); suf=malloc(sizeof(int)*tot);
  memset(y,0,sizeof(int)*tot); memset(suf,0,sizeof(int)*tot);
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d; }
}
static void recompute(void){
  long long E=0;
  for(int d=1;d<=N;d++){
    int L=Ld[d]; int *yd=y+off[d], *sd=suf+off[d];
    int t=0;
    for(int k=1;k<=L;k++){ t+=x[d*k]; yd[k]=t; }
    long long s=0;
    for(int k=L;k>=1;k--){ s+=yd[k]; sd[k]=(int)s; }
    for(int k=1;k<=L;k++) E+=(long long)yd[k]*yd[k];
  }
  Ecur=E;
  for(int i=1;i<=N;i++){
    long long di=-2LL*x[i], s=0;
    for(int e=0;e<ndiv[i];e++){
      int d=divs[i][e]; int k0=i/d; int L=Ld[d];
      s += 2*di*(long long)suf[off[d]+k0] + 4LL*(L-k0+1);
    }
    dl[i]=s;
  }
}
static void flip(int i){
  int dv=-2*x[i];
  x[i]=-x[i];
  for(int e=0;e<ndiv[i];e++){
    int d=divs[i][e]; int k0=i/d; int L=Ld[d];
    int *yd=y+off[d]; int *sd=suf+off[d];
    Ecur += 2LL*dv*sd[k0] + 4LL*(L-k0+1);
    for(int m=k0;m<=L;m++){ yd[m]+=dv; sd[m]+=dv*(L-m+1); }
    for(int m=1;m<k0;m++) sd[m]+= dv*(L-k0+1);
  }
  for(int e=0;e<ndiv[i];e++){
    int d=divs[i][e]; int k0=i/d; int L=Ld[d];
    for(int k=1;k<=L;k++){
      int j=d*k;
      if(j==i) continue;
      long long dj=-2LL*x[j];
      int mm = k>k0?k:k0;
      dl[j] += 2*dj*dv*(long long)(L-mm+1);
    }
  }
  // exact recompute of dl[i]
  long long di=-2LL*x[i], s=0;
  for(int e=0;e<ndiv[i];e++){
    int d=divs[i][e]; int k0=i/d; int L=Ld[d];
    s += 2*di*(long long)suf[off[d]+k0] + 4LL*(L-k0+1);
  }
  dl[i]=s;
}
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recordbest(void){ if(Ecur<Ebest){ Ebest=Ecur; memcpy(bestx,x,sizeof(x)); } }

static int descend(int sidewaylimit){
  int steps=0, side=0;
  while(1){
    long long mn=dl[1]; int besti=1;
    for(int i=2;i<=N;i++) if(dl[i]<mn){mn=dl[i];besti=i;}
    if(mn<0){ flip(besti); steps++; side=0; }
    else if(mn==0 && side<sidewaylimit){
      // random zero-delta flip
      int c=0,ch=-1;
      for(int i=1;i<=N;i++) if(dl[i]==0){ c++; if(rndi(c)==0) ch=i; }
      if(ch<0) break;
      flip(ch); steps++; side++;
    } else break;
  }
  return steps;
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  int mode = argc>2? atoi(argv[2]) : 0;
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  const char*outf = argc>4? argv[4] : "best.txt";
  rs = seed*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd();
  setup();
  clock_t t0=clock();
  Ebest=1LL<<60;
  // initial random
  for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
  recompute();
  recordbest();
  long long iters=0, descents=0;
  if(mode==0){
    // iterated local search
    int K=6;
    while(1){
      if((iters&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break; }
      int s=descend(3);
      recordbest();
      descents++;
      // perturb from current
      for(int k=0;k<K;k++) flip(1+rndi(N));
      iters++;
    }
  } else if(mode==1){
    // ILS with restarts from best and variable K
    while(1){
      if((iters&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break; }
      int K=1+rndi(12);
      memcpy(x,bestx,sizeof(x)); recompute();
      for(int k=0;k<K;k++) flip(1+rndi(N));
      descend(3);
      recordbest();
      iters++;
    }
  } else {
    // SA
    double T=2000.0;
    while(1){
      if((iters&1023)==0){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        T = 3000.0*exp(-el*3.0/tlimit)+2.0;
      }
      int i=1+rndi(N);
      long long dv=dl[i];
      if(dv<=0 || (double)(rnd()>>11)/9007199254740992.0 < exp(-(double)dv/T)){
        flip(i); recordbest();
      }
      iters++;
    }
  }
  savebest(outf);
  printf("mode=%d Ebest=%lld iters=%lld descents=%lld time=%.2f\n",mode,Ebest,iters,descents,(double)(clock()-t0)/CLOCKS_PER_SEC);
  // verify
  long long E=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=(long long)t*t; } }
  printf("recomputed E=%lld  (saved from bestx)\n",E);
  FILE*f=fopen(outf,"r"); char buf[1000]; fgets(buf,1000,f); fclose(f);
  E=0; for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+= (buf[i-1]=='+'?1:-1); E+=(long long)t*t; } }
  printf("file E=%lld\n",E);
  return 0;
}
