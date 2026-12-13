// LABS search: n=178, minimise sum of squared aperiodic autocorrelations.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 178
#endif
static int a[N];
static int C[N];
static int dlt[N];
static long long E;
static uint64_t rs = 88172645463325252ULL;
static inline uint32_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return (uint32_t)(rs>>32); }
static inline double rndd(void){ return (rnd()>>8) * (1.0/16777216.0); }

static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s += a[i]*a[i+k]; C[k]=s; }
  long long e=0; for(int k=1;k<N;k++) e += (long long)C[k]*C[k]; E=e;
}

static inline int flipdelta(int i){
  const int nai = -2*a[i];
  int dE=0;
  int m=N-1-i, l=i;
  int km = m<l?m:l;
  for(int k=1;k<=km;k++){
    int d = nai*(a[i+k]+a[i-k]);
    dE += d*(2*C[k]+d);
  }
  if(m>l){ for(int k=l+1;k<=m;k++){ int d=nai*a[i+k]; dE += d*(2*C[k]+d);} }
  else if(l>m){ for(int k=m+1;k<=l;k++){ int d=nai*a[i-k]; dE += d*(2*C[k]+d);} }
  return dE;
}

static inline int flipdelta_p(int i,int p){
  const int nai = -2*a[i];
  int dE=0;
  int m=N-1-i, l=i;
  int km = m<l?m:l;
  for(int k=1;k<=km;k++){
    int d = nai*(a[i+k]+a[i-k]);
    int c=C[k], t=c+d;
    if(p==2) dE += d*(2*c+d);
    else { long long c2=(long long)c*c, t2=(long long)t*t; dE += (int)(t2*t2 - c2*c2); }
  }
  if(m>l){ for(int k=l+1;k<=m;k++){ int d=nai*a[i+k]; int c=C[k],t=c+d; if(p==2) dE+=d*(2*c+d); else { long long c2=(long long)c*c,t2=(long long)t*t; dE+=(int)(t2*t2-c2*c2);} } }
  else if(l>m){ for(int k=m+1;k<=l;k++){ int d=nai*a[i-k]; int c=C[k],t=c+d; if(p==2) dE+=d*(2*c+d); else { long long c2=(long long)c*c,t2=(long long)t*t; dE+=(int)(t2*t2-c2*c2);} } }
  return dE;
}

static inline void applyflip(int i){
  const int nai=-2*a[i];
  int m=N-1-i,l=i,km=m<l?m:l;
  for(int k=1;k<=km;k++) C[k] += nai*(a[i+k]+a[i-k]);
  if(m>l){ for(int k=l+1;k<=m;k++) C[k] += nai*a[i+k]; }
  else if(l>m){ for(int k=m+1;k<=l;k++) C[k] += nai*a[i-k]; }
  a[i] = -a[i];
}

// apply two flips i,j (i<j): compute combined delta correctly by applying sequentially
static long long bestE;
static int besta[N];
static const char *outfile;

static void savebest(void){
  if(E < bestE){
    bestE = E;
    memcpy(besta,a,sizeof(a));
    FILE *f=fopen(outfile,"w");
    if(f){ for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
  }
}

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void randomize(void){ for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; recompute(); }

int main(int argc,char**argv){
  int mode = atoi(argv[1]);
  rs = strtoull(argv[2],0,10)*2654435761ULL + 12345ULL;
  if(!rs) rs=1;
  double tlimit = atof(argv[3]);
  int tlo = atoi(argv[4]);
  int thi = atoi(argv[5]);
  outfile = argv[6];
  long long stag = (argc>7)? atoll(argv[7]) : 200000;
  const char *initf = (argc>8)? argv[8] : 0;
  int perturb = (argc>9)? atoi(argv[9]) : 0;
  if(initf && strcmp(initf,"none")){
    FILE*f=fopen(initf,"r"); int i=0,c;
    while((c=fgetc(f))!=EOF && i<N){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; }
    fclose(f);
    while(i<N) a[i++]=1;
  } else randomize();
  if(mode==9){ // self test
    recompute();
    for(int trial=0;trial<50;trial++){
      int i=rnd()%N;
      long long E0=E;
      int d=flipdelta(i);
      applyflip(i);
      long long Et=0; for(int k=1;k<N;k++){ int c=0; for(int x=0;x+k<N;x++) c+=a[x]*a[x+k]; if(c!=C[k]){printf("C mismatch k=%d\n",k);return 1;} Et+=(long long)c*c; }
      if(Et!=E0+d){ printf("delta mismatch i=%d d=%d actual=%lld\n",i,d,Et-E0); return 1; }
      E=Et;
    }
    printf("selftest OK\n"); return 0;
  }
  bestE = (long long)1<<62;
  double t0=now();
  recompute();
  savebest();
  static int tabu[N];
  for(int i=0;i<N;i++) tabu[i]=0;
  long long iter=0, lastimp=0; double nextprint=0; long long bestF=((long long)1<<62);
  int nb = N; // neighbourhood size
  int idx[N]; for(int i=0;i<N;i++) idx[i]=i;
  if(mode==5){ // tabu on p-norm objective, track true E
    int p = (argc>10)? atoi(argv[10]) : 4;
    long long F=0; for(int k=1;k<N;k++){ long long c2=(long long)C[k]*C[k]; F += c2*c2; }
    while(1){
      int bj=-1; long long bd=(long long)1<<62; int cnt=0;
      for(int j=0;j<N;j++){
        int d=flipdelta_p(j,p);
        dlt[j]=d;
        if(tabu[j]<=iter || F+d<bestF){
          if(d<bd){ bd=d; bj=j; cnt=1; }
          else if(d==bd){ cnt++; if((rnd()%(unsigned)cnt)==0) bj=j; }
        }
      }
      if(bj<0){ bd=(long long)1<<62; for(int j=0;j<N;j++){ if(dlt[j]<bd){bd=dlt[j];bj=j;} } }
      applyflip(bj);
      F += bd;
      tabu[bj] = (int)(iter + tlo + (int)(rnd()%(unsigned)(thi-tlo+1)));
      iter++;
      if(F<bestF){
        bestF=F;
        long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
        E=e; savebest();
        lastimp=iter;
      }
      if(iter-lastimp>stag){
        if(perturb>0 && bestE<((long long)1<<60)){
          memcpy(a,besta,sizeof(a));
          int k2 = 2 + (int)(rnd()%(unsigned)perturb);
          for(int t=0;t<k2;t++){ int i2=rnd()%N; a[i2]=-a[i2]; }
          recompute();
        } else { randomize(); }
        F=0; for(int k=1;k<N;k++){ long long c2=(long long)C[k]*C[k]; F+=c2*c2; }
        bestF=F;
        for(int i=0;i<N;i++) tabu[i]=0;
        lastimp=iter;
      }
      if((iter&255)==0){
        double el=now()-t0;
        if(el>tlimit) break;
        if(el>nextprint){ fprintf(stderr,"t=%.0f it=%lld bestE=%lld\n",el,iter,bestE); nextprint=el+2.0; }
      }
    }
    fprintf(stderr,"iters=%lld best=%lld\n",iter,bestE);
    printf("%lld\n",bestE);
    return 0;
  }
  if(mode==3){ // extremal optimization
    double tau = (argc>10)? atof(argv[10]) : 1.4;
    double cw[N+1]; double acc=0;
    for(int r=1;r<=N;r++){ acc += pow((double)r,-tau); cw[r]=acc; }
    for(int r=1;r<=N;r++) cw[r]/=acc;
    int ord[N];
    while(1){
      for(int j=0;j<N;j++) dlt[j]=flipdelta(j);
      // selection sort ord by dlt descending
      for(int j=0;j<N;j++) ord[j]=j;
      for(int j=0;j<N-1;j++){
        int bj=j;
        for(int k=j+1;k<N;k++) if(dlt[ord[k]]>dlt[ord[bj]]) bj=k;
        int tmp=ord[j]; ord[j]=ord[bj]; ord[bj]=tmp;
      }
      double u=rndd(); int lo=1,hi=N;
      while(lo<hi){ int mid=(lo+hi)>>1; if(cw[mid]<u) lo=mid+1; else hi=mid; }
      int i=ord[lo-1];
      int d=dlt[i];
      applyflip(i); E+=d;
      iter++;
      if(E<bestE){ savebest(); lastimp=iter; }
      if(iter-lastimp>stag){
        if(perturb>0 && bestE<((long long)1<<60)){
          memcpy(a,besta,sizeof(a));
          int k = 2 + (int)(rnd()%(unsigned)perturb);
          for(int t=0;t<k;t++){ int i2=rnd()%N; a[i2]=-a[i2]; }
          recompute(); savebest();
        } else { randomize(); savebest(); }
        lastimp=iter;
      }
      if((iter&255)==0){
        double el=now()-t0;
        if(el>tlimit) break;
        if(el>nextprint){ fprintf(stderr,"t=%.0f it=%lld best=%lld\n",el,iter,bestE); nextprint=el+2.0; }
      }
    }
    fprintf(stderr,"iters=%lld best=%lld\n",iter,bestE);
    printf("%lld\n",bestE);
    return 0;
  }
  if(mode==2){ // pair-flip: i and N-1-i together, plus two centres
    // build index list: for i<N/2 the pair; centres handled as singles
    nb = N/2 + 2;
    for(int i=0;i<N/2;i++) idx[i]=i;
    idx[N/2]=N/2; idx[N/2+1]=N/2+1;
  }
  while(1){
    int bj=-1; long long bd=(long long)1<<62; int cnt=0;
    for(int t=0;t<nb;t++){
      int j=idx[t]; int d;
      if(mode==2 && t<N/2){ int j2=N-1-j; int d1=flipdelta(j); applyflip(j); int d2=flipdelta(j2); applyflip(j); d=d1+d2; }
      else d=flipdelta(j);
      dlt[t]=d;
      if(tabu[j]<=iter || E+d<bestE){
        if(d<bd){ bd=d; bj=t; cnt=1; }
        else if(d==bd){ cnt++; if((rnd()%(unsigned)cnt)==0) bj=t; }
      }
    }
    if(bj<0){ bd=(long long)1<<62; for(int t=0;t<nb;t++){ if(dlt[t]<bd){bd=dlt[t];bj=t;} } }
    int j=idx[bj];
    if(mode==2 && bj<N/2){
      applyflip(j); applyflip(N-1-j);
    } else applyflip(j);
    E += bd;
    tabu[j] = (int)(iter + tlo + (int)(rnd()%(unsigned)(thi-tlo+1)));
    iter++;
    if(E<bestE){ savebest(); lastimp=iter; }
    if(iter-lastimp>stag){
      if(perturb>0 && bestE<((long long)1<<60)){
        memcpy(a,besta,sizeof(a));
        int k = 2 + (int)(rnd()%(unsigned)perturb);
        for(int t=0;t<k;t++){ int i2=rnd()%N; a[i2]=-a[i2]; }
        recompute(); savebest();
      } else { randomize(); savebest(); }
      for(int i=0;i<N;i++) tabu[i]=0;
      lastimp=iter;
    }
    if((iter&255)==0){
      double el=now()-t0;
      if(el>tlimit) break;
      if(el>nextprint){ fprintf(stderr,"t=%.0f it=%lld best=%lld\n",el,iter,bestE); nextprint=el+2.0; }
    }
  }
  fprintf(stderr,"iters=%lld best=%lld\n",iter,bestE);
  printf("%lld\n",bestE);
  return 0;
}
