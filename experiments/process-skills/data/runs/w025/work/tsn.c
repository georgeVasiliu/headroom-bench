#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef NN
#define NN 178
#endif
#define N NN
static signed char a[N];
static int C[N];
static long long E;
static signed char besta[N];
static long long bestE;
static int tabu[N];
static const char *out;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned)m); }

static void compute_all(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static void save_best(void){
  FILE*f=fopen(out,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static inline long long delta(int i){
  long long de=0; int ai=a[i];
  int kmax = i>N-1-i? i : N-1-i;
  for(int k=1;k<=kmax;k++){
    int d=0;
    if(i+k<N) d-=2*ai*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*ai;
    int nv=C[k]+d;
    de += (long long)nv*nv-(long long)C[k]*C[k];
  }
  return de;
}
static inline void do_flip(int i){
  int ai=a[i];
  int kmax = i>N-1-i? i : N-1-i;
  for(int k=1;k<=kmax;k++){
    int d=0;
    if(i+k<N) d-=2*ai*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*ai;
    C[k]+=d;
  }
  a[i]=(signed char)(-ai);
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}

int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  long long total=argc>2?atoll(argv[2]):2000000;
  int tmin=argc>3?atoi(argv[3]):8;
  int tmax=argc>4?atoi(argv[4]):20;
  out=argc>5?argv[5]:"tb.txt";
  rs=0x9E3779B97F4A7C15ULL^(unsigned long long)(seed*6364136223846793005ULL+1442695040888963407ULL);
  for(int i=0;i<50;i++) xr();
  bestE=1LL<<60;
  FILE*f=fopen(out,"r");
  if(f){ int cnt=0,ch; signed char tmp[N];
    while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<N) tmp[cnt]=(ch=='+')?1:-1; cnt++; } }
    fclose(f);
    if(cnt==N){ memcpy(a,tmp,N); compute_all(); if(E<bestE){bestE=E; memcpy(besta,a,N);} }
  }
  long long done=0; int run=0;
  while(done<total){
    if(run==0 || bestE>=(1LL<<60)){
      for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    } else {
      memcpy(a,besta,N);
      int k=6+rndi(12);
      for(int j=0;j<k;j++) a[rndi(N)]=(signed char)-a[rndi(N)];
    }
    compute_all();
    memset(tabu,0,sizeof(tabu));
    long long it=0, lastimp=0;
    long long runlen = total-done;
    if(runlen>400000) runlen=400000;
    while(it<runlen){
      long long bde=1LL<<60; int bi=-1;
      for(int i=0;i<N;i++){
        long long de=delta(i);
        if(tabu[i]>it && E+de>=bestE) continue;
        if(de<bde){ bde=de; bi=i; }
      }
      if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
      do_flip(bi);
      tabu[bi]= (int)(it + tmin + rndi(tmax-tmin+1));
      it++; done++;
      if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(); lastimp=it; }
      if(it-lastimp>60000){
        memcpy(a,besta,N); compute_all(); memset(tabu,0,sizeof(tabu)); lastimp=it;
        int k=4+rndi(10); for(int j=0;j<k;j++){int p=rndi(N); a[p]=(signed char)-a[p];} compute_all();
      }
    }
    run++;
  }
  printf("%lld\n",bestE);
  save_best();
  return 0;
}
