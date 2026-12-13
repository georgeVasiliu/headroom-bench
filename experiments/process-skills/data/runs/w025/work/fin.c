#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 178
#define C4 (4*(N-1))
static signed char a[N];
static int C[N];
static long long E;
static signed char besta[N];
static long long bestE;
static int tabu[N];
static long long *hist;
static const char *out;
static int loaded=0;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned)m); }
static void compute_all(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static void save_best(void){ FILE*f=fopen(out,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static inline long long flip_delta(int i){
  long long de=0; int ai=a[i]; int kmax=i>N-1-i?i:N-1-i;
  for(int k=1;k<=kmax;k++){
    int d=0;
    if(i+k<N) d-=2*ai*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*ai;
    int nv=C[k]+d; de += (long long)nv*nv-(long long)C[k]*C[k];
  }
  return de;
}
static inline void do_flip(int i){
  int ai=a[i]; int kmax=i>N-1-i?i:N-1-i;
  for(int k=1;k<=kmax;k++){
    int d=0;
    if(i+k<N) d-=2*ai*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*ai;
    C[k]+=d;
  }
  a[i]=(signed char)(-ai);
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}
static void deltas(long long *de){
  for(int i=0;i<N;i++){
    int L = i<N-1-i? i : N-1-i;
    int r=0,s=0;
    for(int m=1;m<=L;m++){ int am=a[i+m], bm=a[i-m]; r+=C[m]*(am+bm); s+=am*bm; }
    for(int m=L+1;m<=i;m++) r+=C[m]*a[i-m];
    for(int m=L+1;m<=N-1-i;m++) r+=C[m]*a[i+m];
    de[i] = (long long)(-4*a[i]*r + 8*s) + C4;
  }
}
static inline void upd_best(void){ if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(); } }
static void perturb(int k){ memcpy(a,besta,N); for(int j=0;j<k;j++){int p=rndi(N); a[p]=(signed char)-a[p];} compute_all(); }

int main(int argc,char**argv){
  /* usage: fin mode seed total p1 p2 out */
  const char *mode=argv[1];
  long long seed=atoll(argv[2]);
  long long total=atoll(argv[3]);
  int p1=atoi(argv[4]);
  int p2=atoi(argv[5]);
  out=argv[6];
  rs=0x9E3779B97F4A7C15ULL^(unsigned long long)(seed*6364136223846793005ULL+1442695040888963407ULL);
  for(int i=0;i<50;i++) xr();
  bestE=1LL<<60;
  { FILE*f=fopen(out,"r");
    if(f){ int cnt=0,ch; signed char tmp[N];
      while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<N) tmp[cnt]=(ch=='+')?1:-1; cnt++; } }
      fclose(f); if(cnt==N){ memcpy(a,tmp,N); compute_all(); if(E<bestE){bestE=E; memcpy(besta,a,N); loaded=1;} } } }
  long long de[N];
  int L=p1;
  hist=malloc(sizeof(long long)*L);
  long long done=0; int run=0;
  while(done<total){
    if(run==0 && !loaded) for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    else if(run==0) memcpy(a,besta,N);
    else perturb(p1>0? (3+rndi(10)) : 5);
    if(run==0&&!loaded) compute_all();
    if(strcmp(mode,"lahc")==0){
      for(int i=0;i<L;i++) hist[i]=E;
      long long runlen=total-done;
      for(long long t=0;t<runlen;t++){
        int v=(int)(t%L);
        int i=rndi(N);
        long long d=flip_delta(i);
        if(E+d<=hist[v] || d<=0) do_flip(i);
        upd_best();
        hist[v]=E;
        done++;
      }
    } else {
      memset(tabu,0,sizeof(tabu));
      long long it=0,lastimp=0;
      long long runlen=total-done; if(runlen>4000000) runlen=4000000;
      while(it<runlen){
        deltas(de);
        long long bde=1LL<<60; int bi=-1;
        for(int i=0;i<N;i++){
          if(tabu[i]>it && E+de[i]>=bestE) continue;
          if(de[i]<bde){ bde=de[i]; bi=i; }
        }
        if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
        do_flip(bi);
        tabu[bi]=(int)(it+p1+rndi(p2-p1+1));
        it++; done++; lastimp++;
        upd_best();
        if(lastimp>250000){ perturb(3+rndi(8)); memset(tabu,0,sizeof(tabu)); lastimp=0; }
      }
    }
    run++;
    fprintf(stderr,"run %d bestE=%lld\n",run,bestE);
  }
  printf("%lld\n",bestE); save_best(); return 0;
}
