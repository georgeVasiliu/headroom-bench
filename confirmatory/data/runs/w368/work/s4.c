#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define MSZ (3*N+8)
#define M (3*N)
static int pa[MSZ], pr[4*N+8], C[N], a[N];
static long long E, delta[N];
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec;}
static void init_from(int *v){
  memset(pa,0,sizeof(pa)); memset(pr,0,sizeof(pr));
  for(int i=0;i<N;i++){ a[i]=v[i]; pa[N+i]=v[i]; pr[M-(N+i)]=v[i]; }
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static inline void compute_deltas(void){
  for(int j=0;j<N;j++){
    int c=N+j;
    const int *x=pr+(M-c+1), *y=pa+(c+1), *cc=C+1;
    int aj2=2*pa[c], s2=0;
    for(int k=0;k<N-1;k++){ int s=x[k]+y[k]; int nc=cc[k]-aj2*s; s2+=nc*nc; }
    delta[j]=s2-E;
  }
}
static inline void flip(int j){
  int c=N+j, aj=pa[c];
  for(int k=1;k<N;k++) C[k]-=2*aj*(pa[c-k]+pa[c+k]);
  E+=delta[j];
  pa[c]=-aj; pr[M-c]=-aj; a[j]=-aj;
}
static long long bestE; static int besta[N];
static const char*bf="best.txt";
static void savebest(void){ FILE*f=fopen(bf,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static void note(void){ if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest(); } }

#define HTBITS 22
#define HTSZ (1u<<HTBITS)
static unsigned long long *ht;
static inline unsigned long long seqhash(void){
  unsigned long long h1=0,h2=0,h3=0;
  for(int i=0;i<N;i++){ int bit = a[i]>0;
    if(i<64) h1 |= (unsigned long long)bit<<i; else if(i<128) h2 |= (unsigned long long)bit<<(i-64); else h3 |= (unsigned long long)bit<<(i-128);}
  unsigned long long h=h1*0x9E3779B97F4A7C15ULL ^ h2*0xC2B2AE3D27D4EB4FULL ^ h3*0x165667B19E3779F9ULL;
  h^=h>>29; h*=0xBF58476D1CE4E5B9ULL; h^=h>>32; return h;
}
static inline int ht_insert(unsigned long long h){
  unsigned idx=(unsigned)(h>>(64-HTBITS));
  for(int probe=0;probe<8;probe++){
    unsigned long long *p=&ht[(idx+probe)&(HTSZ-1)];
    if(*p==h) return 0;
    if(*p==0){ *p=h; return 1; }
  }
  return 1;
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  int mode=atoi(argv[3]);
  int p1=atoi(argv[4]);  /* tabu tenure or k flips */
  int maxiter=atoi(argv[5]);
  for(int i=0;i<100;i++) rnd();
  bestE=1LL<<60;
  double t0=now(); long long tot=0; int restarts=0;
  int tabu[N], v[N];
  if(mode==2){ ht=calloc(HTSZ,sizeof(unsigned long long)); }
  while(now()-t0<tlim){
    if(mode==0){
      for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
      init_from(v);
      for(int i=0;i<N;i++) tabu[i]=0;
      int iter=0;
      while(iter<maxiter && now()-t0<tlim){
        compute_deltas();
        int bj=-1; long long bd=1LL<<62;
        for(int j=0;j<N;j++){ long long d=delta[j];
          if(tabu[j]>iter && E+d>=bestE) continue;
          if(d<bd){bd=d;bj=j;} }
        if(bj<0) for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
        flip(bj); tabu[bj]=iter+p1+(int)(rnd()%(unsigned)p1); iter++; note();
      }
      tot+=iter;
    } else if(mode==1){
      /* ILS: steepest descent from perturbed best */
      if(bestE<(1LL<<59)){ memcpy(v,besta,sizeof(v)); int k=p1; for(int i=0;i<k;i++) v[rnd()%N]*=-1; }
      else for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
      init_from(v);
      int iter=0;
      while(iter<maxiter && now()-t0<tlim){
        compute_deltas();
        int bj=-1; long long bd=-1;
        for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
        if(bj<0) break;
        flip(bj); iter++; note();
      }
      tot+=iter;
    } else {
      /* SAW: steepest descent avoiding visited */
      for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
      init_from(v);
      memset(ht,0,HTSZ*sizeof(unsigned long long));
      ht_insert(seqhash());
      int iter=0;
      while(iter<maxiter && now()-t0<tlim){
        compute_deltas();
        int bj=-1; long long bd=1LL<<62;
        for(int j=0;j<N;j++){ if(delta[j]<bd && (rnd()&0xffffffff)) {} }
        /* choose best among non-visited */
        long long bestd[8]; int bestj[8]; int nb=0;
        for(int j=0;j<N;j++){
          int save=a[j]; a[j]=-save; pa[N+j]=-save;
          unsigned long long h=seqhash();
          a[j]=save; pa[N+j]=save;
          unsigned idx=(unsigned)(h>>(64-HTBITS)); int seen=0;
          for(int pr2=0;pr2<8;pr2++){ unsigned long long x=ht[(idx+pr2)&(HTSZ-1)]; if(x==h){seen=1;break;} if(x==0) break; }
          if(seen) continue;
          if(delta[j]<bd){bd=delta[j];bj=j;}
        }
        if(bj<0) break;
        flip(bj); iter++; note();
        ht_insert(seqhash());
      }
      tot+=iter;
    }
    restarts++;
  }
  printf("mode=%d p=%d BEST %lld restarts=%d iters=%lld t=%.2f\n",mode,p1,bestE,restarts,tot,now()-t0);
  return 0;
}
