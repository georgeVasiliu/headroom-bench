#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#define N 178
#define NS 177
static unsigned long long rs=12345;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static clock_t t0; static double elapsed(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static long long iters=0;
static double T1,T2;
/* ---------- generic energy machinery for length n ---------- */
static int n; static int16_t a[N]; static int32_t C[N]; static int16_t A[3*N]; static int E;
static void compute(void){ E=0; for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<n;i++) A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<n;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<n;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
/* ---------- global best 178 ---------- */
static int gbest=INT_MAX; static int16_t gbesta[N];
static void savebest(void){ FILE*f=fopen("/work/solution.txt","w"); for(int i=0;i<N;i++) fputc(gbesta[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  FILE*g=fopen("/work/bestE.txt","w"); fprintf(g,"%d\n",gbest); fclose(g); }
/* conversion of current length-n (n=176 or 177) sequence s into 178 by inserting 1 or 2 elements */
static int16_t src[N]; static int srclen;
static void tryconvert(void){
  /* insert (N - srclen) elements, brute force positions/signs for 1 or 2 insertions */
  int add=N-srclen;
  if(add==1){
    int b[N];
    for(int p=0;p<=srclen;p++) for(int sg=0;sg<2;sg++){
      for(int i=0;i<p;i++)b[i]=src[i]; b[p]=sg?1:-1; for(int i=p;i<srclen;i++)b[i+1]=src[i];
      int e=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=b[i]*b[i+k];e+=c*c;}
      if(e<gbest){gbest=e; for(int i=0;i<N;i++) gbesta[i]=b[i]; savebest(); }
    }
  } else { /* add==2: insert 2 elements; use greedy: insert best one first then other */
    int b[N]; int m=srclen;
    /* build length m+1 candidates */
    static int c1[N][N]; static int c1n;
    c1n=0; int bestc=-1,bc=INT_MAX;
    for(int p=0;p<=m;p++) for(int sg=0;sg<2;sg++){
      for(int i=0;i<p;i++)b[i]=src[i]; b[p]=sg?1:-1; for(int i=p;i<m;i++)b[i+1]=src[i];
      int e=0; for(int k=1;k<m+1;k++){int c=0;for(int i=0;i+k<m+1;i++)c+=b[i]*b[i+k];e+=c*c;}
      if(e<bc){bc=e; memcpy(c1[0],b,sizeof(int)*N); bestc=0;}
    }
    (void)c1n;(void)bestc;
    /* now insert into c1[0] */
    int mm=m+1; int bb[N]; int be=INT_MAX;
    for(int p=0;p<=mm;p++) for(int sg=0;sg<2;sg++){
      for(int i=0;i<p;i++)bb[i]=c1[0][i]; bb[p]=sg?1:-1; for(int i=p;i<mm;i++)bb[i+1]=c1[0][i];
      int e=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=bb[i]*bb[i+k];e+=c*c;}
      if(e<be){be=e; memcpy(b,bb,sizeof(bb));}
    }
    if(be<gbest){gbest=be; for(int i=0;i<N;i++) gbesta[i]=b[i]; savebest(); }
  }
}
/* ---------- skew tabu search over length n (odd), moves = mirrored pairs ---------- */
static int tabu[N];
static int skbest=INT_MAX;
static void skew_tabu(long long maxit,int tlo,int thi,long long stall){
  int h=n/2; /* pairs (j,n-1-j) j<h; middle index h free */
  for(int i=0;i<n;i++) tabu[i]=0;
  int rbest=E; static int16_t rb[N]; memcpy(rb,a,sizeof(a));
  long long since=0;
  for(long long iter=1;iter<=maxit;iter++){
    iters++;
    int bm=-1,bd=INT_MAX,bj2=-1;
    for(int j=0;j<h;j++){
      int jj=n-1-j;
      int d1=deltaE(j); doflip(j); int d2=deltaE(jj); doflip(jj); doflip(jj); doflip(j);
      int dE=d1+d2;
      if(tabu[j]>iter && !(E+dE<skbest)) continue;
      if(dE<bd){bd=dE;bm=j;bj2=jj;} else if(dE==bd&&(rnd()&1)){bm=j;bj2=jj;}
    }
    if(bm<0) break;
    doflip(bm); doflip(bj2);
    tabu[bm]=tabu[bj2]=(int)(iter&0x3fffffff)+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
    if(E<skbest){ skbest=E; memcpy(src,a,sizeof(int16_t)*n); srclen=n; tryconvert(); }
    if(E<rbest){ rbest=E; memcpy(rb,a,sizeof(int16_t)*n); since=0; } else since++;
    if(since>stall){
      memcpy(a,rb,sizeof(int16_t)*n); compute();
      int kicks=1+(int)(rnd()%6u); for(int t=0;t<kicks;t++){int j=rnd()%(unsigned)h; doflip(j); doflip(n-1-j);}
      for(int i=0;i<n;i++) tabu[i]=0; rbest=E; memcpy(rb,a,sizeof(int16_t)*n); since=0;
    }
    if((iter&255)==0 && elapsed()>T1) break;
  }
}

/* ---------- full-space memetic ---------- */
#define POP 10
typedef struct { int16_t s[N]; int E; } Ind;
static Ind pop[POP];
static void full_compute(void){ n=N; compute(); }
static int full_tabu(long long maxit,int tlo,int thi,long long stall){
  for(int i=0;i<N;i++) tabu[i]=0;
  int best=E; static int16_t lb[N]; memcpy(lb,a,sizeof(int16_t)*N);
  long long since=0;
  for(long long iter=1;iter<=maxit;iter++){
    iters++;
    int bj=-1,bd=INT_MAX;
    for(int j=0;j<N;j++){ int dE=deltaE(j); if(tabu[j]>iter && !(E+dE<best)) continue; if(dE<bd){bd=dE;bj=j;} else if(dE==bd&&(rnd()&1))bj=j; }
    doflip(bj); tabu[bj]=(int)(iter&0x3fffffff)+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
    if(E<best){best=E; memcpy(lb,a,sizeof(int16_t)*N); since=0;} else since++;
    if(E<gbest){gbest=E; memcpy(gbesta,a,sizeof(int16_t)*N); savebest();}
    if(since>stall){ memcpy(a,lb,sizeof(int16_t)*N); full_compute(); int kicks=1+(int)(rnd()%6u); for(int t=0;t<kicks;t++) doflip(rnd()%N); for(int i=0;i<N;i++)tabu[i]=0; best=E; memcpy(lb,a,sizeof(int16_t)*N); since=0; }
    if((iter&255)==0 && elapsed()>T1+T2) break;
  }
  memcpy(a,lb,sizeof(int16_t)*N); full_compute();
  return best;
}

int main(int argc,char**argv){
  long long seed=atoll(argv[1]); T1=atof(argv[2]); T2=atof(argv[3]);
  int tlo=atoi(argv[4]),thi=atoi(argv[5]); long long stall=atoll(argv[6]);
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL; for(int i=0;i<100;i++)rnd();
  t0=clock();
  /* read current best 178 as fallback */
  { FILE*f=fopen("/work/solution.txt","r"); if(f){ char buf[4096]; if(fscanf(f,"%4095s",buf)==1){ int m=strlen(buf); if(m==N){ for(int i=0;i<N;i++) gbesta[i]=buf[i]=='+'?1:-1; gbest=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=gbesta[i]*gbesta[i+k];gbest+=c*c;} } } fclose(f);} }
  fprintf(stderr,"start gbest=%d\n",gbest);
  /* phase 1: skew search at n=177 */
  while(elapsed()<T1){
    n=NS;
    int h=n/2;
    for(int j=0;j<h;j++){ a[j]=(rnd()&1)?1:-1; a[n-1-j]=((j&1)?-1:1)*a[j]; }
    a[h]=(rnd()&1)?1:-1;
    compute();
    skew_tabu(3000000,tlo,thi,stall);
  }
  fprintf(stderr,"phase1 done skbest=%d gbest=%d t=%.1f\n",skbest,gbest,elapsed());
  /* phase 2: full space memetic seeded with best */
  n=N;
  memcpy(a,gbesta,sizeof(int16_t)*N); full_compute(); memcpy(pop[0].s,a,sizeof(int16_t)*N); pop[0].E=E;
  for(int p=1;p<POP;p++){
    if(p<4){ /* perturbed copy of best */
      memcpy(a,gbesta,sizeof(int16_t)*N); int k=5+ (int)(rnd()%40u); for(int t=0;t<k;t++) a[rnd()%N]=-a[rnd()%N];
      full_compute();
    } else { for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; full_compute(); }
    full_tabu(20000,tlo,thi,stall); memcpy(pop[p].s,a,sizeof(int16_t)*N); pop[p].E=E;
  }
  fprintf(stderr,"phase2 init gbest=%d t=%.1f\n",gbest,elapsed());
  long long gen=0;
  while(elapsed()<T1+T2){
    gen++;
    int p1=rnd()%POP,p2=rnd()%POP; if(p1==p2)p2=(p2+1)%POP;
    static int16_t child[N];
    for(int i=0;i<N;i++) child[i]=(rnd()&1)?pop[p1].s[i]:pop[p2].s[i];
    if((rnd()%100)<60){ int nm=1+(int)(rnd()%4u); for(int t=0;t<nm;t++){int j=rnd()%N; child[j]=-child[j];} }
    memcpy(a,child,sizeof(int16_t)*N); full_compute();
    full_tabu(20000,tlo,thi,stall);
    int worst=0; for(int p=1;p<POP;p++) if(pop[p].E>pop[worst].E) worst=p;
    if(E<pop[worst].E){ memcpy(pop[worst].s,a,sizeof(int16_t)*N); pop[worst].E=E; }
    if((gen&7)==0) fprintf(stderr,"gen=%lld gbest=%d t=%.1f\n",gen,gbest,elapsed());
  }
  fprintf(stderr,"FINAL gbest=%d iters=%lld t=%.1f\n",gbest,iters,elapsed());
  return 0;
}
