#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int L[N+1], off[N+1];
static int *S;
static int x[N+1];
static int ndiv[N+1];
static int divs[N+1][40];
static long long E;
static long long bestE; static int bestx[N+1];
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void init_tables(void){
  int d,i,total=0;
  for(d=1;d<=N;d++){ L[d]=N/d; off[d]=total; total+=L[d]; }
  S=malloc(sizeof(int)*total);
  for(i=1;i<=N;i++) ndiv[i]=0;
  for(d=1;d<=N;d++) for(i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
}
static long long compute_E(void){
  long long e=0; int d,m,t;
  for(d=1;d<=N;d++){ t=0; int *s=&S[off[d]];
    for(m=1;m<=L[d];m++){ t+=x[m*d]; s[m-1]=t; e+=(long long)t*t; } }
  return e;
}
static inline long long flip(int i){
  int xi=x[i]; long long de=0; int a; int dl=-2*xi;
  for(a=0;a<ndiv[i];a++){
    int d=divs[i][a]; int k=i/d; int *s=&S[off[d]]; int m;
    for(m=k;m<=L[d];m++){ int v=s[m-1]; de += 2*(long long)dl*v + (long long)dl*dl; s[m-1]=v+dl; }
  }
  x[i]=-xi; return de;
}
static void save_best(const char*fn){ FILE*f=fopen(fn,"w"); int i; for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  const char*infn=argv[1]; const char*outfn=argv[2];
  int k=atoi(argv[3]); int sweeps=atoi(argv[4]); rs=atoi(argv[5])*2654435761ULL+99;
  int rounds = argc>6?atoi(argv[6]):0; int kick = argc>7?atoi(argv[7]):0;
  init_tables();
  int i,c;
  if(strcmp(infn,"rand")==0){ for(i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; }
  else { FILE*f=fopen(infn,"r"); i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') x[++i]=1; else if(c=='-') x[++i]=-1; } fclose(f); for(i=i+1;i<=N;i++) x[i]=1; }
  E=compute_E(); bestE=E; memcpy(bestx,x,sizeof(x));
  int sw, rd;
  for(rd=0; rd<=rounds; rd++){
   if(rd>0){
     memcpy(x,bestx,sizeof(x)); E=compute_E();
     int q; for(q=0;q<kick;q++){ int p=1+(int)(rnd64()%(unsigned)N); E+=flip(p); }
   }
   for(sw=0; sw<sweeps; sw++){
    long long before=E;
    int start = (int)(rnd64()%(unsigned)k);
    int lo;
    for(lo=1+start; lo<=N; lo+=k){
      int hi=lo+k-1; if(hi>N) hi=N;
      int kk=hi-lo+1;
      unsigned int lim=1u<<kk;
      long long localbest=E; unsigned int bestmask=0, curmask=0;
      unsigned int g;
      for(g=1;g<lim;g++){
        int b=__builtin_ctz(g);
        E+=flip(lo+b);
        unsigned int mask = g^(g>>1);
        if(E<localbest){ localbest=E; bestmask=mask; }
        curmask=mask;
      }
      /* restore bestmask from curmask */
      int b;
      for(b=0;b<kk;b++){ if(((curmask>>b)&1)!=((bestmask>>b)&1)) E+=flip(lo+b); }
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best(outfn); }
    }
    /* also a pass over the tail-heavy blocks: blocks ending at N */
    if(E<before) { } 
    printf("sweep %d E %lld best %lld\n", sw, E, bestE);
    fflush(stdout);
    if(E>=before) break;
   }
   printf("round %d best %lld\n", rd, bestE); fflush(stdout);
  }
  /* final single flip descent */
  int improved=1;
  while(improved){ improved=0; for(i=1;i<=N;i++){ long long de=flip(i); if(de<0){ E+=de; improved=1; if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));save_best(outfn);} } else flip(i); } }
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best(outfn); }
  save_best(outfn);
  printf("FINAL best %lld score %lld\n", bestE, 1000000000LL/bestE);
  return 0;
}
