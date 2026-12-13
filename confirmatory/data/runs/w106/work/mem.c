#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifndef N
#define N 178
#endif
#define MAXN 200
static int n=N;
static signed char a[MAXN]; static int C[MAXN]; static signed char b[3*MAXN+10];
static inline uint64_t rnd(uint64_t *s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; *s=x; return x; }
static inline uint32_t rndn(uint64_t *s,uint32_t m){ return (uint32_t)((rnd(s)>>33)%m); }
static void recomputeC(){ memset(b,0,sizeof b); for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static int energy(){ int E=0; for(int k=1;k<n;k++) E+=C[k]*C[k]; return E; }
/* steepest descent in place, returns final energy */
static int descend(){
  int E=energy();
  for(;;){
    int bd=1<<30,bj=-1;
    for(int j=0;j<n;j++){ int aj=a[j],base=n+j,dd=0;
      for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; int nk=C[k]-2*aj*t; dd+=nk*nk-C[k]*C[k]; }
      if(dd<bd){bd=dd;bj=j;} }
    if(bd>=0) break;
    int aj=a[bj],base=n+bj;
    for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; C[k]-=2*aj*t; }
    a[bj]=-aj; b[base]=-aj; E+=bd;
  }
  return E;
}
#define MAXP 256
static signed char pop[MAXP][MAXN]; static int popE[MAXP]; static int P=64;
static signed char best[MAXN]; static int bestE=1<<30;
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w"); if(!f)return; for(int i=0;i<n;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int cmpint(const void*x,const void*y){ int a=*(int*)x,b=*(int*)y; return (a>b)-(a<b); }
int main(int argc,char**argv){
  uint64_t s = argc>1?strtoull(argv[1],0,10):1; if(!s)s=1;
  double tlim = argc>2?atof(argv[2]):10.0;
  P = argc>3?atoi(argv[3]):64;
  const char*outf = argc>4?argv[4]:"mem_best.txt";
  const char*seedf = argc>5?argv[5]:"";
  clock_t t0=clock();
  /* init population */
  for(int p=0;p<P;p++){
    for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1;
    recomputeC(); popE[p]=descend(); memcpy(pop[p],a,n);
    if(popE[p]<bestE){bestE=popE[p];memcpy(best,a,n);savebest(outf);}
  }
  if(seedf[0]){ FILE*f=fopen(seedf,"r"); if(f){ int c,i=0; while((c=fgetc(f))!=EOF&&i<n){ if(c=='+')a[i++]=1; else if(c=='-')a[i++]=-1;} fclose(f);
      if(i==n){ recomputeC(); int E=descend(); if(E<bestE){bestE=E;memcpy(best,a,n);savebest(outf);} 
        /* insert into pop: replace worst */
        int w=0; for(int p=1;p<P;p++) if(popE[p]>popE[w]) w=p; if(E<popE[w]){popE[w]=E;memcpy(pop[w],a,n);} } } }
  long gen=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC < tlim){
    /* tournament select two parents */
    int i1=rndn(&s,P), i2=rndn(&s,P);
    /* uniform crossover */
    int cutmask = rndn(&s,2);
    for(int i=0;i<n;i++){
      if(cutmask){ a[i]=pop[i1][i]; }
      else { a[i] = (rnd(&s)&1)? pop[i1][i] : pop[i2][i]; }
    }
    /* sometimes mutate a bit */
    if(rndn(&s,4)==0){ int q=1+rndn(&s,3); for(int t=0;t<q;t++){ int j=rndn(&s,n); a[j]=-a[j]; } }
    recomputeC(); int E=descend();
    gen++;
    if(E<bestE){ bestE=E; memcpy(best,a,n); savebest(outf); fprintf(stderr,"gen=%ld E=%d\n",gen,bestE); }
    /* replace worst if better */
    int w=0; for(int p=1;p<P;p++) if(popE[p]>popE[w]) w=p;
    if(E<popE[w]){ popE[w]=E; memcpy(pop[w],a,n); }
  }
  printf("BEST %d gen=%ld\n",bestE,gen);
  return 0;
}
