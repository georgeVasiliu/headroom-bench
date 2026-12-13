#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
static int n;
static signed char a[N];
static int C[N];
static signed char b[3*N+10];
static int tabu[N];

static inline uint64_t rnd(uint64_t *s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; *s=x; return x; }

static void recomputeC(){
  memset(b,0,sizeof b);
  for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; C[k]=s; }
}
static int energy(){ int E=0; for(int k=1;k<n;k++) E+=C[k]*C[k]; return E; }

static void printseq(FILE*f){
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f);
}

int main(int argc,char**argv){
  uint64_t seed = argc>1?strtoull(argv[1],0,10):12345;
  long iters = argc>2?atol(argv[2]):1000000;
  int tt = argc>3?atoi(argv[3]):12;
  int restart = argc>4?atoi(argv[4]):5000;
  const char*outf = argc>5?argv[5]:"best.txt";
  const char*seedf = argc>6?argv[6]:"";
  n=N;
  uint64_t s = seed*0x9E3779B97F4A7C15ULL + 1;
  if(s==0) s=1;
  if(seedf[0]){
    FILE*f=fopen(seedf,"r"); if(f){ int c,i=0; while((c=fgetc(f))!=EOF && i<n){ if(c=='+'){a[i++]=1;} else if(c=='-'){a[i++]=-1;} } fclose(f); if(i<n){for(;i<n;i++)a[i]=1;} }
    else { for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1; }
  } else { for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1; }
  recomputeC();
  int E=energy();
  int bestE=E; signed char besta[N]; memcpy(besta,a,n);
  memset(tabu,0,sizeof tabu);
  long lastimp=0;
  int *delta = malloc(sizeof(int)*N);
  for(long it=0; it<iters; it++){
    int aj = a[0];
    // compute deltas
    int bestd=1<<30, bestj=-1;
    for(int j=0;j<n;j++){
      int ajj=a[j];
      int base = n+j;
      int d=0;
      const signed char*bp=b;
      for(int k=1;k<n;k++){
        int t = bp[base+k]+bp[base-k];
        int nk = C[k] - 2*ajj*t;
        d += nk*nk - C[k]*C[k];
      }
      delta[j]=d;
      int allowed = (tabu[j]<=it);
      if(allowed || E+d<bestE){ if(d<bestd){bestd=d;bestj=j;} }
    }
    if(bestj<0){ // all tabu
      bestd=1<<30;
      for(int j=0;j<n;j++) if(delta[j]<bestd){bestd=delta[j];bestj=j;}
    }
    int j=bestj;
    // apply
    int ajj=a[j], base=n+j;
    for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; C[k]-=2*ajj*t; }
    a[j]=-ajj; b[base]=-ajj;
    E+=bestd;
    tabu[j]=it+tt+ (int)(rnd(&s)%3);
    if(E<bestE){ bestE=E; memcpy(besta,a,n); lastimp=it;
      FILE*f=fopen(outf,"w"); if(f){ printseq(f); fclose(f);} 
      fprintf(stderr,"it=%ld E=%d\n",it,bestE);
    }
    if(it-lastimp>restart){
      // perturb from best
      memcpy(a,besta,n);
      for(int i=0;i<n;i++) b[n+i]=a[i];
      int fl = 1+(int)(rnd(&s)% (n/8+1));
      for(int q=0;q<fl;q++){ int p=(int)(rnd(&s)%n); a[p]=-a[p]; b[n+p]=a[p]; }
      recomputeC(); E=energy(); lastimp=it;
      memset(tabu,0,sizeof tabu);
    }
  }
  printf("BEST %d\n",bestE);
  return 0;
}
