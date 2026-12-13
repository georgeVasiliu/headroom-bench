#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178

static int a[N];
static int C[N];      /* C[k], k=1..N-1 */
static long E;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void fullC(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; }
}

static void saveBest(const int *b, long e, const char *out){
  FILE *f=fopen(out,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(b[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  unsigned long long seed = strtoull(argv[1],0,10);
  double tlimit = atof(argv[2]);
  const char *out = argv[3];
  int tb = argc>4?atoi(argv[4]):10;   /* tenure base */
  int tr = argc>5?atoi(argv[5]):10;   /* tenure random range */
  rs = seed*2862933555777941757ULL + 3037000493ULL; if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<20;i++) xr();

  int bestA[N]; long bestE = 1000000000L;
  /* seed best from file if exists */
  FILE *fin=fopen(out,"r");
  if(fin){
    char buf[1024]; int n=0;
    if(fgets(buf,sizeof buf,fin)){
      for(char*p=buf;*p;p++){ if(*p=='+'){bestA[n++]=1;} else if(*p=='-'){bestA[n++]=-1;} }
    }
    fclose(fin);
    if(n==N){ memcpy(a,bestA,sizeof a); fullC(); bestE=E; }
  }

  clock_t t0=clock();
  long totalIter=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>=tlimit) break;
    /* random init */
    for(int i=0;i<N;i++) a[i] = (rnd(2))?1:-1;
    fullC();
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long it=0;
    long lastImp=0;
    int maxNoImp = 60*N;
    while(1){
      /* evaluate all flips */
      long bd = 1L<<60; int bp=-1; int ties=0;
      for(int p=0;p<N;p++){
        int ap=a[p];
        long dE=0;
        for(int k=1;k<N;k++){
          int s=0;
          if(p-k>=0) s+=a[p-k];
          if(p+k<N) s+=a[p+k];
          if(s){ int d=-2*ap*s; dE += 2L*C[k]*d + (long)d*d; }
        }
        int isTabu = (tabu[p]>it);
        if(isTabu && (E+dE)>=bestE) continue;   /* no aspiration gain */
        if(dE<bd){ bd=dE; bp=p; ties=1; }
        else if(dE==bd){ ties++; if(rnd(ties)==0) bp=p; }
      }
      if(bp<0){
        /* all tabu: pick random */
        bp = rnd(N);
        int ap=a[bp]; long dE=0;
        for(int k=1;k<N;k++){ int s=0; if(bp-k>=0)s+=a[bp-k]; if(bp+k<N)s+=a[bp+k]; if(s){int d=-2*ap*s; dE+=2L*C[k]*d+(long)d*d;} }
        bd=dE;
      }
      /* apply flip at bp */
      {
        int p=bp, ap=a[p];
        for(int k=1;k<N;k++){ int s=0; if(p-k>=0)s+=a[p-k]; if(p+k<N)s+=a[p+k]; if(s) C[k]+= -2*ap*s; }
        a[p]=-ap; E+=bd;
        tabu[p]= (int)(it + tb + rnd(tr+1));
      }
      it++; totalIter++;
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest(bestA,bestE,out); lastImp=it;
        fprintf(stderr,"E=%ld it=%ld total=%ld t=%.1f\n",bestE,it,totalIter,(double)(clock()-t0)/CLOCKS_PER_SEC);
      }
      if(it-lastImp>maxNoImp) break;
      if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
    }
  }
  fprintf(stderr,"BEST %ld totalIter=%ld\n",bestE,totalIter);
  printf("%ld\n",bestE);
  return 0;
}
