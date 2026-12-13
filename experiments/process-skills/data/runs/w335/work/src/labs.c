#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define W (3*N)
static int Ap[W];          /* offset N: Ap[N+i] = a_i */
static int C[N];
static long long E;
static int D[N];
static int tabu[N];
#define a(i) Ap[N+(i)]

static uint64_t st;
static inline uint32_t rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return (uint32_t)(st>>32); }

static void computeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a(i)*a(i+k); C[k]=c; }
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}

static void computeD(void){
  for(int j=0;j<N;j++){
    int t=0,q=0;
    for(int k=1;k<N;k++){ int u=Ap[N+j-k]+Ap[N+j+k]; t+=C[k]*u; q+=u*u; }
    D[j]= -4*a(j)*t + 4*q;
  }
}

static void save(const char*path,long long e){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(a(i)>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  double tlimit = argc>2?atof(argv[2]):10.0;
  int tenureBase = argc>3?atoi(argv[3]):10;
  st = seed*2654435761u+1; if(!st) st=88172645463325252ull;
  clock_t t0=clock();
  long long bestE=1LL<<60; int bestseq[N];
  long long iters=0;
  int restart=0;
  while(1){
    /* random start */
    for(int i=0;i<W;i++) Ap[i]=0;
    for(int i=0;i<N;i++){ a(i)= (rnd()&1)?1:-1; }
    computeC(); computeD();
    memset(tabu,0,sizeof(tabu));
    int stall=0;
    long long curE=E;
    long long iter=0;
    int bestLocal=curE; int localseq[N]; for(int i=0;i<N;i++) localseq[i]=a(i);
    while(stall< 20000){
      if((iter&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) goto done; }
      /* pick best non-tabu */
      int bj=-1,bd=1<<30;
      for(int j=0;j<N;j++){ if(tabu[j]<=iter && D[j]<bd){ bd=D[j]; bj=j; } }
      if(bj<0){ /* all tabu: pick best overall */
        bd=1<<30; for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
      }
      /* flip bj */
      int s=-2*a(bj);
      for(int k=1;k<N;k++){ C[k] += s*(Ap[N+bj-k]+Ap[N+bj+k]); }
      curE += D[bj];
      a(bj) = -a(bj);
      int ten = tenureBase/2 + (int)(rnd()%tenureBase) + 1;
      tabu[bj] = iter + ten;
      computeD();
      iter++; iters++;
      if(curE<bestLocal){ bestLocal=curE; for(int i=0;i<N;i++) localseq[i]=a(i); stall=0; }
      else stall++;
    }
    if(bestLocal<bestE){
      bestE=bestLocal;
      for(int i=0;i<N;i++) bestseq[i]=localseq[i];
      for(int i=0;i<N;i++) a(i)=localseq[i];
      save("/work/best.txt",bestE);
      fprintf(stderr,"new best E=%lld score=%lld  (iter %lld)\n",bestE,15842000000LL/bestE,iters);
    }
    restart++;
  }
done:
  if(bestE< (1LL<<60)){
    for(int i=0;i<N;i++) a(i)=bestseq[i];
    save("/work/best.txt",bestE);
  }
  fprintf(stderr,"done bestE=%lld score=%lld iters=%lld restarts=%d\n",bestE,15842000000LL/bestE,iters,restart);
  return 0;
}
