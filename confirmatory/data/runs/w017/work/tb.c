#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define NK (N-1)
#define PAD 16

static int C[NK];
static int8_t fwd[2*N+PAD];   /* fwd[i] = a[i], 0 for i>=N */
static int8_t rev[2*N+PAD];   /* rev[m] = a[N-1-m], 0 for m>=N */
static int E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static int8_t bestA[N];
static int bestE=INT_MAX;
static const char *outfile;

static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=(int)fwd[i]*fwd[i+k]; C[k-1]=s; }
  E=0; for(int k=0;k<NK;k++) E+=C[k]*C[k];
}
static void setseq(const int8_t*a){
  memset(fwd,0,sizeof fwd); memset(rev,0,sizeof rev);
  for(int i=0;i<N;i++){ fwd[i]=a[i]; rev[N-1-i]=a[i]; }
  recompute();
}
/* delta energy of flipping j */
static inline int dEj(int j){
  const int8_t *p=fwd+j, *q=rev+(N-1-j);
  int T=0,Q=0;
  for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k]; T+=C[k-1]*s; Q+=s*s; }
  return -4*(int)fwd[j]*T+4*Q;
}
static inline void flip(int j){
  int aj=fwd[j];
  const int8_t *p=fwd+j, *q=rev+(N-1-j);
  for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k];
    if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=c*c-C[k-1]*C[k-1]; C[k-1]=c; } }
  fwd[j]=-aj; rev[N-1-j]=-aj;
}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static inline void scan(int *pbd,int *pbj,int it,int *tabu){
  int bd=INT_MAX, bda=INT_MAX; int bj=-1, bja=-1;
  for(int j=0;j<N;j++){
    const int8_t *p=fwd+j, *q=rev+(N-1-j);
    int T=0,Q=0;
    for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k]; T+=C[k-1]*s; Q+=s*s; }
    int d=-4*(int)fwd[j]*T+4*Q;
    if(tabu[j]>it){ if(E+d<bestE && d<bda){ bda=d; bja=j; } }
    else if(d<bd){ bd=d; bj=j; }
  }
  if(bj<0){ bj=bja; bd=bda; }
  if(bj<0){ bj=rndint(N); bd=0; }
  *pbd=bd; *pbj=bj;
}

int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):10.0;
  int staglim=argc>2?atoi(argv[2]):1000000;
  int tenlo=argc>3?atoi(argv[3]):5;
  int tenhi=argc>4?atoi(argv[4]):20;
  outfile=argc>5?argv[5]:"tb.txt";
  unsigned long long seed=argc>6?strtoull(argv[6],0,10):1ULL;
  int pert=argc>7?atoi(argv[7]):20;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int i=0;i<100;i++) rnd();
  double tstart=now();
  int tabu[N];
  long iters=0, restarts=0;
  int8_t tmp[N];
  int haveseed=argc>8?atoi(argv[8]):0;
  if(haveseed){
    FILE*f=fopen(argv[9],"r"); int c,i=0;
    while((c=fgetc(f))!=EOF && i<N){ if(c=='+') tmp[i++]=1; else if(c=='-') tmp[i++]=-1; }
    fclose(f);
    if(i<N) haveseed=0;
  }
  if(!haveseed) for(int i=0;i<N;i++) tmp[i]=(rnd()&1)?1:-1;
  setseq(tmp);
  if(E<bestE){bestE=E;memcpy(bestA,fwd,N);saveBest();}
  while(now()-tstart<tlimit){
    if(restarts>0){
      memcpy(tmp,bestA,N);
      int q=pert+rndint(pert/2+1);
      for(int t=0;t<q;t++){ int j=rndint(N); tmp[j]=-tmp[j]; }
      setseq(tmp);
    }
    for(int i=0;i<N;i++) tabu[i]=0;
    int iter=0; long sinceImp=0;
    while(sinceImp<staglim){
      if((iter&255)==0 && now()-tstart>tlimit) break;
      iter++; iters++;
      int d,j; scan(&d,&j,iter,tabu);
      flip(j);
      tabu[j]=iter+tenlo+rndint(tenhi-tenlo+1);
      if(E<bestE){ bestE=E; memcpy(bestA,fwd,N); saveBest(); sinceImp=0; }
      else sinceImp++;
    }
    restarts++;
  }
  printf("bestE=%d score=%ld iters=%ld restarts=%ld time=%.1f\n",bestE,15842000000L/bestE,iters,restarts,now()-tstart);
  saveBest();
  return 0;
}
