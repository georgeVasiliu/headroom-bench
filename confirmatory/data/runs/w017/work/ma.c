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
static int8_t fwd[2*N+PAD];
static int8_t rev[2*N+PAD];
static int E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndf(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int8_t gbestA[N];
static int gbestE=INT_MAX;
static const char *outfile;
static double tlimit, tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static inline int overtime(void){ return now()-tstart>tlimit; }

static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(gbestA[i]>0?'+':'-',f);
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
static inline void flip(int j){
  int aj=fwd[j];
  const int8_t *p=fwd+j, *q=rev+(N-1-j);
  for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k];
    if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=c*c-C[k-1]*C[k-1]; C[k-1]=c; } }
  fwd[j]=-aj; rev[N-1-j]=-aj;
}
static inline void scan(int *pbj,int it,int *tabu,int *pbd){
  int bd=INT_MAX, bda=INT_MAX; int bj=-1, bja=-1;
  for(int j=0;j<N;j++){
    const int8_t *p=fwd+j, *q=rev+(N-1-j);
    int T=0,Q=0;
    for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k]; T+=C[k-1]*s; Q+=s*s; }
    int d=-4*(int)fwd[j]*T+4*Q;
    if(tabu[j]>it){ if(E+d<gbestE && d<bda){ bda=d; bja=j; } }
    else if(d<bd){ bd=d; bj=j; }
  }
  if(bj<0){ bj=bja; bd=bda; }
  if(bj<0){ bj=rndint(N); bd=0; }
  *pbj=bj; *pbd=bd;
}

/* tabu local search: run for up to `iters` iterations, stagnation `stag`;
   writes best found sequence to out, returns its energy */
static int tabu_ls(int8_t *seq, int iters, int stag, int tenlo, int tenhi, int8_t *out){
  static int tabu[N];
  setseq(seq);
  int lbest=E; memcpy(out,fwd,N);
  if(E<gbestE){ gbestE=E; memcpy(gbestA,fwd,N); saveBest(); }
  for(int i=0;i<N;i++) tabu[i]=0;
  int iter=0; long sinceImp=0;
  while(iter<iters && sinceImp<stag){
    if((iter&63)==0 && overtime()) break;
    iter++;
    int j,d; scan(&j,iter,tabu,&d);
    flip(j);
    tabu[j]=iter+tenlo+rndint(tenhi-tenlo+1);
    if(E<lbest){ lbest=E; memcpy(out,fwd,N);
      if(E<gbestE){ gbestE=E; memcpy(gbestA,fwd,N); saveBest(); }
      sinceImp=0; }
    else sinceImp++;
  }
  return lbest;
}

#define MAXP 32
static int8_t pop[MAXP][N];
static int popE[MAXP];
static int popSize;

static void transform(const int8_t *src,int8_t *dst,int t){
  int revf=t&1, negf=(t>>1)&1, altf=(t>>2)&1;
  for(int i=0;i<N;i++){
    int idx= revf? (N-1-i) : i;
    int v=src[idx];
    if(altf && (i&1)) v=-v;
    if(negf) v=-v;
    dst[i]=(int8_t)v;
  }
}
static int agree(const int8_t*a,const int8_t*b){ int s=0; for(int i=0;i<N;i++) s+= a[i]==b[i]; return s; }

int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):10.0;
  int iters=argc>2?atoi(argv[2]):4000;
  int stag=argc>3?atoi(argv[3]):1500;
  int tenlo=argc>4?atoi(argv[4]):5;
  int tenhi=argc>5?atoi(argv[5]):20;
  outfile=argc>6?argv[6]:"ma.txt";
  unsigned long long seed=argc>7?strtoull(argv[7],0,10):1ULL;
  popSize=argc>8?atoi(argv[8]):12;
  int mutp=argc>9?atoi(argv[9]):5;   /* mutation: each bit flipped with prob mutp/1000 */
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int i=0;i<100;i++) rnd();
  tstart=now();
  if(popSize>MAXP) popSize=MAXP;
  int8_t tmp[N], child[N], tmp2[N];
  /* init population */
  for(int p=0;p<popSize;p++){
    for(int i=0;i<N;i++) tmp[i]=(rnd()&1)?1:-1;
    popE[p]=tabu_ls(tmp,iters,stag,tenlo,tenhi,pop[p]);
    if(overtime()) break;
  }
  long kids=0;
  while(!overtime()){
    /* tournament select two parents */
    int a1=rndint(popSize), a2=rndint(popSize);
    if(popE[a2]<popE[a1]) a1=a2;
    int b1=rndint(popSize), b2=rndint(popSize);
    if(popE[b2]<popE[b1]) b1=b2;
    int best_t=-1, best_ag=-1;
    for(int t=0;t<8;t++){ transform(pop[b1],tmp2,t); int ag=agree(pop[a1],tmp2); if(ag>best_ag){best_ag=ag;best_t=t;} }
    transform(pop[b1],tmp2,best_t);
    for(int i=0;i<N;i++) child[i] = (rnd()&1)? pop[a1][i] : tmp2[i];
    if(mutp>0) for(int i=0;i<N;i++) if(rndint(1000)<mutp) child[i]=-child[i];
    int ce=tabu_ls(child,iters,stag,tenlo,tenhi,tmp);
    kids++;
    /* replace worst if child is good and not duplicate */
    int worst=0; for(int p=1;p<popSize;p++) if(popE[p]>popE[worst]) worst=p;
    int dup=0;
    for(int p=0;p<popSize;p++) if(popE[p]==ce && memcmp(pop[p],tmp,N)==0){dup=1;break;}
    if(!dup && ce<=popE[worst]){ memcpy(pop[worst],tmp,N); popE[worst]=ce; }
  }
  printf("bestE=%d score=%ld kids=%ld time=%.1f\n",gbestE,15842000000L/gbestE,kids,now()-tstart);
  saveBest();
  return 0;
}
