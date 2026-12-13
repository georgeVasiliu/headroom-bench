#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define NK (N-1)
#define PAD 16
#define MAXP 12

static int C[NK];
static int8_t fwd[2*N+PAD];
static int8_t rev[2*N+PAD];
static int E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static int8_t gbestA[N];
static int gbestE=INT_MAX;
static const char *outfile;
static double tlimit, tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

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
static int tabu_ls(int8_t *seq,int iters,int stag,int tenlo,int tenhi,int8_t *out){
  static int tabu[N];
  setseq(seq);
  int lbest=E; memcpy(out,fwd,N);
  if(E<gbestE){ gbestE=E; memcpy(gbestA,fwd,N); saveBest(); }
  for(int i=0;i<N;i++) tabu[i]=0;
  int iter=0; long sinceImp=0;
  while(iter<iters && sinceImp<stag){
    if((iter&63)==0 && now()-tstart>tlimit) break;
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
static int8_t pop[MAXP][N];
static int popE[MAXP];
static int npop=0;
static void insert(const int8_t*s,int e){
  for(int p=0;p<npop;p++) if(popE[p]==e && memcmp(pop[p],s,N)==0) return;
  if(npop<MAXP){ memcpy(pop[npop],s,N); popE[npop]=e; npop++; }
  else{
    int worst=0; for(int p=1;p<npop;p++) if(popE[p]>popE[worst]) worst=p;
    if(e<popE[worst]){ memcpy(pop[worst],s,N); popE[worst]=e; }
  }
}
static void transform(const int8_t *src,int8_t *dst,int t){
  int revf=t&1, negf=(t>>1)&1, altf=(t>>2)&1;
  for(int i=0;i<N;i++){
    int idx= revf? (N-1-i) : i; int v=src[idx];
    if(altf && (i&1)) v=-v;
    if(negf) v=-v;
    dst[i]=(int8_t)v;
  }
}
static int agree(const int8_t*a,const int8_t*b){ int s=0; for(int i=0;i<N;i++) s+= a[i]==b[i]; return s; }

int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):10.0;
  outfile=argc>2?argv[2]:"ils.txt";
  unsigned long long seed=argc>3?strtoull(argv[3],0,10):1ULL;
  int maxpert=argc>4?atoi(argv[4]):40;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int i=0;i<100;i++) rnd();
  tstart=now();
  int8_t tmp[N], tmp2[N], tmp3[N], cur[N];
  /* load seeds: remaining args are files */
  for(int a=5;a<argc;a++){
    FILE*f=fopen(argv[a],"r"); if(!f) continue;
    int c,i=0; int8_t s[N];
    while((c=fgetc(f))!=EOF && i<N){ if(c=='+') s[i++]=1; else if(c=='-') s[i++]=-1; }
    fclose(f);
    if(i==N){ setseq(s); if(E<gbestE){gbestE=E;memcpy(gbestA,s,N);saveBest();} insert(s,E); }
  }
  for(int i=0;i<N;i++) tmp[i]=(rnd()&1)?1:-1;
  tabu_ls(tmp,6000,2000,5,20,tmp3); insert(tmp3,E);
  long kids=0;
  while(now()-tstart<tlimit){
    int mode=rndint(10);
    if(mode<6 || npop<2){
      /* ILS: perturb a random elite */
      int p=rndint(npop);
      memcpy(cur,pop[p],N);
      int q=2+rndint(maxpert);
      for(int t=0;t<q;t++){ int j=rndint(N); cur[j]=-cur[j]; }
    } else {
      int bA=rndint(npop), bB=rndint(npop);
      int bt=-1, ba=-1;
      for(int t=0;t<8;t++){ transform(pop[bB],tmp2,t); int ag=agree(pop[bA],tmp2); if(ag>ba){ba=ag;bt=t;} }
      transform(pop[bB],tmp2,bt);
      for(int i=0;i<N;i++) cur[i]=(rnd()&1)?pop[bA][i]:tmp2[i];
      int q=rndint(6);
      for(int t=0;t<q;t++){ int j=rndint(N); cur[j]=-cur[j]; }
    }
    int iters=1500+rndint(9000);
    int tenlo=4+rndint(8), tenhi=tenlo+4+rndint(25);
    int e=tabu_ls(cur,iters,iters/2,tenlo,tenhi,tmp3);
    kids++;
    insert(tmp3,e);
  }
  printf("bestE=%d score=%ld kids=%ld npop=%d time=%.1f\n",gbestE,15842000000L/gbestE,kids,npop,now()-tstart);
  saveBest();
  return 0;
}
