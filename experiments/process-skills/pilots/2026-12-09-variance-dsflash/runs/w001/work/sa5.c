#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 100
#define LIMIT 1000000000LL

static uint64_t rngstate;
static inline uint64_t rnd64(void){ uint64_t z=(rngstate+=0x9e3779b97f4a7c15ULL); z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31);}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline uint64_t rndi(uint64_t n){ return rnd64()%n; }

typedef struct { uint64_t *keys; uint32_t *cnt; uint64_t mask; uint64_t live, used; } Map;
static void map_grow(Map*m);
static void map_init(Map*m, uint64_t size){
  m->keys=(uint64_t*)calloc(size,8); m->cnt=(uint32_t*)calloc(size,4);
  m->mask=size-1; m->live=0; m->used=0;
}
static void map_free(Map*m){ free(m->keys); free(m->cnt); }
static inline uint64_t hsh(uint64_t x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);}
static void map_grow(Map*m){
  uint64_t nsize=(m->mask+1)*2;
  uint64_t *ok=m->keys; uint32_t *oc=m->cnt; uint64_t omask=m->mask;
  map_init(m,nsize);
  for(uint64_t i=0;i<=omask;i++){
    uint64_t k=ok[i];
    if(k>1){ uint64_t h=hsh(k)&m->mask; while(m->keys[h]) h=(h+1)&m->mask; m->keys[h]=k; m->cnt[h]=oc[i]; m->live++; m->used++; }
  }
  free(ok); free(oc);
}
static inline int map_add(Map*m, uint64_t key0, int delta){
  uint64_t key=key0+2;
  uint64_t h=hsh(key)&m->mask; uint64_t firsttomb=~0ULL;
  for(;;){
    uint64_t k=m->keys[h];
    if(k==key){ int32_t c=(int32_t)m->cnt[h]+delta; m->cnt[h]=(uint32_t)c; if(c==0){ m->keys[h]=1; m->live--; return -1;} return 0; }
    if(k==0) break;
    if(k==1 && firsttomb==~0ULL) firsttomb=h;
    h=(h+1)&m->mask;
  }
  if(delta>0){
    if(firsttomb!=~0ULL){ m->keys[firsttomb]=key; m->cnt[firsttomb]=1; m->live++; return 1; }
    m->keys[h]=key; m->cnt[h]=1; m->live++; m->used++;
    if(m->used*2 > m->mask+1) map_grow(m);
    return 1;
  }
  return 0;
}

static int64_t A[N];
static Map S,P;
static int64_t nsum, nprod;
static int64_t bestA[N];
static int64_t bestobj = 1LL<<60;
static const char* outpath;

static void save_best(void){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<N;i++) fprintf(f,"%lld\n",(long long)bestA[i]);
  fclose(f);
}
static void full_recompute(void){
  map_free(&S); map_free(&P);
  map_init(&S,8192); map_init(&P,8192);
  nsum=0; nprod=0;
  for(int i=0;i<N;i++) for(int j=i;j<N;j++){
    nsum += map_add(&S,(uint64_t)(A[i]+A[j]),1);
    nprod += map_add(&P,(uint64_t)A[i]*(uint64_t)A[j],1);
  }
}
static inline void rem_val(int i,int64_t x){
  nsum += map_add(&S,(uint64_t)(2*x),-1);
  nprod += map_add(&P,(uint64_t)x*(uint64_t)x,-1);
  for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j];
    nsum += map_add(&S,(uint64_t)(x+y),-1);
    nprod += map_add(&P,(uint64_t)x*(uint64_t)y,-1);
  }
}
static inline void add_val(int i,int64_t x){
  nsum += map_add(&S,(uint64_t)(2*x),1);
  nprod += map_add(&P,(uint64_t)x*(uint64_t)x,1);
  for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j];
    nsum += map_add(&S,(uint64_t)(x+y),1);
    nprod += map_add(&P,(uint64_t)x*(uint64_t)y,1);
  }
}
static int is_present(int skip,int64_t v){
  for(int j=0;j<N;j++) if(j!=skip && A[j]==v) return 1;
  return 0;
}
static void try_best(void){
  int64_t cur=nsum+nprod;
  if(cur<bestobj){ bestobj=cur; memcpy(bestA,A,sizeof(A)); save_best(); }
}

/* attempt single-element move; returns 1 if accepted & improved */
static int attempt(int i,int64_t v){
  int64_t old=A[i];
  if(v<1||v>LIMIT||v==old||is_present(i,v)) return 0;
  int64_t before=nsum+nprod;
  rem_val(i,old); A[i]=v; add_val(i,v);
  int64_t after=nsum+nprod;
  if(after<before) return 1;
  rem_val(i,v); A[i]=old; add_val(i,old);
  return 0;
}

static void polish(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=0;i<N;i++){
      int64_t old=A[i];
      int64_t cand[600]; int nc=0;
      for(int d=1;d<=8;d++){ cand[nc++]=old+d; if(old-d>=1) cand[nc++]=old-d; }
      int64_t muls[]={2,3,5,7,11,13,4,9};
      for(int k=0;k<8;k++){ cand[nc++]=old*muls[k]; if(old%muls[k]==0) cand[nc++]=old/muls[k]; }
      for(int t=0;t<60;t++){ int j=(int)rndi(N), k=(int)rndi(N);
        cand[nc++]=A[j]+A[k]; cand[nc++]=A[j]*A[k];
        int p=(int)rndi(4); int64_t m=(int64_t[]){2,3,5,7}[p];
        cand[nc++]=A[j]*m; if(A[j]%m==0) cand[nc++]=A[j]/m;
        cand[nc++]=A[j]+(int64_t)rndi(9)-4;
      }
      for(int t=0;t<20;t++) cand[nc++]=(int64_t)(rnd64()%500)+1;
      for(int c=0;c<nc;c++){ if(attempt(i,cand[c])){ improved=1; break; } }
    }
    try_best();
  }
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 20.0;
  rngstate = (argc>2)? strtoull(argv[2],0,10) : 12345;
  int init = (argc>3)? atoi(argv[3]) : 0;
  outpath = (argc>4)? argv[4] : "best.txt";
  int nrounds = (argc>5)? atoi(argv[5]) : 6;
  map_init(&S,8192); map_init(&P,8192);

  if(init==0){ for(int i=0;i<N;i++) A[i]=i+1; }
  else if(init==1){ for(int i=0;i<N;i++) A[i]=2*i+1; }
  else if(init==2){ /* 5-smooth numbers */
    int64_t v[400]; int nv=0;
    for(int64_t x=1;x<=400;x++){ int64_t y=x; while(y%2==0)y/=2; while(y%3==0)y/=3; while(y%5==0)y/=5; if(y==1) v[nv++]=x; }
    if(nv<N) nv=N;
    for(int i=0;i<N;i++) A[i]=v[i];
  }
  else if(init==3){ FILE*fi=fopen(argv[6],"r"); for(int i=0;i<N;i++){ long long v; if(fscanf(fi,"%lld",&v)!=1){v=0;} A[i]=v;} fclose(fi); }
  else { for(int i=0;i<N;i++) A[i]=(int64_t)(rnd64()%200)+1;
    /* dedupe */
    for(int i=0;i<N;i++){ for(int j=0;j<i;j++) if(A[j]==A[i]){ A[i]=1000+i; } } }

  full_recompute();
  memcpy(bestA,A,sizeof(A)); bestobj=nsum+nprod; save_best();

  clock_t t0=clock();
  long iters=0;
  for(int round=0; round<nrounds; round++){
    double tend = tlim*(double)(round+1)/nrounds;
    if(round>0){
      /* restart from best with perturbation */
      memcpy(A,bestA,sizeof(A));
      int k=2+round;
      if(k>8) k=8;
      for(int t=0;t<k;t++){
        int i=(int)rndi(N);
        int64_t v;
        int64_t old=A[i];
        int mode=(int)rndi(4);
        if(mode==0) v=old+(int64_t)rndi(21)-10;
        else if(mode==1) v=old*(int64_t)(2+rndi(6));
        else if(mode==2) { int j=(int)rndi(N),k2=(int)rndi(N); v=A[j]+A[k2]; }
        else { int j=(int)rndi(N),k2=(int)rndi(N); v=A[j]*A[k2]; }
        if(v>=1&&v<=LIMIT&&!is_present(i,v)) A[i]=v;
      }
      full_recompute();
    }
    double T0=atoi(argv[7])?atof(argv[7]):5.0; double T1=0.03;
    double el0=(double)(clock()-t0)/CLOCKS_PER_SEC;
    double dur=tend-el0; if(dur<0.01) dur=0.01;
    double T=T0;
    while(1){
      if((iters & 511)==0){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tend) break;
        double frac=(el-el0)/dur; if(frac>1) frac=1; if(frac<0) frac=0;
        T=T0*pow(T1/T0,frac);
      }
      iters++;
      int i=(int)rndi(N);
      int64_t old=A[i];
      int64_t v;
      double r=rnd01();
      if(r<0.25){ v=old+(int64_t)rndi(21)-10; }
      else if(r<0.45){ int k=(int)rndi(6); int64_t mul=(int64_t[]){2,3,5,7,11,13}[k];
        v=(rnd01()<0.5)? old*mul : ((old%mul==0)? old/mul : old); }
      else if(r<0.60){ int j=(int)rndi(N); int k=(int)rndi(4); int64_t mul=(int64_t[]){2,3,5,7}[k];
        v=(rnd01()<0.5)? A[j]*mul : ((A[j]%mul==0)? A[j]/mul : A[j]+1); }
      else if(r<0.72){ int j=(int)rndi(N), k=(int)rndi(N); v=A[j]+A[k]; }
      else if(r<0.82){ int j=(int)rndi(N), k=(int)rndi(N); v=A[j]*A[k]; }
      else if(r<0.92){ int j=(int)rndi(N); v=A[j]+(int64_t)rndi(11)-5; }
      else { v=(int64_t)(rnd64()%400)+1; }
      if(v<1||v>LIMIT||v==old||is_present(i,v)) continue;
      int64_t before=nsum+nprod;
      rem_val(i,old); A[i]=v; add_val(i,v);
      int64_t after=nsum+nprod;
      int64_t d=after-before;
      int accept=(d<=0);
      if(!accept && T>1e-9 && rnd01()<exp(-(double)d/T)) accept=1;
      if(accept){ if(after<bestobj){ bestobj=after; memcpy(bestA,A,sizeof(A)); save_best(); } }
      else { rem_val(i,v); A[i]=old; add_val(i,old); }
      if((iters & 131071)==0) full_recompute();
    }
    polish();
    fprintf(stderr,"round %d done best=%lld iters=%ld\n",round,(long long)bestobj,iters);
  }
  printf("%lld\n",(long long)bestobj);
  save_best();
  return 0;
}
