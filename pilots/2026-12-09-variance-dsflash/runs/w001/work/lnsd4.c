#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 100
#define LIMIT 1000000000LL
#define POOLMAX 4000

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
  for(uint64_t i=0;i<=omask;i++){ uint64_t k=ok[i];
    if(k>1){ uint64_t h=hsh(k)&m->mask; while(m->keys[h]) h=(h+1)&m->mask; m->keys[h]=k; m->cnt[h]=oc[i]; m->live++; m->used++; } }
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

static inline int32_t map_count(Map*m, uint64_t key0){
  uint64_t key=key0+2; uint64_t h=hsh(key)&m->mask;
  for(;;){ uint64_t k=m->keys[h];
    if(k==key) return (int32_t)m->cnt[h];
    if(k==0) return 0;
    h=(h+1)&m->mask; }
}

static int64_t A[N];
static const char* stage="?";
static void chk(long it);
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
static void chk(long it){ int64_t s0=nsum,p0=nprod; full_recompute(); if(s0!=nsum||p0!=nprod){ fprintf(stderr,"DRIFT it=%ld stage=%s %lld/%lld vs %lld/%lld\n",it,stage,(long long)s0,(long long)p0,(long long)nsum,(long long)nprod); } }
static inline void rem_val(int i,int64_t x){
  nsum += map_add(&S,(uint64_t)(2*x),-1);
  nprod += map_add(&P,(uint64_t)x*(uint64_t)x,-1);
  for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j]; if(y==0) continue;
    nsum += map_add(&S,(uint64_t)(x+y),-1);
    nprod += map_add(&P,(uint64_t)x*(uint64_t)y,-1);
  }
}
static inline void add_val(int i,int64_t x){
  nsum += map_add(&S,(uint64_t)(2*x),1);
  nprod += map_add(&P,(uint64_t)x*(uint64_t)x,1);
  for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j]; if(y==0) continue;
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

static int64_t pool[POOLMAX]; static int npool=0;
static void pool_add(int64_t v){ if(v>=1&&v<=LIMIT&&npool<POOLMAX) pool[npool++]=v; }

static void build_pool(int maxsmall){
  npool=0;
  for(int v=1;v<=maxsmall;v++) pool_add(v);
  for(int t=0;t<300;t++){ int j=(int)rndi(N), k=(int)rndi(N);
    pool_add(A[j]+A[k]); pool_add(A[j]*A[k]);
    int p=(int)rndi(6); int64_t m=(int64_t[]){2,3,5,7,11,13}[p];
    pool_add(A[j]*m); if(A[j]%m==0) pool_add(A[j]/m);
    pool_add(A[j]+A[k]+1); pool_add(A[j]+A[k]-1);
    pool_add(A[j]*2+A[k]); pool_add(A[j]*3);
  }
}

int main(int argc,char**argv){
  double tlim=(argc>1)? atof(argv[1]) : 20.0;
  rngstate=(argc>2)? strtoull(argv[2],0,10) : 12345;
  const char* inpath=(argc>3)? argv[3] : "best.txt";
  outpath=(argc>4)? argv[4] : "best.txt";
  int maxsmall=(argc>5)? atoi(argv[5]) : 600;
  map_init(&S,8192); map_init(&P,8192);

  FILE* f=fopen(inpath,"r");
  for(int i=0;i<N;i++){ long long v; if(fscanf(f,"%lld",&v)!=1){ fprintf(stderr,"read fail\n"); return 1;} A[i]=v; }
  fclose(f);
  full_recompute();
  memcpy(bestA,A,sizeof(A)); bestobj=nsum+nprod; save_best();

  clock_t t0=clock();
  long iters=0, acc=0;
  int64_t savedA[N];
  while(1){
    if((iters & 63)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    iters++;
    if((iters & 255)==0) build_pool(maxsmall);
    int64_t base=nsum+nprod;
    memcpy(savedA,A,sizeof(A));
    int k=(int)(2+rndi(4));
    if(k>N) k=N;
    int idx[8];
    for(int t=0;t<k;t++){
      int i; int dup;
      do{ i=(int)rndi(N); dup=0; for(int u=0;u<t;u++) if(idx[u]==i) dup=1; }while(dup);
      idx[t]=i;
      stage="rem"; rem_val(i,A[i]); chk(iters);
      A[i]=0;
    }
    for(int t=0;t<k;t++){
      int i=idx[t];
      int64_t oldv=savedA[i];
      int64_t bestv=0, bestscore=1LL<<60;
      for(int c=0;c<npool;c++){
        int64_t v=pool[c];
        int present=0; for(int j=0;j<N;j++){ if(j==i) continue; if(A[j]==v){present=1;break;} }
        if(present) continue;
        int64_t d=0;
        if(map_count(&S,(uint64_t)(2*v))==0) d++;
        if(map_count(&P,(uint64_t)v*(uint64_t)v)==0) d++;
        for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j]; if(y==0) continue;
          if(map_count(&S,(uint64_t)(v+y))==0) d++;
          if(map_count(&P,(uint64_t)v*(uint64_t)y)==0) d++;
        }
        if(d<bestscore){ bestscore=d; bestv=v; }
      }
      if(bestv==0){ bestv=oldv; }
      stage="add"; A[i]=bestv; add_val(i,bestv); chk(iters);
    }
    int64_t now=nsum+nprod;
    int keep = (now<=base);
    if(!keep && now>base){
      /* accept worse with small prob depending on gap */
      double T=1.5;
      if(rnd01()<exp(-(double)(now-base)/T)) keep=1;
    }
    if(!keep){
      for(int t=0;t<k;t++){ stage="revrem"; rem_val(idx[t],A[idx[t]]); chk(iters);} 
      for(int t=0;t<k;t++){ stage="revadd"; A[idx[t]]=savedA[idx[t]]; add_val(idx[t],A[idx[t]]); chk(iters); }
    } else { acc++; try_best(); }
    if((iters & 127)==0) full_recompute();
  }
  full_recompute(); try_best();
  fprintf(stderr,"iters=%ld acc=%ld best=%lld\n",iters,acc,(long long)bestobj);
  printf("%lld\n",(long long)bestobj);
  save_best();
  return 0;
}
