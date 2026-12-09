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
    if(k>1){
      uint64_t h=hsh(k)&m->mask;
      while(m->keys[h]) h=(h+1)&m->mask;
      m->keys[h]=k; m->cnt[h]=oc[i]; m->live++; m->used++;
    }
  }
  free(ok); free(oc);
}

/* returns +1 if live increased, -1 if live decreased, 0 otherwise */
static inline int map_add(Map*m, uint64_t key0, int delta){
  uint64_t key=key0+2;
  uint64_t h=hsh(key)&m->mask;
  uint64_t firsttomb=~0ULL;
  for(;;){
    uint64_t k=m->keys[h];
    if(k==key){
      int32_t c=(int32_t)m->cnt[h]+delta;
      m->cnt[h]=(uint32_t)c;
      if(c==0){ m->keys[h]=1; m->live--; return -1; }
      return 0;
    }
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

static void full_recompute(void){
  map_free(&S); map_free(&P);
  map_init(&S, 8192); map_init(&P, 8192);
  nsum=0; nprod=0;
  for(int i=0;i<N;i++){
    for(int j=i;j<N;j++){
      nsum += map_add(&S, (uint64_t)(A[i]+A[j]), 1);
      nprod += map_add(&P, (uint64_t)A[i]*(uint64_t)A[j], 1);
    }
  }
}

static inline void rem_val(int i, int64_t x){
  nsum += map_add(&S,(uint64_t)(2*x),-1);
  nprod += map_add(&P,(uint64_t)x*(uint64_t)x,-1);
  for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j];
    nsum += map_add(&S,(uint64_t)(x+y),-1);
    nprod += map_add(&P,(uint64_t)x*(uint64_t)y,-1);
  }
}
static inline void add_val(int i, int64_t x){
  nsum += map_add(&S,(uint64_t)(2*x),1);
  nprod += map_add(&P,(uint64_t)x*(uint64_t)x,1);
  for(int j=0;j<N;j++){ if(j==i) continue; int64_t y=A[j];
    nsum += map_add(&S,(uint64_t)(x+y),1);
    nprod += map_add(&P,(uint64_t)x*(uint64_t)y,1);
  }
}

static int is_present(int skip, int64_t v){
  for(int j=0;j<N;j++) if(j!=skip && A[j]==v) return 1;
  return 0;
}

static int64_t bestA[N];
static int64_t bestobj = 1LL<<60;

static void save_best(const char* path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fprintf(f,"%lld\n",(long long)bestA[i]);
  fclose(f);
}

static void consider(int64_t path_tag){
  int64_t cur=nsum+nprod;
  if(cur<bestobj){ bestobj=cur; memcpy(bestA,A,sizeof(A)); }
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 20.0;
  rngstate = (argc>2)? strtoull(argv[2],0,10) : 12345;
  int init = (argc>3)? atoi(argv[3]) : 0;
  const char* out = (argc>4)? argv[4] : "best.txt";
  map_init(&S,8192); map_init(&P,8192);

  if(init==0){ for(int i=0;i<N;i++) A[i]=i+1; }
  else if(init==1){ for(int i=0;i<N;i++) A[i]=2*i+1; }
  else { /* random-ish spread arithmetic progression */ for(int i=0;i<N;i++) A[i]=1+i; }

  full_recompute();
  memcpy(bestA,A,sizeof(A)); bestobj=nsum+nprod;

  clock_t t0=clock();
  double T0=6.0, T1=0.05;
  long iters=0;
  double T=T0;
  long total_iters_est = (long)(tlim*400000.0);
  while(1){
    if((iters & 1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
      double frac = el/tlim;
      if(frac>1) frac=1;
      T = T0*pow(T1/T0, frac);
    }
    iters++;
    int i=(int)rndi(N);
    int64_t old=A[i];
    int64_t v;
    double r=rnd01();
    if(r<0.25){
      v=old+(int64_t)rndi(21)-10;
    } else if(r<0.45){
      int k=(int)rndi(6);
      int64_t mul=(int64_t[]){2,3,5,7,11,13}[k];
      v = (rnd01()<0.5)? old*mul : ((old%mul==0)? old/mul : old);
    } else if(r<0.60){
      int j=(int)rndi(N); int k=(int)rndi(4); int64_t mul=(int64_t[]){2,3,5,7}[k];
      v = (rnd01()<0.5)? A[j]*mul : ((A[j]%mul==0)? A[j]/mul : A[j]+1);
    } else if(r<0.72){
      int j=(int)rndi(N), k=(int)rndi(N);
      v = A[j]+A[k];
    } else if(r<0.82){
      int j=(int)rndi(N), k=(int)rndi(N);
      v = A[j]*A[k];
    } else if(r<0.92){
      int j=(int)rndi(N);
      v=A[j]+(int64_t)rndi(11)-5;
    } else {
      v=(int64_t)(rnd64()%400)+1;
    }
    if(v<1||v>LIMIT) continue;
    if(v==old) continue;
    if(is_present(i,v)) continue;
    int64_t before = nsum+nprod;
    rem_val(i,old);
    A[i]=v;
    add_val(i,v);
    int64_t after = nsum+nprod;
    int64_t d = after-before;
    int accept = (d<=0);
    if(!accept){
      if(T>1e-9 && rnd01() < exp(-(double)d/T)) accept=1;
    }
    if(accept){
      if(after<bestobj){ bestobj=after; memcpy(bestA,A,sizeof(A)); save_best(out); }
    } else {
      rem_val(i,v);
      A[i]=old;
      add_val(i,old);
    }
    if((iters & 262143)==0){
      /* periodic map cleanup to avoid tombstone bloat */
      if(S.used*3 > (S.mask+1)*2 || P.used*3 > (P.mask+1)*2) full_recompute(); else { full_recompute(); }
    }
  }
  /* final greedy polish */
  int improved=1;
  while(improved){
    improved=0;
    for(int i=0;i<N;i++){
      int64_t old=A[i];
      for(int k=0;k<200;k++){
        int64_t v;
        if(k<100) v=old+(k-50);
        else v=(int64_t)(rnd64()%400)+1;
        if(v<1||v>LIMIT||v==old) continue;
        if(is_present(i,v)) continue;
        int64_t before=nsum+nprod;
        rem_val(i,old); A[i]=v; add_val(i,v);
        int64_t after=nsum+nprod;
        if(after<before){ improved=1; if(after<bestobj){bestobj=after; memcpy(bestA,A,sizeof(A)); save_best(out);} break; }
        else { rem_val(i,v); A[i]=old; add_val(i,old); }
      }
    }
  }
  fprintf(stderr,"iters=%ld best=%lld\n",iters,(long long)bestobj);
  printf("%lld\n",(long long)bestobj);
  save_best(out);
  return 0;
}
