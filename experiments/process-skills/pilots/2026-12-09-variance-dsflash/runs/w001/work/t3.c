#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static uint64_t rngstate=99;
static inline uint64_t rnd64(void){ uint64_t z=(rngstate+=0x9e3779b97f4a7c15ULL); z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31);}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline uint64_t rndi(uint64_t n){ return rnd64()%n; }
typedef struct { uint64_t *keys; uint32_t *cnt; uint64_t mask; uint64_t live, used; } Map;
static void map_grow(Map*m);
static void map_init(Map*m, uint64_t size){ m->keys=calloc(size,8); m->cnt=calloc(size,4); m->mask=size-1; m->live=0; m->used=0;}
static void map_free(Map*m){ free(m->keys); free(m->cnt); }
static inline uint64_t hsh(uint64_t x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);}
static void map_grow(Map*m){ uint64_t nsize=(m->mask+1)*2; uint64_t *ok=m->keys; uint32_t *oc=m->cnt; uint64_t omask=m->mask; map_init(m,nsize);
  for(uint64_t i=0;i<=omask;i++){ uint64_t k=ok[i]; if(k>1){ uint64_t h=hsh(k)&m->mask; while(m->keys[h]) h=(h+1)&m->mask; m->keys[h]=k; m->cnt[h]=oc[i]; m->live++; m->used++; } }
  free(ok); free(oc); }
static inline int map_add(Map*m, uint64_t key, int delta){ uint64_t h=hsh(key)&m->mask; uint64_t firsttomb=~0ULL;
  for(;;){ uint64_t k=m->keys[h]; if(k==key){ int32_t c=(int32_t)m->cnt[h]+delta; m->cnt[h]=(uint32_t)c; if(c==0){ m->keys[h]=1; m->live--; return -1;} return 0; }
    if(k==0) break; if(k==1 && firsttomb==~0ULL) firsttomb=h; h=(h+1)&m->mask; }
  if(delta>0){ if(firsttomb!=~0ULL){ m->keys[firsttomb]=key; m->cnt[firsttomb]=1; m->live++; return 1;} m->keys[h]=key; m->cnt[h]=1; m->live++; m->used++; if(m->used*2>m->mask+1) map_grow(m); return 1;}
  return 0; }
#define N 100
static int64_t A[N]; static Map S,P; static int64_t nsum,nprod;
static void full_recompute(void){ map_free(&S); map_free(&P); map_init(&S,8192); map_init(&P,8192); nsum=0;nprod=0;
  for(int i=0;i<N;i++) for(int j=i;j<N;j++){ nsum+=map_add(&S,(uint64_t)(A[i]+A[j]),1); nprod+=map_add(&P,(uint64_t)A[i]*(uint64_t)A[j],1);} }
static inline void rem_val(int i,int64_t x){ nsum+=map_add(&S,(uint64_t)(2*x),-1); nprod+=map_add(&P,(uint64_t)x*x,-1);
  for(int j=0;j<N;j++){ if(j==i)continue; int64_t y=A[j]; nsum+=map_add(&S,(uint64_t)(x+y),-1); nprod+=map_add(&P,(uint64_t)x*y,-1);} }
static inline void add_val(int i,int64_t x){ nsum+=map_add(&S,(uint64_t)(2*x),1); nprod+=map_add(&P,(uint64_t)x*x,1);
  for(int j=0;j<N;j++){ if(j==i)continue; int64_t y=A[j]; nsum+=map_add(&S,(uint64_t)(x+y),1); nprod+=map_add(&P,(uint64_t)x*y,1);} }
int main(){
  map_init(&S,8192); map_init(&P,8192);
  for(int i=0;i<N;i++) A[i]=i+1;
  full_recompute();
  for(long it=0;it<200000;it++){
    int i=rndi(N); int64_t old=A[i]; int64_t v=rnd64()%300+1;
    if(v==old) continue;
    int dup=0; for(int j=0;j<N;j++) if(j!=i&&A[j]==v) dup=1; if(dup) continue;
    int64_t b=nsum+nprod; rem_val(i,old); A[i]=v; add_val(i,v); int64_t a=nsum+nprod;
    int acc = (a<=b) || rnd01()<0.3;
    if(!acc){ rem_val(i,v); A[i]=old; add_val(i,old); }
    { int64_t s0=nsum,p0=nprod; int64_t *save=malloc(sizeof(A)); memcpy(save,A,sizeof(A)); full_recompute(); if(s0!=nsum||p0!=nprod){ printf("DRIFT at %ld acc=%d i=%d old=%lld v=%lld: %lld/%lld vs %lld/%lld\n",it,acc,i,(long long)old,(long long)v,(long long)s0,(long long)p0,(long long)nsum,(long long)nprod); for(int z=0;z<N;z++) printf("%lld ",(long long)save[z]); printf("\n"); return 0;} free(save);}
  }
  printf("ok\n"); return 0;
}
