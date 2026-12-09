#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef struct { uint64_t *keys; uint32_t *cnt; uint64_t mask; uint64_t live, used; } Map;
static void map_grow(Map*m);
static void map_init(Map*m, uint64_t size){ m->keys=calloc(size,8); m->cnt=calloc(size,4); m->mask=size-1; m->live=0; m->used=0;}
static void map_free(Map*m){ free(m->keys); free(m->cnt); }
static inline uint64_t hsh(uint64_t x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);}
static void map_grow(Map*m){ uint64_t nsize=(m->mask+1)*2; uint64_t *ok=m->keys; uint32_t *oc=m->cnt; uint64_t omask=m->mask; map_init(m,nsize);
  for(uint64_t i=0;i<=omask;i++){ uint64_t k=ok[i]; if(k>1){ uint64_t h=hsh(k)&m->mask; while(m->keys[h]) h=(h+1)&m->mask; m->keys[h]=k; m->cnt[h]=oc[i]; m->live++; m->used++; } }
  free(ok); free(oc); }
static inline int map_add(Map*m, uint64_t key0, int delta){ uint64_t key=key0+2; uint64_t h=hsh(key)&m->mask; uint64_t firsttomb=~0ULL;
  for(;;){ uint64_t k=m->keys[h]; if(k==key){ int32_t c=(int32_t)m->cnt[h]+delta; m->cnt[h]=(uint32_t)c; if(c==0){ m->keys[h]=1; m->live--; return -1;} return 0;}
    if(k==0) break; if(k==1&&firsttomb==~0ULL) firsttomb=h; h=(h+1)&m->mask; }
  if(delta>0){ if(firsttomb!=~0ULL){ m->keys[firsttomb]=key; m->cnt[firsttomb]=1; m->live++; return 1;} m->keys[h]=key; m->cnt[h]=1; m->live++; m->used++; if(m->used*2>m->mask+1) map_grow(m); return 1;}
  return 0; }
int main(int argc,char**argv){
  int64_t A[100]; FILE*f=fopen(argv[1],"r"); for(int i=0;i<100;i++) fscanf(f,"%lld",(long long*)&A[i]); fclose(f);
  Map S,P; map_init(&S,8192); map_init(&P,8192);
  int64_t ns=0,np=0;
  for(int i=0;i<100;i++) for(int j=i;j<100;j++){ ns+=map_add(&S,(uint64_t)(A[i]+A[j]),1); np+=map_add(&P,(uint64_t)A[i]*(uint64_t)A[j],1);} 
  printf("ns=%lld np=%lld liveS=%llu liveP=%llu\n",(long long)ns,(long long)np,(unsigned long long)S.live,(unsigned long long)P.live);
  return 0;
}
