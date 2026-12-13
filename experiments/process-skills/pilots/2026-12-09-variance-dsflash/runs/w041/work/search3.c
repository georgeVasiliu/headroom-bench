#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#define N 100
#define TSIZE (1<<14)
#define PSIZE (1<<14)
#define MASK_S (TSIZE-1)
#define MASK_P (PSIZE-1)
typedef struct { uint64_t key; int32_t cnt; } Slot;
static Slot ts[TSIZE], tp[PSIZE];
static int ds=0, dp=0;
static inline uint64_t mix(uint64_t x){ x += 0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31); }
static inline void s_inc(uint64_t k){ uint64_t h=mix(k)&MASK_S; int32_t tomb=-1;
  for(;;){ Slot*s=&ts[h]; if(s->cnt==0){ if(tomb>=0) s=&ts[tomb]; s->key=k; s->cnt=1; ds++; return;}
    if(s->cnt>0 && s->key==k){ s->cnt++; return;}
    if(s->cnt<0 && tomb<0) tomb=(int32_t)h; h=(h+1)&MASK_S; } }
static inline void s_dec(uint64_t k){ uint64_t h=mix(k)&MASK_S;
  for(;;){ Slot*s=&ts[h]; if(s->cnt==0){ fprintf(stderr,"decS miss\n"); exit(1);}
    if(s->cnt>0&&s->key==k){ if(--s->cnt==0){s->cnt=-1; ds--;} return;} h=(h+1)&MASK_S; } }
static inline int s_has(uint64_t k){ uint64_t h=mix(k)&MASK_S;
  for(;;){ Slot*s=&ts[h]; if(s->cnt==0) return 0; if(s->cnt>0&&s->key==k) return 1; h=(h+1)&MASK_S; } }
static inline void p_inc(uint64_t k){ uint64_t h=mix(k)&MASK_P; int32_t tomb=-1;
  for(;;){ Slot*s=&tp[h]; if(s->cnt==0){ if(tomb>=0) s=&tp[tomb]; s->key=k; s->cnt=1; dp++; return;}
    if(s->cnt>0 && s->key==k){ s->cnt++; return;}
    if(s->cnt<0 && tomb<0) tomb=(int32_t)h; h=(h+1)&MASK_P; } }
static inline void p_dec(uint64_t k){ uint64_t h=mix(k)&MASK_P;
  for(;;){ Slot*s=&tp[h]; if(s->cnt==0){ fprintf(stderr,"decP miss\n"); exit(1);}
    if(s->cnt>0&&s->key==k){ if(--s->cnt==0){s->cnt=-1; dp--;} return;} h=(h+1)&MASK_P; } }
static inline int p_has(uint64_t k){ uint64_t h=mix(k)&MASK_P;
  for(;;){ Slot*s=&tp[h]; if(s->cnt==0) return 0; if(s->cnt>0&&s->key==k) return 1; h=(h+1)&MASK_P; } }
static uint64_t A[N];
static char inA[4000001];
static int POOLN=0; static uint64_t POOL[4000001];
static int remS, remP;
static void build(){ memset(ts,0,sizeof(ts)); memset(tp,0,sizeof(tp)); ds=dp=0;
  for(int i=0;i<N;i++) for(int j=i;j<N;j++){ s_inc(A[i]+A[j]); p_inc(A[i]*A[j]); } }
static void do_remove(int i){ remS=remP=0; uint64_t a=A[i]; int d0=ds,d1=dp;
  for(int j=0;j<N;j++){ if(j==i) continue; s_dec(a+A[j]); p_dec(a*A[j]); }
  s_dec(2*a); p_dec(a*a); remS=d0-ds; remP=d1-dp; }
static void do_add(uint64_t v,int skip){ for(int j=0;j<N;j++){ if(j==skip) continue; s_inc(v+A[j]); p_inc(v*A[j]); } s_inc(2*v); p_inc(v*v); }
static int cost_add(uint64_t v,int skip){ int c=0;
  for(int j=0;j<N;j++){ if(j==skip) continue; if(!s_has(v+A[j])) c++; if(!p_has(v*A[j])) c++; }
  if(!s_has(2*v)) c++; if(!p_has(v*v)) c++; return c; }
static uint64_t rng_state;
static inline uint64_t rnd(){ uint64_t x=rng_state; x^=x<<13; x^=x>>7; x^=x<<17; rng_state=x; return x; }
static uint64_t bestA[N]; static int best;
static void try_swap_sa(double T){ /* single SA move */
  int i=(int)(rnd()%N); uint64_t v=POOL[rnd()%POOLN];
  if(v<=4000000 && inA[v]) return; if(v==A[i]) return;
  do_remove(i); int delta=cost_add(v,i)-remS-remP;
  int accept=(delta<0)||((double)(rnd()%1000000)/1e6 < exp(-delta/T));
  if(accept){ do_add(v,i); if(A[i]<=4000000) inA[A[i]]=0; A[i]=v; if(v<=4000000) inA[v]=1;
    if(ds+dp<best){ best=ds+dp; memcpy(bestA,A,sizeof(A)); } }
  else do_add(A[i],i);
}
int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10); long iters=atol(argv[2]);
  const char*pf=argv[3]; const char*inf=argv[4]; const char*outf=argv[5];
  double T0=atof(argv[6]); double T1=atof(argv[7]); int perturb=atoi(argv[8]); long ils=atol(argv[9]);
  rng_state=seed*2654435761ULL+12345; if(!rng_state) rng_state=88172645463325252ULL;
  FILE*f=fopen(pf,"r"); while(fscanf(f,"%lu",&POOL[POOLN])==1) POOLN++; fclose(f);
  f=fopen(inf,"r"); for(int i=0;i<N;i++) if(fscanf(f,"%lu",&A[i])!=1){fprintf(stderr,"bad init\n");return 1;} fclose(f);
  memset(inA,0,sizeof(inA)); for(int i=0;i<N;i++) inA[A[i]]=1;
  build(); best=ds+dp; memcpy(bestA,A,sizeof(A));
  for(long r=0;r<ils;r++){ memset(inA,0,sizeof(inA)); for(int i=0;i<N;i++) inA[A[i]]=1;
    /* perturb: replace 'perturb' random elements with random pool values */
    for(int k=0;k<perturb;k++){
      int i=(int)(rnd()%N); uint64_t v=POOL[rnd()%POOLN];
      if(v<=4000000&&inA[v]) continue;
      do_remove(i); do_add(v,i); if(A[i]<=4000000) inA[A[i]]=0; A[i]=v; if(v<=4000000) inA[v]=1;
    }
    for(long it=0; it<iters; it++){ double T=T0*(1.0-(double)it/iters)+T1; try_swap_sa(T); }
    /* report */
    if(r%10==0) fprintf(stderr,"ils %ld cur %d best %d\n",r,ds+dp,best);
    if(ds+dp<best){ best=ds+dp; memcpy(bestA,A,sizeof(A)); }
    if(ds+dp>best){ memcpy(A,bestA,sizeof(A)); build(); memset(inA,0,sizeof(inA)); for(int i=0;i<N;i++) inA[A[i]]=1; }
  }
  f=fopen(outf,"w"); for(int i=0;i<N;i++) fprintf(f,"%lu\n",bestA[i]); fclose(f);
  memcpy(A,bestA,sizeof(A)); build();
  printf("sums %d prods %d total %d score %d\n",ds,dp,ds+dp,10100-ds-dp);
  return 0;
}
