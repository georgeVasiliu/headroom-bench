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
static char inA[2000001];
static int POOLN=0; static uint64_t POOL[2000001];
static int remS, remP;
static void build(){ memset(ts,0,sizeof(ts)); memset(tp,0,sizeof(tp)); ds=dp=0;
  for(int i=0;i<N;i++) for(int j=i;j<N;j++){ s_inc(A[i]+A[j]); p_inc(A[i]*A[j]); } }
/* generic: skip up to two indices s1,s2 */
static void do_remove2(int i1,int i2){ remS=remP=0; int d0=ds,d1=dp;
  for(int j=0;j<N;j++){ if(j==i1||j==i2) continue; s_dec(A[i1]+A[j]); p_dec(A[i1]*A[j]); }
  s_dec(2*A[i1]); p_dec(A[i1]*A[i1]);
  if(i2>=0){ for(int j=0;j<N;j++){ if(j==i1||j==i2) continue; s_dec(A[i2]+A[j]); p_dec(A[i2]*A[j]); }
    s_dec(2*A[i2]); p_dec(A[i2]*A[i2]); }
  remS=d0-ds; remP=d1-dp; }
static void do_add2(uint64_t v,int i1,int i2){
  for(int j=0;j<N;j++){ if(j==i1||j==i2) continue; s_inc(v+A[j]); p_inc(v*A[j]); }
  s_inc(2*v); p_inc(v*v); }
static int cost_add2(uint64_t v,int i1,int i2){ int c=0;
  for(int j=0;j<N;j++){ if(j==i1||j==i2) continue; if(!s_has(v+A[j])) c++; if(!p_has(v*A[j])) c++; }
  if(!s_has(2*v)) c++; if(!p_has(v*v)) c++; return c; }
static uint64_t rng_state;
static inline uint64_t rnd(){ uint64_t x=rng_state; x^=x<<13; x^=x>>7; x^=x<<17; rng_state=x; return x; }
static uint64_t bestA[N]; static int best;
int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10); long iters=atol(argv[2]);
  const char*pf=argv[3]; const char*inf=argv[4]; const char*outf=argv[5];
  double T0=atof(argv[6]), T1=atof(argv[7]); double p2=atof(argv[8]);
  rng_state=seed*2654435761ULL+999; if(!rng_state) rng_state=88172645463325252ULL;
  FILE*f=fopen(pf,"r"); while(fscanf(f,"%lu",&POOL[POOLN])==1) POOLN++; fclose(f);
  f=fopen(inf,"r"); for(int i=0;i<N;i++) if(fscanf(f,"%lu",&A[i])!=1) return 1; fclose(f);
  memset(inA,0,sizeof(inA)); for(int i=0;i<N;i++) inA[A[i]]=1;
  build(); best=ds+dp; memcpy(bestA,A,sizeof(A));
  long improv=0;
  for(long it=0; it<iters; it++){
    double T=T0*(1.0-(double)it/iters)+T1;
    if((double)(rnd()%1000000)/1e6 < p2){
      /* 2-opt */
      int i1=(int)(rnd()%N), i2=(int)(rnd()%N); if(i1==i2) continue;
      uint64_t v1=POOL[rnd()%POOLN], v2=POOL[rnd()%POOLN];
      if(v1==v2) continue;
      if(inA[v1]||inA[v2]) { /* may still be fine if v equals the one being removed */
        if(!((v1==A[i1]||v1==A[i2])&&0)) { if(inA[v1]&&v1!=A[i1]&&v1!=A[i2]) continue; if(inA[v2]&&v2!=A[i1]&&v2!=A[i2]) continue; }
      }
      if(v1==A[i1]||v1==A[i2]||v2==A[i1]||v2==A[i2]) continue;
      do_remove2(i1,i2);
      int c1=cost_add2(v1,i1,i2); do_add2(v1,i1,i2);
      int c2=cost_add2(v2,i1,i2); do_add2(v2,i1,i2);
      /* undo v1 */
      for(int j=0;j<N;j++){ if(j==i1||j==i2) continue; s_dec(v1+A[j]); p_dec(v1*A[j]); } s_dec(2*v1); p_dec(v1*v1);
      int delta=c1+c2-remS-remP;
      int accept=(delta<0)||((double)(rnd()%1000000)/1e6 < exp(-delta/T));
      if(accept){
        do_add2(v1,i1,i2); do_add2(v2,i1,i2);
        inA[A[i1]]=0; inA[A[i2]]=0; A[i1]=v1; A[i2]=v2; inA[v1]=1; inA[v2]=1;
        if(ds+dp<best){ best=ds+dp; memcpy(bestA,A,sizeof(A)); improv++; }
      } else { do_add2(A[i1],i1,i2); do_add2(A[i2],i1,i2); }
    } else {
      int i=(int)(rnd()%N); uint64_t v=POOL[rnd()%POOLN];
      if(inA[v]||v==A[i]) continue;
      do_remove2(i,-1);
      int delta=cost_add2(v,i,-1)-remS-remP;
      int accept=(delta<0)||((double)(rnd()%1000000)/1e6 < exp(-delta/T));
      if(accept){ do_add2(v,i,-1); inA[A[i]]=0; A[i]=v; inA[v]=1;
        if(ds+dp<best){ best=ds+dp; memcpy(bestA,A,sizeof(A)); improv++; } }
      else do_add2(A[i],i,-1);
    }
  }
  fprintf(stderr,"improv %ld best %d\n",improv,best);
  f=fopen(outf,"w"); for(int i=0;i<N;i++) fprintf(f,"%lu\n",bestA[i]); fclose(f);
  memcpy(A,bestA,sizeof(A)); build();
  printf("sums %d prods %d total %d score %d\n",ds,dp,ds+dp,10100-ds-dp);
  return 0;
}
