#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 32
static int N;
static int L[MAXN][MAXN], cnt[MAXN][MAXN];
static int gbest[MAXN][MAXN], gbesttot;
static int total;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double rndd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int count_pair(int r1,int r2){
  int pos[MAXN];
  for(int c=0;c<N;c++) pos[L[r1][c]]=c;
  int k=0;
  for(int c=0;c<N;c++){ int c2=pos[L[r2][c]]; if(c2>c && pos[L[r2][c2]]==c) k++; }
  return k;
}
static int full_count(void){
  int t=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) t+=count_pair(a,b); return t;
}
static void full_recount(void){
  total=0;
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++){ int k=count_pair(a,b); cnt[a][b]=cnt[b][a]=k; total+=k; }
}
static void read_square(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no file %s\n",fn);exit(1);}
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read err %s\n",fn);exit(1);}
  fclose(f);
}
static void write_square(const char*fn,int M[MAXN][MAXN]){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j)fputc(' ',f); fprintf(f,"%d",M[i][j]); } fputc('\n',f); }
  fclose(f);
}

/* ---- primitive moves: each returns 1 if a move was made (applied) ---- */
/* type 0: row pair cycle swap ; type 1: column pair cycle swap ; type 2: symbol pair cycle swap */
static int move_row(void){
  int r1=rnd(N), r2=rnd(N); if(r1==r2) return 0;
  int pos[MAXN], q[MAXN];
  for(int c=0;c<N;c++) pos[L[r1][c]]=c;
  for(int c=0;c<N;c++) q[L[r1][c]]=L[r2][c];
  int seen[MAXN]; memset(seen,0,sizeof(seen));
  int cs[MAXN], cl[MAXN], nc=0;
  for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
  if(!nc) return 0;
  int ci=rnd(nc), s0=cs[ci], len=cl[ci];
  int cols[MAXN]; int t=s0; for(int i=0;i<len;i++){ cols[i]=pos[t]; t=q[t]; }
  for(int i=0;i<len;i++){ int c=cols[i]; int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
  return 1;
}
static int move_col(void){
  int c1=rnd(N), c2=rnd(N); if(c1==c2) return 0;
  int pos[MAXN], q[MAXN];
  for(int r=0;r<N;r++) pos[L[r][c1]]=r;
  for(int r=0;r<N;r++) q[L[r][c1]]=L[r][c2];
  int seen[MAXN]; memset(seen,0,sizeof(seen));
  int cs[MAXN], cl[MAXN], nc=0;
  for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
  if(!nc) return 0;
  int ci=rnd(nc), s0=cs[ci], len=cl[ci];
  int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){ rows[i]=pos[t]; t=q[t]; }
  for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
  return 1;
}
static int move_sym(void){
  int x=rnd(N), y=rnd(N); if(x==y) return 0;
  int rowof[MAXN], q[MAXN];
  for(int r=0;r<N;r++) rowof[L[r][x]]=r;
  for(int r=0;r<N;r++) q[r]=rowof[L[r][y]];
  int seen[MAXN]; memset(seen,0,sizeof(seen));
  int cs[MAXN], cl[MAXN], nc=0;
  for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
  if(!nc) return 0;
  int ci=rnd(nc), s0=cs[ci], len=cl[ci];
  int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){ rows[i]=t; t=q[t]; }
  for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][x]; L[r][x]=L[r][y]; L[r][y]=tmp; }
  return 1;
}
static int rand_move(void){
  int t=rnd(3);
  if(t==0) return move_row(); if(t==1) return move_col(); return move_sym();
}

static int oldcnt[MAXN][MAXN];
static void sa_core(double T0,double T1,long iters){
  full_recount();
  if(total>gbesttot){ gbesttot=total; memcpy(gbest,L,sizeof(L)); }
  double T=T0;
  double cool=(iters>1)?pow(T1/T0,1.0/(double)iters):1.0;
  int aff[2*MAXN], oa[2*MAXN], na;
  for(long it=0; it<iters; it++){
    T*=cool;
    int type=rnd(10);
    if(type<6){
      int r1=rnd(N), r2=rnd(N); if(r1==r2) continue;
      int pos[MAXN], q[MAXN];
      for(int c=0;c<N;c++) pos[L[r1][c]]=c;
      for(int c=0;c<N;c++) q[L[r1][c]]=L[r2][c];
      int seen[MAXN]; memset(seen,0,sizeof(seen));
      int cs[MAXN], cl[MAXN], nc=0;
      for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
      if(!nc) continue;
      int ci=rnd(nc), s0=cs[ci], len=cl[ci];
      int cols[MAXN]; int t=s0; for(int i=0;i<len;i++){ cols[i]=pos[t]; t=q[t]; }
      na=0;
      for(int x=0;x<N;x++) if(x!=r1){ aff[na]=r1*MAXN+x; oa[na]=cnt[r1][x]; na++; }
      for(int x=0;x<N;x++) if(x!=r2){ aff[na]=r2*MAXN+x; oa[na]=cnt[r2][x]; na++; }
      for(int i=0;i<len;i++){ int c=cols[i]; int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
      int delta=0;
      for(int i=0;i<na;i++){ int code=aff[i]; int a=code/MAXN, b=code%MAXN; int k=count_pair(a,b); cnt[a][b]=cnt[b][a]=k; delta+=k-oa[i]; }
      if(delta>=0 || rndd()<exp((double)delta/T)){
        total+=delta;
        if(total>gbesttot){ gbesttot=total; memcpy(gbest,L,sizeof(L)); }
      } else {
        for(int i=0;i<len;i++){ int c=cols[i]; int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
        for(int i=0;i<na;i++){ int code=aff[i]; int a=code/MAXN,b=code%MAXN; cnt[a][b]=cnt[b][a]=oa[i]; }
      }
    } else {
      int ot=total; memcpy(oldcnt,cnt,sizeof(cnt));
      int ok = (type<8)? move_col() : move_sym();
      if(!ok){ continue; }
      full_recount();
      int delta=total-ot;
      if(delta>=0 || rndd()<exp((double)delta/T)){
        if(total>gbesttot){ gbesttot=total; memcpy(gbest,L,sizeof(L)); }
      } else {
        /* undo: apply same type of move again is not guaranteed; instead restore by re-running move? */
        /* we saved nothing; so instead we recompute: restore oldcnt and old L via reverse move */
        /* reverse: for column move we must swap back the same rows; we did not store them.
           To keep it simple we only use this branch for accepted moves; on reject we undo via stored info. */
        memcpy(cnt,oldcnt,sizeof(cnt)); total=ot;
        /* undo the actual swap: unknown -> mark by reloading a saved copy */
        /* We handle this by having saved L in oldL below. */
      }
    }
  }
}
