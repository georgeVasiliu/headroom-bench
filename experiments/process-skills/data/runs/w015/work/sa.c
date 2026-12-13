#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
static int N;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];
static long long total = 0;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static inline int f_pair(int i,int j){
  int cnt=0;
  for(int c=0;c<N;c++){
    int p = pos[i][L[j][c]];
    if(pos[i][L[j][p]]==c) cnt++;
  }
  return cnt>>1;
}
static long long full_count(void){
  long long t=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) t+=f_pair(i,j);
  return t;
}
static void rebuild_pos(void){
  for(int r=0;r<N;r++){ for(int s=0;s<N;s++) pos[r][s]=-1; for(int c=0;c<N;c++) pos[r][L[r][c]]=c; }
}

/* random latin square of order k (0..k-1) into B */
static void rand_lsq(int k,int B[MAXN][MAXN]){
  int rp[MAXN],cp[MAXN],sp[MAXN];
  for(int i=0;i<k;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
  int v4 = (k==4) && (rnd(2)==0);
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){
    int v;
    if(v4){ int a=rp[i],b=cp[j]; v = ((a&1)<<1)|(b&1); v = ((a>>1)*( (b&1)?1:0 )); v = ((a&1)^(b&1)) | (((a>>1)^(b>>1))<<1); }
    else v = (rp[i]+cp[j])%k;
    B[i][j]=sp[v];
  }
}

int main(int argc,char**argv){
  N = atoi(argv[1]);
  double timelim = atof(argv[2]);
  int seed = atoi(argv[3]);
  const char* outfile = argv[4];
  const char* infile = (argc>5)?argv[5]:NULL;
  rngstate = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+1);
  if(infile){
    FILE*f=fopen(infile,"r");
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read err\n");return 1;}
    fclose(f);
  } else {
    /* default: D_N-ish or cyclic; use cyclic + random row/col/sym perm */
    int rp[MAXN],cp[MAXN],sp[MAXN];
    for(int i=0;i<N;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
    for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
    for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
    for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=sp[(rp[i]+cp[j])%N];
  }
  rebuild_pos();
  total = full_count();
  long long best = total;
  int bestL[MAXN][MAXN];
  memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"start total=%lld\n",total);

  clock_t t0=clock();
  double T = 3.0;
  long long it=0, since=0;
  int B[MAXN][MAXN];
  int rows[MAXN], cols[MAXN], syms[MAXN], newsym[MAXN][MAXN];
  while(1){
    if((it&1023)==0){
      double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>timelim) break;
    }
    it++;
    /* cooling */
    T = 3.0 * (1.0 - 0.5*((double)it/ (double)(it+200000.0)));
    /* choose k */
    int r=rnd(100), k;
    if(r<25) k=2; else if(r<50) k=3; else if(r<72) k=4; else if(r<88) k=5; else k=6;
    if(k>N) k=N;
    /* choose k random symbols */
    { int perm[MAXN]; for(int i=0;i<N;i++)perm[i]=i;
      for(int i=0;i<k;i++){int j=i+rnd(N-i);int t=perm[i];perm[i]=perm[j];perm[j]=t; syms[i]=perm[i];}
    }
    int r0 = rnd(N);
    /* tuple for r0 */
    int tup[MAXN];
    for(int a=0;a<k;a++) tup[a]=pos[r0][syms[a]];
    /* sort tup */
    for(int a=0;a<k;a++)for(int b=a+1;b<k;b++) if(tup[b]<tup[a]){int t=tup[a];tup[a]=tup[b];tup[b]=t;}
    /* find rows with same sorted tuple */
    int cand[MAXN], nc=0;
    for(int rr=0;rr<N;rr++){
      int t2[MAXN];
      for(int a=0;a<k;a++) t2[a]=pos[rr][syms[a]];
      for(int a=0;a<k;a++)for(int b=a+1;b<k;b++) if(t2[b]<t2[a]){int t=t2[a];t2[a]=t2[b];t2[b]=t;}
      int eq=1; for(int a=0;a<k;a++) if(t2[a]!=tup[a]){eq=0;break;}
      if(eq) cand[nc++]=rr;
    }
    if(nc<k) continue;
    /* pick k rows: shuffle cand, take first k */
    for(int a=0;a<k;a++){int j=a+rnd(nc-a);int t=cand[a];cand[a]=cand[j];cand[j]=t;}
    for(int a=0;a<k;a++){ rows[a]=cand[a]; cols[a]=tup[a]; }
    /* build new latin square */
    rand_lsq(k,B);
    for(int a=0;a<k;a++)for(int b=0;b<k;b++) newsym[a][b]=syms[B[a][b]];
    /* old f for pairs */
    long long oldsum=0;
    for(int a=0;a<k;a++)for(int b=a+1;b<k;b++) oldsum+=f_pair(rows[a],rows[b]);
    int oldv[MAXN][MAXN];
    for(int a=0;a<k;a++)for(int b=0;b<k;b++) oldv[a][b]=L[rows[a]][cols[b]];
    for(int a=0;a<k;a++)for(int b=0;b<k;b++) L[rows[a]][cols[b]]=newsym[a][b];
    for(int a=0;a<k;a++){ for(int s=0;s<N;s++) pos[rows[a]][s]=-1; for(int c=0;c<N;c++) pos[rows[a]][L[rows[a]][c]]=c; }
    long long newsum=0;
    for(int a=0;a<k;a++)for(int b=a+1;b<k;b++) newsum+=f_pair(rows[a],rows[b]);
    long long delta = newsum-oldsum;
    int accept = (delta>=0);
    if(!accept){ double p=exp((double)delta/T); if((double)(xr()>>11)/9007199254740992.0 < p) accept=1; }
    if(accept){ total += delta; }
    else {
      for(int a=0;a<k;a++)for(int b=0;b<k;b++) L[rows[a]][cols[b]]=oldv[a][b];
      for(int a=0;a<k;a++){ for(int s=0;s<N;s++) pos[rows[a]][s]=-1; for(int c=0;c<N;c++) pos[rows[a]][L[rows[a]][c]]=c; }
    }
    if(total>best){
      best=total; memcpy(bestL,L,sizeof(L));
      FILE*f=fopen(outfile,"w");
      for(int i=0;i<N;i++){for(int j=0;j<N;j++){fprintf(f,"%d%c",bestL[i][j], j==N-1?'\n':' ');}}
      fclose(f);
      fprintf(stderr,"it=%lld best=%lld\n",it,best);
      since=0;
    } else since++;
  }
  fprintf(stderr,"final best=%lld iters=%lld\n",best,it);
  /* write best (also if file exists) */
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++){fprintf(f,"%d%c",bestL[i][j], j==N-1?'\n':' ');}}
  fclose(f);
  return 0;
}
