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
static void rebuild_pos_rows(int*rp,int k){
  for(int a=0;a<k;a++){ int r=rp[a]; for(int s=0;s<N;s++) pos[r][s]=-1; for(int c=0;c<N;c++) pos[r][L[r][c]]=c; }
}

/* allowed[c][s] boolean ; match with Kuhn */
static int allowed[MAXN][MAXN];
static int matchsym[MAXN];   /* symbol -> column */
static int vis[MAXN];
static int tryk(int c){
  static int ord[MAXN];
  for(int i=0;i<N;i++) ord[i]=i;
  for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
  for(int i=0;i<N;i++){
    int s = ord[i];
    if(!allowed[c][s]) continue;
    if(vis[s]) continue;
    vis[s]=1;
    if(matchsym[s]<0 || tryk(matchsym[s])){ matchsym[s]=c; return 1; }
  }
  return 0;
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
    int rp[MAXN],cp[MAXN],sp[MAXN];
    for(int i=0;i<N;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
    for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
    for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
    for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=sp[(rp[i]+cp[j])%N];
  }
  for(int r=0;r<N;r++){for(int s=0;s<N;s++)pos[r][s]=-1;for(int c=0;c<N;c++)pos[r][L[r][c]]=c;}
  total = full_count();
  long long best = total;
  static int bestL[MAXN][MAXN];
  memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"start total=%lld\n",total);

  clock_t t0=clock();
  long long it=0;
  int rows[MAXN], newv[MAXN][MAXN];
  double T;
  while(1){
    if((it&255)==0){
      double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>timelim) break;
    }
    it++;
    { long long per = 400000; double frac = (double)(it % per)/(double)per;
      T = 0.15 + 3.0*(1.0-frac)*(1.0-frac); }
    int r=rnd(100), k;
    if(r<20) k=2; else if(r<40) k=3; else if(r<58) k=4; else if(r<72) k=5;
    else if(r<84) k=6; else if(r<93) k=8; else k=10;
    if(k>N) k=N;
    /* choose k random rows */
    { int perm[MAXN]; for(int i=0;i<N;i++)perm[i]=i;
      for(int i=0;i<k;i++){int j=i+rnd(N-i);int t=perm[i];perm[i]=perm[j];perm[j]=t; rows[i]=perm[i];} }
    /* mark rows */
    int isrow[MAXN]; for(int i=0;i<N;i++) isrow[i]=0;
    for(int a=0;a<k;a++) isrow[rows[a]]=1;
    /* allowed[c][s] : s not present in column c among other rows */
    for(int c=0;c<N;c++){
      int cnt[MAXN]; for(int s=0;s<N;s++) cnt[s]=0;
      for(int rr=0;rr<N;rr++) if(!isrow[rr]) cnt[L[rr][c]]++;
      for(int s=0;s<N;s++) allowed[c][s] = (cnt[s]==0);
    }
    /* decompose into k perfect matchings */
    int ok=1;
    for(int step=0;step<k;step++){
      for(int s=0;s<N;s++) matchsym[s]=-1;
      /* random column order */
      int colord[MAXN]; for(int i=0;i<N;i++)colord[i]=i;
      for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=colord[i];colord[i]=colord[j];colord[j]=t;}
      int got=0;
      for(int i=0;i<N;i++){
        int c=colord[i];
        for(int s=0;s<N;s++) vis[s]=0;
        if(tryk(c)) got++;
      }
      if(got<N){ ok=0; break; }
      /* record matching and remove edges */
      for(int s=0;s<N;s++){ int c=matchsym[s]; if(c<0){ok=0;break;} newv[step][c]=s; allowed[c][s]=0; }
      if(!ok) break;
    }
    if(!ok) continue;
    /* affected pairs */
    long long oldsum=0,newsum=0;
    int oldv[MAXN][MAXN];
    for(int a=0;a<k;a++)for(int b=0;b<N;b++) oldv[a][b]=L[rows[a]][b];
    for(int a=0;a<k;a++) for(int j=0;j<N;j++) if(!isrow[j]) oldsum += f_pair(rows[a],j);
    for(int a=0;a<k;a++) for(int b=a+1;b<k;b++) oldsum += f_pair(rows[a],rows[b]);
    /* apply */
    for(int step=0;step<k;step++) for(int c=0;c<N;c++) L[rows[step]][c]=newv[step][c];
    rebuild_pos_rows(rows,k);
    for(int a=0;a<k;a++) for(int j=0;j<N;j++) if(!isrow[j]) newsum += f_pair(rows[a],j);
    for(int a=0;a<k;a++) for(int b=a+1;b<k;b++) newsum += f_pair(rows[a],rows[b]);
    long long delta = newsum-oldsum;
    int accept = (delta>=0);
    if(!accept){ double p=exp((double)delta/T); if(((double)(xr()>>11)/9007199254740992.0) < p) accept=1; }
    if(accept) total += delta;
    else {
      for(int step=0;step<k;step++) for(int c=0;c<N;c++) L[rows[step]][c]=oldv[step][c];
      rebuild_pos_rows(rows,k);
    }
    if(total>best){
      best=total; memcpy(bestL,L,sizeof(L));
      FILE*f=fopen(outfile,"w");
      for(int i=0;i<N;i++){for(int j=0;j<N;j++){fprintf(f,"%d%c",bestL[i][j], j==N-1?'\n':' ');}}
      fclose(f);
      fprintf(stderr,"it=%lld best=%lld T=%.2f\n",it,best,T);
    }
  }
  fprintf(stderr,"final best=%lld iters=%lld\n",best,it);
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++){fprintf(f,"%d%c",bestL[i][j], j==N-1?'\n':' ');}}
  fclose(f);
  return 0;
}
