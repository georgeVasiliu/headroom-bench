#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 20000

static const int SH[8][7][2] = {
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}},
};

static int pcells[MAXPL][7];
static int pshape[MAXPL];
static int npl=0;
/* CSR per cell */
static int cellstart[NC+1], celllist[MAXPL*7];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int n){ return (int)(xrand()%(unsigned)n); }

static unsigned char occ[NC];
static int chosen[MAXPL]; static int nchosen=0;
static int bestcnt=0; static int bestsol[MAXPL]; static int nbest=0;
static int solshape[MAXPL];

static void build(){
  npl=0;
  for(int s=0;s<8;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(SH[s][i][0]>w) w=SH[s][i][0]; if(SH[s][i][1]>h) h=SH[s][i][1]; }
    w++;h++;
    for(int oy=0;oy+h<=N;oy++) for(int ox=0;ox+w<=N;ox++){
      int id=npl++;
      pshape[id]=s;
      for(int i=0;i<7;i++) pcells[id][i]=(oy+SH[s][i][1])*N+(ox+SH[s][i][0]);
    }
  }
  /* build CSR */
  static int cnt[NC];
  memset(cnt,0,sizeof(cnt));
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) cnt[pcells[p][i]]++;
  cellstart[0]=0;
  for(int c=0;c<NC;c++) cellstart[c+1]=cellstart[c]+cnt[c];
  static int pos[NC];
  memcpy(pos,cellstart,sizeof(pos));
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) celllist[pos[pcells[p][i]]++]=p;
}

static inline int feasible(int p){
  for(int i=0;i<7;i++) if(occ[pcells[p][i]]) return 0;
  return 1;
}
static inline void place(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=1; }
static inline void unplace(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=0; }

/* greedy fill over list of cells in given order; returns count placed */
static int order[NC];
static void shuffle(int *a,int n){ for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=a[i];a[i]=a[j];a[j]=t;} }

static int greedy_from(int *cells,int nc){
  int placed=0;
  for(int k=0;k<nc;k++){
    int c=cells[k];
    if(occ[c]) continue;
    int s=cellstart[c], e=cellstart[c+1];
    int options[64]; int no=0;
    for(int t=s;t<e && no<64;t++){ int p=celllist[t]; if(feasible(p)) options[no++]=p; }
    if(no){ int p=options[rnd(no)]; place(p); chosen[nchosen++]=p; placed++; }
  }
  return placed;
}

int main(int argc,char**argv){
  build();
  long iters = argc>1? atol(argv[1]) : 1000;
  clock_t t0=clock();
  for(int i=0;i<NC;i++) order[i]=i;
  for(long it=0; it<iters; it++){
    memset(occ,0,sizeof(occ)); nchosen=0;
    shuffle(order,NC);
    greedy_from(order,NC);
    if(nchosen>bestcnt){
      bestcnt=nchosen; nbest=nchosen; memcpy(bestsol,chosen,sizeof(int)*nchosen);
      printf("iter %ld best %d time %.2f\n",it,bestcnt,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
    }
  }
  printf("FINAL %d\n",bestcnt);
  /* write solution */
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){ int p=bestsol[i]; for(int j=0;j<7;j++){ int c=pcells[p][j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
  fclose(f);
  return 0;
}
