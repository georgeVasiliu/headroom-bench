#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define NP 7
#define MAXPL 20000
#define MAXPC 400

static int shapes[8][NP][2]; static int nsh;
static int pl_cells[MAXPL][NP]; static int npl;
static int cell_pl[NC][70]; static int cell_npl[NC];
static int occ[NC];            /* -1 empty else piece id */
static int ppl[MAXPC];         /* placement id of piece */
static int npieces=0, best=0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static double now(){return (double)clock()/CLOCKS_PER_SEC;}

static void norm7(int c[NP][2]){
  int mx=999,my=999,i;
  for(i=0;i<NP;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(i=0;i<NP;i++){c[i][0]-=mx;c[i][1]-=my;}
  /* sort */
  for(int a=0;a<NP;a++)for(int b=a+1;b<NP;b++) if(c[b][0]<c[a][0]||(c[b][0]==c[a][0]&&c[b][1]<c[a][1])){int t0=c[a][0],t1=c[a][1];c[a][0]=c[b][0];c[a][1]=c[b][1];c[b][0]=t0;c[b][1]=t1;}
}
static void build(void){
  int base[NP][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[NP][2],tmp[NP][2];
  nsh=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<NP;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int k=0;k<r;k++){for(int i=0;i<NP;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}}
    for(int f=0;f<2;f++){
      for(int i=0;i<NP;i++){tmp[i][0]= f? -cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1];}
      norm7(tmp);
      int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<NP;i++) if(shapes[s][i][0]!=tmp[i][0]||shapes[s][i][1]!=tmp[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<NP;i++){shapes[nsh][i][0]=tmp[i][0];shapes[nsh][i][1]=tmp[i][1];}nsh++;}
    }
  }
  npl=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<NP;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      for(int i=0;i<NP;i++) pl_cells[npl][i]=(dy+shapes[s][i][1])*N+(dx+shapes[s][i][0]);
      npl++;
    }
  }
  for(int i=0;i<NC;i++){cell_npl[i]=0;occ[i]=-1;}
  for(int p=0;p<npl;p++)for(int i=0;i<NP;i++){int c=pl_cells[p][i];cell_pl[c][cell_npl[c]++]=p;}
}
static int empty_cells[NC]; static int nempty=NC;
static void rebuild_empty(void){nempty=0;for(int i=0;i<NC;i++) if(occ[i]<0) empty_cells[nempty++]=i;}
static void place_piece(int pid,int pl){for(int i=0;i<NP;i++) occ[pl_cells[pl][i]]=pid; ppl[pid]=pl;}
static void remove_piece(int pid){int pl=ppl[pid];for(int i=0;i<NP;i++) occ[pl_cells[pl][i]]=-1;}

static int perm[MAXPL];
static void greedy(void){
  for(int i=0;i<NC;i++)occ[i]=-1; npieces=0;
  for(int i=0;i<npl;i++)perm[i]=i;
  for(int i=npl-1;i>0;i--){int j=rnd(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
  for(int k=0;k<npl;k++){
    int p=perm[k],ok=1;
    for(int i=0;i<NP;i++) if(occ[pl_cells[p][i]]>=0){ok=0;break;}
    if(ok){place_piece(npieces,p);npieces++;}
  }
  rebuild_empty();
}
/* try to place a piece covering cell c. returns 1 if pieces increased */
static int cand[MAXPC];
static int kick(int c){
  int n=cell_npl[c]; int ncand=0;
  int base=rnd(n);
  for(int t=0;t<n;t++){
    int p=cell_pl[c][(base+t)%n];
    int conf=-1,ok=1;
    for(int i=0;i<NP;i++){int g=occ[pl_cells[p][i]]; if(g>=0){ if(conf<0)conf=g; else if(conf!=g){ok=0;break;} }}
    if(!ok)continue;
    if(conf<0){ place_piece(npieces,p); npieces++; rebuild_empty(); return 1; }
    if(ncand<MAXPC) cand[ncand++]=p;
  }
  /* no free placement; try one-conflict swap */
  while(ncand>0){
    int idx=rnd(ncand); int p=cand[idx]; cand[idx]=cand[--ncand];
    int conf=-1;
    for(int i=0;i<NP;i++){int g=occ[pl_cells[p][i]]; if(g>=0&&conf<0)conf=g;}
    if(conf<0) continue;
    int oldpl=ppl[conf];
    remove_piece(conf);
    place_piece(conf,p);            /* reuse slot conf for new piece */
    /* try to re-place old piece near one of its cells */
    int cells[NP]; for(int i=0;i<NP;i++) cells[i]=pl_cells[oldpl][i];
    int ci=cells[rnd(NP)];
    int m=cell_npl[ci]; int bs=rnd(m);
    for(int t=0;t<m;t++){
      int q=cell_pl[ci][(bs+t)%m]; int ok=1;
      for(int i=0;i<NP;i++) if(occ[pl_cells[q][i]]>=0){ok=0;break;}
      if(ok){ place_piece(npieces,q); npieces++; rebuild_empty(); return 1; }
    }
    /* failed: revert */
    remove_piece(conf);
    place_piece(conf,oldpl);
  }
  return 0;
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<npieces;i++){int pl=ppl[i];for(int j=0;j<NP;j++){int c=pl_cells[pl][j];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
  fclose(f);
}
static void savestate(const char*fn){FILE*f=fopen(fn,"w");fprintf(f,"%d\n",npieces);for(int i=0;i<npieces;i++)fprintf(f,"%d\n",ppl[i]);fclose(f);}
static int loadstate(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return 0;
  int n; if(fscanf(f,"%d",&n)!=1){fclose(f);return 0;}
  for(int i=0;i<NC;i++)occ[i]=-1;
  npieces=0;
  for(int i=0;i<n;i++){int p;if(fscanf(f,"%d",&p)!=1){fclose(f);return 0;}place_piece(npieces,p);npieces++;}
  fclose(f);rebuild_empty();return 1;
}
int main(int argc,char**argv){
  build();
  double tlim=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10);
  const char*init = argc>3? argv[3] : 0;
  rs = seed*6364136223846793005ULL+1442695040888963407ULL;
  for(int i=0;i<20;i++)xr();
  double t0=now();
  if(init && loadstate(init)){ if(npieces>best)best=npieces; }
  else { greedy(); if(npieces>best){best=npieces;save("/work/best.txt");savestate("/work/state.txt");} }
  printf("init %d\n",npieces);
  long long iters=0, improv=0;
  while(now()-t0<tlim){
    if(nempty==0){ printf("PERFECT\n"); break; }
    int c=empty_cells[rnd(nempty)];
    if(kick(c)){ iters++; improv++; if(npieces>best){best=npieces;save("/work/best.txt");savestate("/work/state.txt");} }
    else {
      iters++;
      /* random perturbation: remove a random piece */
      if(npieces>0 && rnd(100)<70){ int pid=rnd(npieces); remove_piece(pid); ppl[pid]=ppl[npieces-1]; if(ppl[pid]!=-1){ /* keep occ consistent */ } 
        /* careful: piece ids must be contiguous; do swap properly */
        int last=npieces-1;
        if(pid!=last){ int lpl=ppl[last]; ppl[pid]=lpl; for(int i=0;i<NP;i++) occ[pl_cells[lpl][i]]=pid; }
        npieces--; rebuild_empty();
      }
    }
  }
  if(npieces>best){best=npieces;save("/work/best.txt");savestate("/work/state.txt");}
  printf("final %d best %d iters %lld improv %lld\n",npieces,best,iters,improv);
  return 0;
}
