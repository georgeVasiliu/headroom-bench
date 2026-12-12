#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int ori[8][7][2]; static int nori;
static int pc[MAXP][7]; static int np;
static int cs[NC+1]; static int *cl;

static int8_t occ[NC];
static int cnt, holes, H;
static int bestcnt=-1;
static int bestocc[NC];
static long long nodes, budget;

static unsigned long rs;
static inline unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static int cmpc(const void*a,const void*b){ const int *x=a,*y=b; if(x[0]!=y[0])return x[0]-y[0]; return x[1]-y[1]; }

static void genori(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  nori=0;
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; if(m) x=-x; t[i][0]=x; t[i][1]=y; }
      int mx=99,my=99; for(int i=0;i<7;i++){ if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1]; }
      for(int i=0;i<7;i++){ t[i][0]-=mx; t[i][1]-=my; }
      qsort(t,7,sizeof(int)*2,cmpc);
      int dup=0;
      for(int k=0;k<nori;k++){ int same=1; for(int i=0;i<7;i++) if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){ ori[nori][i][0]=t[i][0]; ori[nori][i][1]=t[i][1]; } nori++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){ t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0]; } memcpy(cur,t2,sizeof(cur));
  }
}

static void genplace(void){
  np=0;
  for(int s=0;s<nori;s++){
    int w=0,h=0; for(int i=0;i<7;i++){ if(ori[s][i][0]>w)w=ori[s][i][0]; if(ori[s][i][1]>h)h=ori[s][i][1]; }
    for(int dy=0;dy+h<N;dy++) for(int dx=0;dx+w<N;dx++){
      for(int i=0;i<7;i++) pc[np][i]=(dy+ori[s][i][1])*N+(dx+ori[s][i][0]);
      np++;
    }
  }
  int *deg=calloc(NC,sizeof(int));
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) deg[pc[p][i]]++;
  cs[0]=0; for(int c=0;c<NC;c++) cs[c+1]=cs[c]+deg[c];
  cl=malloc(sizeof(int)*cs[NC]);
  int *pos=malloc(sizeof(int)*NC); memcpy(pos,cs,sizeof(int)*NC);
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cl[pos[pc[p][i]]++]=p;
  free(deg);free(pos);
}

static inline int feasible(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) if(occ[c[i]]) return 0; return 1; }
static inline void place(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) occ[c[i]]=1; cnt++; }
static inline void unplace(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) occ[c[i]]=0; cnt--; }

static int pos_;

static int rec(void){
  if(nodes++>=budget) return 0;
  if(cnt>bestcnt){ bestcnt=cnt; memcpy(bestocc,occ,sizeof(occ));
      fprintf(stderr,"NEW %d (holes %d) nodes %lld\n",cnt,H-holes,nodes); }
  while(pos_<NC && occ[pos_]) pos_++;
  if(pos_>=NC){ return 1; }
  int c=pos_;
  int plist[32],npl=0;
  for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)) plist[npl++]=p; }
  for(int i=npl-1;i>0;i--){int j=rndi(i+1);int t=plist[i];plist[i]=plist[j];plist[j]=t;}
  for(int i=0;i<npl;i++){
    place(plist[i]);
    int sp=pos_;
    if(rec()) return 1;
    pos_=sp;
    unplace(plist[i]);
    if(nodes>=budget) return 0;
  }
  if(holes>0){
    holes--; occ[c]=2;
    int sp=pos_;
    if(rec()) return 1;
    pos_=sp;
    occ[c]=0; holes++;
  }
  return 0;
}

static void write_sol(const char*path){
  FILE*f=fopen(path,"w"); int tot=0;
  /* reconstruct pieces from bestocc: greedy re-derive by scanning placements */
  static int8_t g[NC]; memset(g,0,sizeof(g));
  for(int p=0;p<np;p++){
    int ok=1; for(int i=0;i<7;i++) if(!bestocc[pc[p][i]] || g[pc[p][i]]) {ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++) g[pc[p][i]]=1;
    for(int i=0;i<7;i++){ int c=pc[p][i]; fprintf(f,"%d %d%c",c%N,c/N, i==6?'\n':' '); }
    tot++;
  }
  fclose(f);
  fprintf(stderr,"wrote %d pieces\n",tot);
}

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):30.0;
  unsigned long seed = argc>2?strtoul(argv[2],0,10):1;
  H = argc>3?atoi(argv[3]):25;
  rs = seed*2654435761UL+1234567UL; if(!rs) rs=1;
  genori(); genplace();
  fprintf(stderr,"np=%d H=%d\n",np,H);
  clock_t t0=clock();
  long restarts=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    memset(occ,0,sizeof(occ)); cnt=0; holes=H; pos_=0; nodes=0;
    budget=2000000LL;
    restarts++;
    int r=rec();
    (void)r;
  }
  fprintf(stderr,"restarts=%ld best=%d\n",restarts,bestcnt);
  if(bestcnt>0) write_sol("/work/best_t.txt");
  return 0;
}
