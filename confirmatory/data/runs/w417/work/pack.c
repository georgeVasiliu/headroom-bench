#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define NC (N*N)
typedef struct{int r[7],c[7];}Pl;
static Pl *pls; static int npl;
static int **cellpl; static int *cellpln;
static uint64_t occ[N];
static int solp[400], nsol;
static int bestGlobal=0;
static FILE *out;
static int base[8][7][2];
static int norient;
static int orient[8][7][2];
static double t0;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static void buildOrient(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0;
  int cur[7][2],tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int k=0;k<4;k++){
    // rotate
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int refl=0;refl<2;refl++){
      int q[7][2];
      for(int i=0;i<7;i++){q[i][0]=refl?-cur[i][0]:cur[i][0];q[i][1]=cur[i][1];}
      int mx=100,my=100;
      for(int i=0;i<7;i++){if(q[i][0]<mx)mx=q[i][0];if(q[i][1]<my)my=q[i][1];}
      for(int i=0;i<7;i++){q[i][0]-=mx;q[i][1]-=my;}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(q[j][0]<q[i][0]||(q[j][0]==q[i][0]&&q[j][1]<q[i][1])){int a=q[i][0],b=q[i][1];q[i][0]=q[j][0];q[i][1]=q[j][1];q[j][0]=a;q[j][1]=b;}
      int dup=0;
      for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++) if(seen[s][i][0]!=q[i][0]||seen[s][i][1]!=q[i][1]){eq=0;break;} if(eq){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=q[i][0];seen[ns][i][1]=q[i][1];}ns++;}
    }
  }
  norient=ns;
  for(int s=0;s<ns;s++)for(int i=0;i<7;i++){orient[s][i][0]=seen[s][i][0];orient[s][i][1]=seen[s][i][1];}
}
static void buildPl(){
  npl=0; int cap=40000;
  pls=malloc(sizeof(Pl)*cap);
  for(int s=0;s<norient;s++)for(int dr=-5;dr<=N;dr++)for(int dc=-5;dc<=N;dc++){
    int ok=1;
    for(int i=0;i<7;i++){int r=orient[s][i][1]+dr,c=orient[s][i][0]+dc; if(r<0||r>=N||c<0||c>=N){ok=0;break;}}
    if(!ok)continue;
    Pl *p=&pls[npl++];
    for(int i=0;i<7;i++){p->r[i]=orient[s][i][1]+dr;p->c[i]=orient[s][i][0]+dc;}
  }
  cellpl=malloc(sizeof(int*)*NC); cellpln=calloc(NC,sizeof(int));
  int *cnt=calloc(NC,sizeof(int));
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++)cnt[pls[i].r[k]*N+pls[i].c[k]]++;
  for(int i=0;i<NC;i++){cellpl[i]=malloc(sizeof(int)*cnt[i]);cnt[i]=0;}
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++){int cc=pls[i].r[k]*N+pls[i].c[k];cellpl[cc][cellpln[cc]++]=i;}
  free(cnt);
}
static inline int fits(int id){
  Pl*p=&pls[id];
  for(int k=0;k<7;k++) if(occ[p->r[k]]>>p->c[k]&1ULL) return 0;
  return 1;
}
static inline void put(int id){Pl*p=&pls[id];for(int k=0;k<7;k++)occ[p->r[k]]|=1ULL<<p->c[k];}
static inline void unput(int id){Pl*p=&pls[id];for(int k=0;k<7;k++)occ[p->r[k]]&=~(1ULL<<p->c[k]);}
static void saveSol(){
  out=fopen("best.txt","w");
  for(int i=0;i<nsol;i++){Pl*p=&pls[solp[i]];for(int k=0;k<7;k++)fprintf(out,"%d %d ",p->c[k],p->r[k]);fprintf(out,"\n");}
  fclose(out);
}
// ---------------- DFS in window ----------------
static int wr0,wc0,ww,wh;
static int dfsSol[400], dfsBest[400], dfsCnt, dfsBestCnt, dfsNodes, dfsBudget;
static int free0, holesUsed;
static int dfscur[400];
static int stopFlag;
static void dfs(int freeCells){
  if(dfsNodes++>dfsBudget){stopFlag=1;return;}
  if(dfsCnt + freeCells/7 <= dfsBestCnt) return;
  if(holesUsed > free0 - 7*(dfsBestCnt+1)) return;
  // find first free cell in window
  int fr=-1,fc=-1;
  for(int r=wr0;r<wr0+wh&&fr<0;r++){
    uint64_t m=occ[r];
    int c0=wc0,c1=wc0+ww;
    for(int c=c0;c<c1;c++) if(!(m>>c&1ULL)){fr=r;fc=c;break;}
  }
  if(fr<0){ if(dfsCnt>dfsBestCnt){dfsBestCnt=dfsCnt;memcpy(dfsBest,dfscur,sizeof(int)*dfsCnt);} return; }
  int cid=fr*N+fc;
  int *lst=cellpl[cid];
  for(int i=0;i<cellpln[cid];i++){
    int id=lst[i];
    Pl*p=&pls[id];
    int ok=1;
    for(int k=0;k<7;k++){int r=p->r[k],c=p->c[k];
      if(r<wr0||r>=wr0+wh||c<wc0||c>=wc0+ww){ok=0;break;}
      if(occ[r]>>c&1ULL){ok=0;break;}}
    if(!ok)continue;
    put(id); dfscur[dfsCnt++]=id;
    dfs(freeCells-7);
    dfsCnt--; unput(id);
    if(stopFlag)return;
  }
  // hole
  occ[fr]|=1ULL<<fc; holesUsed++;
  dfs(freeCells-1);
  holesUsed--; occ[fr]&=~(1ULL<<fc);
}
static int windowPieces(int r0,int c0,int h,int w,int *ids,int *n){
  // pieces fully inside window
  *n=0;
  for(int i=0;i<nsol;i++){Pl*p=&pls[solp[i]];int in=1;
    for(int k=0;k<7;k++){if(p->r[k]<r0||p->r[k]>=r0+h||p->c[k]<c0||p->c[k]>=c0+w){in=0;break;}}
    if(in)ids[(*n)++]=solp[i];}
  return *n;
}
int main(int argc,char**argv){
  double TL=argc>1?atof(argv[1]):30.0;
  unsigned seed=argc>2?(unsigned)atoi(argv[2]):12345;
  srand(seed); t0=now();
  buildOrient(); buildPl();
  memset(occ,0,sizeof(occ)); nsol=0;
  // randomized greedy
  int order[NC]; for(int i=0;i<NC;i++)order[i]=i;
  for(int i=NC-1;i>0;i--){int j=rand()%(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  for(int oi=0;oi<NC;oi++){
    int cid=order[oi]; int r=cid/N,c=cid%N;
    if(occ[r]>>c&1ULL)continue;
    int *lst=cellpl[cid]; int st=rand()%cellpln[cid];
    for(int t=0;t<cellpln[cid];t++){
      int id=lst[(st+t)%cellpln[cid]];
      if(fits(id)){put(id);solp[nsol++]=id;break;}
    }
  }
  bestGlobal=nsol; saveSol();
  fprintf(stderr,"greedy %d\n",nsol);
  // ruin & recreate
  int winids[400],nwin;
  int iters=0;
  while(now()-t0<TL){
    iters++;
    int h=7+rand()%8, w=7+rand()%8;
    if(rand()%4==0){h=12+rand()%6;w=12+rand()%6;}
    int r0=rand()%(N-h+1), c0=rand()%(N-w+1);
    // remove pieces intersecting window
    int keep[400],nk=0,removed=0;
    for(int i=0;i<nsol;i++){Pl*p=&pls[solp[i]];int inter=0;
      for(int k=0;k<7;k++){if(p->r[k]>=r0&&p->r[k]<r0+h&&p->c[k]>=c0&&p->c[k]<c0+w){inter=1;break;}}
      if(inter){unput(solp[i]);removed++;}else keep[nk++]=solp[i];}
    memcpy(solp,keep,sizeof(int)*nk); nsol=nk;
    // count free cells in window
    free0=0;
    for(int r=r0;r<r0+h;r++)for(int c=c0;c<c0+w;c++) if(!(occ[r]>>c&1ULL))free0++;
    wr0=r0;wc0=c0;wh=h;ww=w;
    dfsCnt=0;dfsBestCnt=-1;dfsNodes=0;dfsBudget=300000;holesUsed=0;stopFlag=0;
    dfs(free0);
    // append dfsBest
    for(int i=0;i<dfsBestCnt;i++){put(dfsBest[i]);solp[nsol++]=dfsBest[i];}
    if(nsol>bestGlobal){bestGlobal=nsol;saveSol();fprintf(stderr,"iter %d -> %d (%.1fs)\n",iters,nsol,now()-t0);}
  }
  fprintf(stderr,"final %d iters %d\n",nsol,iters);
  return 0;
}
