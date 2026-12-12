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
static Pl sol[400]; static int nsol=0;
static int bestGlobal=0;
static double t0,TL;
static int orient[8][7][2]; static int norient;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void saveSol(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nsol;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",sol[i].c[k],sol[i].r[k]);fprintf(f,"\n");}
  fclose(f);
}
static void buildOrient(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0; int cur2[7][2],tmp[7][2];
  for(int i=0;i<7;i++){cur2[i][0]=P[i][0];cur2[i][1]=P[i][1];}
  for(int k=0;k<4;k++){
    for(int i=0;i<7;i++){tmp[i][0]=cur2[i][1];tmp[i][1]=-cur2[i][0];}
    for(int i=0;i<7;i++){cur2[i][0]=tmp[i][0];cur2[i][1]=tmp[i][1];}
    for(int refl=0;refl<2;refl++){
      int q[7][2];
      for(int i=0;i<7;i++){q[i][0]=refl?-cur2[i][0]:cur2[i][0];q[i][1]=cur2[i][1];}
      int mx=100,my=100;
      for(int i=0;i<7;i++){if(q[i][0]<mx)mx=q[i][0];if(q[i][1]<my)my=q[i][1];}
      for(int i=0;i<7;i++){q[i][0]-=mx;q[i][1]-=my;}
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
  npl=0; int cap=40000; pls=malloc(sizeof(Pl)*cap);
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
static inline void putPl(Pl*p){for(int k=0;k<7;k++)occ[p->r[k]]|=1ULL<<p->c[k];}
static inline void unputPl(Pl*p){for(int k=0;k<7;k++)occ[p->r[k]]&=~(1ULL<<p->c[k]);}
static int wr0,wc0,ww,wh;
static uint64_t wmask;
static Pl dcurPl[400],dbestPl[400];
static int dncur,dnbest,dnodes,dbudget;
static int stopFlag;
static void dfs(int freeCells){
  if((++dnodes)>dbudget){stopFlag=1;return;}
  if(dncur>dnbest){dnbest=dncur;memcpy(dbestPl,dcurPl,sizeof(Pl)*dncur);}
  if(dncur + freeCells/7 <= dnbest) return;
  int fr=-1,fc=-1;
  for(int r=wr0;r<wr0+wh;r++){uint64_t t=~occ[r]&wmask; if(t){fr=r;fc=__builtin_ctzll(t);break;}}
  if(fr<0)return;
  int cid=fr*N+fc;
  int *lst=cellpl[cid]; int nl=cellpln[cid];
  for(int i=0;i<nl;i++){
    int id=lst[i];
    Pl*p=&pls[id]; int ok=1;
    for(int k=0;k<7;k++){int r=p->r[k],c=p->c[k];
      if(r<wr0||r>=wr0+wh||c<wc0||c>=wc0+ww){ok=0;break;}
      if(occ[r]>>c&1ULL){ok=0;break;}}
    if(!ok)continue;
    putPl(p); dcurPl[dncur++]=*p;
    dfs(freeCells-7);
    dncur--; unputPl(p);
    if(stopFlag)return;
  }
  occ[fr]|=1ULL<<fc;
  dfs(freeCells-1);
  occ[fr]&=~(1ULL<<fc);
}
int main(int argc,char**argv){
  TL=argc>1?atof(argv[1]):20.0;
  unsigned seed=argc>2?(unsigned)atoi(argv[2]):1;
  int budget=argc>3?atoi(argv[3]):20000;
  srand(seed); t0=now();
  buildOrient(); buildPl();
  memset(occ,0,sizeof(occ));
  FILE*f=fopen("best.txt","r");
  char line[1024];
  while(fgets(line,sizeof(line),f)){
    int v[14]; int n=0; char*p=line;
    while(n<14){while(*p==' '||*p=='\t')p++; if(!*p||*p=='\n')break; v[n++]=atoi(p); while(*p&&*p!=' '&&*p!='\t'&&*p!='\n')p++;}
    if(n<14)continue;
    Pl q; for(int k=0;k<7;k++){q.c[k]=v[2*k];q.r[k]=v[2*k+1];}
    putPl(&q); sol[nsol++]=q;
  }
  fclose(f);
  bestGlobal=nsol;
  fprintf(stderr,"init %d\n",nsol);
  int iters=0;
  while(now()-t0<TL){
    iters++;
    int h=7+rand()%5, w=7+rand()%5;
    if(rand()%5==0){h=12+rand()%4;w=12+rand()%4;}
    if(rand()%20==0){h=16+rand()%4;w=16+rand()%4;}
    int r0=rand()%(N-h+1), c0=rand()%(N-w+1);
    int old=0; Pl removed[200]; int nrem=0;
    for(int i=0;i<nsol;){
      Pl*p=&sol[i]; int in=1;
      for(int k=0;k<7;k++) if(p->r[k]<r0||p->r[k]>=r0+h||p->c[k]<c0||p->c[k]>=c0+w){in=0;break;}
      if(in){unputPl(p); removed[nrem++]=*p; old++; sol[i]=sol[--nsol];} else i++;
    }
    wr0=r0;wc0=c0;wh=h;ww=w;wmask=((1ULL<<w)-1)<<c0;
    int free0=0;
    for(int r=r0;r<r0+h;r++) free0+=__builtin_popcountll(~occ[r]&wmask);
    dncur=0;dnbest=-1;dnodes=0;dbudget=budget;stopFlag=0;
    dfs(free0);
    if(dnbest>=old){for(int i=0;i<dnbest;i++){putPl(&dbestPl[i]);sol[nsol++]=dbestPl[i];}}
    else {for(int i=0;i<nrem;i++){putPl(&removed[i]);sol[nsol++]=removed[i];}}
    if(nsol>bestGlobal){bestGlobal=nsol;saveSol("best.txt");fprintf(stderr,"it %d -> %d (%.1fs)\n",iters,nsol,now()-t0);}
  }
  fprintf(stderr,"final %d iters %d\n",nsol,iters);
  saveSol("best.txt");
  return 0;
}
