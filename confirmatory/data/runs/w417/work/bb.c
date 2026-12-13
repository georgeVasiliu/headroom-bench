#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifndef NB
#define N 47
#else
#define N NB
#endif
#define NC (N*N)
typedef struct{int r[7],c[7];}Pl;
static Pl *pls; static int npl;
static int **cellpl; static int *cellpln;
static uint64_t occ[N];
static uint64_t FULLMASK;
static int best[400],nbest=0;
static int cur[400],ncur=0;
static double t0,TL;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static int orient[8][7][2]; static int norient;
static long long nodes=0; static long long nodeBudget;
static int timedOut=0;
static void saveSol(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){Pl*p=&pls[best[i]];for(int k=0;k<7;k++)fprintf(f,"%d %d ",p->c[k],p->r[k]);fprintf(f,"\n");}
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
static inline int fits(int id){Pl*p=&pls[id];for(int k=0;k<7;k++) if(occ[p->r[k]]>>p->c[k]&1ULL) return 0; return 1;}
static inline void put(int id){Pl*p=&pls[id];for(int k=0;k<7;k++)occ[p->r[k]]|=1ULL<<p->c[k];}
static inline void unput(int id){Pl*p=&pls[id];for(int k=0;k<7;k++)occ[p->r[k]]&=~(1ULL<<p->c[k]);}
static int orderBuf[200];
static void dfs(int freeCells){
  if((++nodes & 1023)==0){ if(now()-t0>TL){timedOut=1;return;} }
  if(nodes>nodeBudget){timedOut=1;return;}
  if(ncur>nbest){nbest=ncur;memcpy(best,cur,sizeof(int)*ncur);saveSol();}
  if(ncur + freeCells/7 <= nbest) return;
  int fr=-1,fc=-1;
  for(int r=0;r<N;r++){uint64_t t=~occ[r]&FULLMASK; if(t){fr=r;fc=__builtin_ctzll(t);break;}}
  if(fr<0)return;
  int cid=fr*N+fc;
  int *lst=cellpl[cid]; int nl=cellpln[cid];
  for(int i=nl-1;i>0;i--){int j=rand()%(i+1);int t=lst[i];lst[i]=lst[j];lst[j]=t;}
  for(int i=0;i<nl;i++){
    int id=lst[i];
    if(!fits(id))continue;
    put(id); cur[ncur++]=id;
    dfs(freeCells-7);
    ncur--; unput(id);
    if(timedOut)return;
  }
  occ[fr]|=1ULL<<fc;
  dfs(freeCells-1);
  occ[fr]&=~(1ULL<<fc);
}
int main(int argc,char**argv){
  TL=argc>1?atof(argv[1]):20.0; nodeBudget=argc>2?atoll(argv[2]):20000000LL;
  unsigned seed=argc>3?(unsigned)atoi(argv[3]):1;
  srand(seed); t0=now();
  FULLMASK=(1ULL<<N)-1;
  buildOrient(); buildPl();
  memset(occ,0,sizeof(occ));
  dfs(NC);
  fprintf(stderr,"best %d nodes %lld time %.2f\n",nbest,nodes,now()-t0);
  return 0;
}
