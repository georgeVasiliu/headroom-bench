#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define CELLS (N*N)
#define MAXP 17000
static int base[8][7][2]; static int nshapes;
static int pcell[MAXP][7];
static int *cellPL[CELLS]; static int cellPN[CELLS];
static int nP;
static unsigned char fre[CELLS]; static int ncnt[CELLS];
static int mark[MAXP]; static int stamp=0;
static int stackP[MAXP]; static int stackN; static int holesUsed;
static int bestN; static int bestSol[400];
static long long nodes; static double tlimit; static struct timespec t0; static int stopFlag;
static double elapsed(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);}
static int normcmp(int a[7][2],int b[7][2]){for(int i=0;i<7;i++){if(a[i][0]!=b[i][0])return a[i][0]-b[i][0];if(a[i][1]!=b[i][1])return a[i][1]-b[i][1];}return 0;}
static void norm7(int c[7][2],int o[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
static void genShapes(){int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int cand[8][7][2];int nc=0;
 for(int r=0;r<4;r++){int t[7][2];for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}memcpy(cur,t,sizeof(t));int o[7][2];norm7(cur,o);
  int dup=0;for(int k=0;k<nc;k++)if(normcmp(cand[k],o)==0)dup=1;if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}
  int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}norm7(m,o);dup=0;for(int k=0;k<nc;k++)if(normcmp(cand[k],o)==0)dup=1;if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}}
 nshapes=nc;memcpy(base,cand,sizeof(cand));}
static int cmpi(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static int seen[MAXP][7]; static int ns=0;
static void genPlacements(){
 for(int s=0;s<nshapes;s++){int w=0,h=0;for(int i=0;i<7;i++){if(base[s][i][0]>w)w=base[s][i][0];if(base[s][i][1]>h)h=base[s][i][1];}
  for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){int cells[7];for(int i=0;i<7;i++)cells[i]=(base[s][i][1]+dy)*N+(base[s][i][0]+dx);
   qsort(cells,7,sizeof(int),cmpi);int dup=0;for(int k=0;k<ns&&!dup;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i]!=cells[i]){eq=0;break;}if(eq)dup=1;}
   if(dup)continue;memcpy(seen[ns],cells,sizeof(cells));ns++;
   for(int i=0;i<7;i++)pcell[nP][i]=cells[i];nP++;}}
 for(int c=0;c<CELLS;c++){cellPN[c]=0;}
 for(int p=0;p<nP;p++)for(int i=0;i<7;i++)cellPN[pcell[p][i]]++;
 for(int c=0;c<CELLS;c++)cellPL[c]=malloc(sizeof(int)*(cellPN[c]+1));
 static int pos[CELLS];
 for(int c=0;c<CELLS;c++)pos[c]=0;
 for(int p=0;p<nP;p++)for(int i=0;i<7;i++){int c=pcell[p][i];cellPL[c][pos[c]++]=p;}
}
static void placeP(int p){
 stamp++;
 for(int i=0;i<7;i++){int c=pcell[p][i];int *L=cellPL[c];int m=cellPN[c];
   for(int t=0;t<m;t++){int q=L[t];if(mark[q]==stamp)continue;mark[q]=stamp;
     for(int k=0;k<7;k++){int cc=pcell[q][k];if(fre[cc])ncnt[cc]--;}}}
 for(int i=0;i<7;i++)fre[pcell[p][i]]=0;
}
static void unplaceP(int p){
 stamp++;
 for(int i=0;i<7;i++)fre[pcell[p][i]]=1;
 for(int i=0;i<7;i++){int c=pcell[p][i];int *L=cellPL[c];int m=cellPN[c];
   for(int t=0;t<m;t++){int q=L[t];if(mark[q]==stamp)continue;mark[q]=stamp;
     for(int k=0;k<7;k++){int cc=pcell[q][k];if(fre[cc])ncnt[cc]++;}}}
}
static void placeHole(int c){
 stamp++;
 {int *L=cellPL[c];int m=cellPN[c];
   for(int t=0;t<m;t++){int q=L[t];if(mark[q]==stamp)continue;mark[q]=stamp;
     for(int k=0;k<7;k++){int cc=pcell[q][k];if(fre[cc])ncnt[cc]--;}}}
 fre[c]=0;
}
static void unplaceHole(int c){
 stamp++;
 fre[c]=1;
 {int *L=cellPL[c];int m=cellPN[c];
   for(int t=0;t<m;t++){int q=L[t];if(mark[q]==stamp)continue;mark[q]=stamp;
     for(int k=0;k<7;k++){int cc=pcell[q][k];if(fre[cc])ncnt[cc]++;}}}
}
static void record(){if(stackN>bestN){bestN=stackN;memcpy(bestSol,stackP,sizeof(int)*stackN);
  fprintf(stderr,"best %d (t=%.2f nodes=%lld holes=%d)\n",bestN,elapsed(),nodes,holesUsed);}}
static int findMRV(int *outn){
 int best=-1,bn=1000;
 for(int c=0;c<CELLS;c++){if(!fre[c])continue;int v=ncnt[c];if(v<bn){bn=v;best=c;if(v==0)break;}}
 *outn=bn;return best;
}
static void dfs(int maxholes){
 nodes++;
 if((nodes&1023)==0){if(elapsed()>tlimit){stopFlag=1;return;}}
 int nn; int j=findMRV(&nn);
 if(j<0){record();return;}
 if(nn==0){
   if(holesUsed<maxholes){holesUsed++;placeHole(j);dfs(maxholes);unplaceHole(j);holesUsed--;}
   return;
 }
 int *L=cellPL[j];int m=cellPN[j];
 for(int t=0;t<m;t++){int p=L[t];int ok=1;
   for(int k=0;k<7;k++)if(!fre[pcell[p][k]]){ok=0;break;}
   if(!ok)continue;
   placeP(p);stackP[stackN++]=p;record();
   dfs(maxholes);
   stackN--;unplaceP(p);
   if(stopFlag)return;
 }
 if(holesUsed<maxholes){holesUsed++;placeHole(j);dfs(maxholes);unplaceHole(j);holesUsed--;}
}
int main(int argc,char**argv){
 tlimit=argc>1?atof(argv[1]):10.0; int maxholes=argc>2?atoi(argv[2]):4;
 clock_gettime(CLOCK_MONOTONIC,&t0);
 genShapes();genPlacements();
 fprintf(stderr,"shapes %d placements %d\n",nshapes,nP);
 for(int c=0;c<CELLS;c++)fre[c]=1;
 for(int p=0;p<nP;p++)for(int i=0;i<7;i++)ncnt[pcell[p][i]]++;
 for(int c=0;c<CELLS;c++)ncnt[c]=0;
 for(int p=0;p<nP;p++)for(int i=0;i<7;i++)ncnt[pcell[p][i]]++;
 memset(mark,0,sizeof(mark));
 stackN=0;bestN=0;holesUsed=0;
 dfs(maxholes);
 fprintf(stderr,"done nodes=%lld best=%d t=%.2f\n",nodes,bestN,elapsed());
 FILE*f=fopen("best_sol.txt","w");
 for(int k=0;k<bestN;k++){int p=bestSol[k];for(int i=0;i<7;i++){int c=pcell[p][i];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
 fclose(f);return 0;
}
