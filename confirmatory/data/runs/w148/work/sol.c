#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,ncells;
#define MAXPL 40000
#define MAXCELL 8192
typedef struct { int c[7]; } Pl;
Pl pl[MAXPL]; int npl=0;
int cellstart[MAXCELL+1]; int cellpl[MAXPL*7];
int cov[MAXCELL];
int shape[8][7][2]; int nsh;
int *ord; // ordering of cells (row major)
int bestcnt=0; int bestplace[400][7]; int bestn=0;
int curplace[400][7]; int curcnt=0;
long long nodes=0; double tlimit=10; clock_t t0;
int holes=0;
int bestholes[400];
void norm(int s[7][2], int out[7][2]){int mx=1<<30,my=1<<30,i;for(i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<7;i++){out[i][0]=s[i][0]-mx;out[i][1]=s[i][1]-my;}}
void gen(){int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int cur[7][2],t[7][2],i,j;for(i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}nsh=0;
 for(int r=0;r<4;r++){for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}for(i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
  for(int m=0;m<2;m++){int s2[7][2];for(i=0;i<7;i++){s2[i][0]=m?-cur[i][0]:cur[i][0];s2[i][1]=cur[i][1];}int o[7][2];norm(s2,o);int dup=0;
   for(int k=0;k<nsh;k++){int cnt=0;for(i=0;i<7;i++)for(j=0;j<7;j++)if(o[i][0]==shape[k][j][0]&&o[i][1]==shape[k][j][1]){cnt++;break;}if(cnt==7)dup=1;}
   if(!dup){for(i=0;i<7;i++){shape[nsh][i][0]=o[i][0];shape[nsh][i][1]=o[i][1];}nsh++;}}}}
int freecnt;
void savebest(){
  bestcnt=curcnt; FILE*f=fopen("best.txt","w");
  for(int i=0;i<curcnt;i++){for(int j=0;j<7;j++){int c=curplace[i][j];fprintf(f,"%d %d ",c%W,c/W);}fprintf(f,"\n");}
  fclose(f);
  fprintf(stderr,"new best %d (holes %d) nodes %lld time %.2f\n",bestcnt,ncells-7*bestcnt, nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
}
int *candbuf; int ncb;
int cap=0;
void rec(int pos,int freec){
  nodes++;
  if((nodes&0xFFFFF)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){ printf("TIMEOUT\n"); exit(0);} }
  int ub=curcnt+freec/7;
  if(ub<=bestcnt) return;
  if(freec<7){ if(curcnt>bestcnt) savebest(); return; }
  while(pos<ncells && cov[pos]) pos++;
  if(pos>=ncells){ if(curcnt>bestcnt) savebest(); return; }
  // candidates covering pos
  int s=cellstart[pos],e=cellstart[pos+1];
  for(int k=s;k<e;k++){
    int p=cellpl[k]; Pl*pp=&pl[p]; int ok=1;
    for(int j=0;j<7;j++) if(cov[pp->c[j]]){ok=0;break;}
    if(!ok) continue;
    for(int j=0;j<7;j++) cov[pp->c[j]]=1;
    for(int j=0;j<7;j++) curplace[curcnt][j]=pp->c[j];
    curcnt++;
    rec(pos+1,freec-7);
    curcnt--;
    for(int j=0;j<7;j++) cov[pp->c[j]]=0;
  }
  // skip pos
  cov[pos]=2; rec(pos+1,freec-1); cov[pos]=0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]); tlimit=atof(argv[3]);
  gen(); ncells=W*H;
  for(int s=0;s<nsh;s++){int mw=0,mh=0;for(int i=0;i<7;i++){if(shape[s][i][0]>mw)mw=shape[s][i][0];if(shape[s][i][1]>mh)mh=shape[s][i][1];}
    for(int ox=0;ox+mw<W;ox++)for(int oy=0;oy+mh<H;oy++){for(int i=0;i<7;i++)pl[npl].c[i]=(oy+shape[s][i][1])*W+(ox+shape[s][i][0]);npl++;}}
  // build CSR
  int *cnt=calloc(ncells+1,sizeof(int));
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cnt[pl[p].c[j]]++;
  cellstart[0]=0; for(int i=0;i<ncells;i++)cellstart[i+1]=cellstart[i]+cnt[i];
  int *fill=calloc(ncells,sizeof(int));
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++){int c=pl[p].c[j];cellpl[cellstart[c]+fill[c]++]=p;}
  memset(cov,0,sizeof(int)*ncells);
  t0=clock();
  rec(0,ncells);
  printf("BEST %d\n",bestcnt);
  return 0;
}
