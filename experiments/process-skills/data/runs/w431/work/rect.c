#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int sh[8][7][2]; int nsh=0;
int W,H;
int *cellP[4000]; int cellCnt[4000];
int *pl; int np;
char used[4000];
long nodes,limit; int found;
int solStack[600][7]; int sn;
void normshape(int s[7][2],int out[7][2]){int mx=100,my=100;for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx;out[i][1]=s[i][1]-my;}}
int isdup(int o[7][2]){int a[7],b[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*10+o[i][1];
 for(int s=0;s<nsh;s++){for(i=0;i<7;i++)b[i]=sh[s][i][0]*10+sh[s][i][1];
  int ua[7],ub[7];memcpy(ua,a,sizeof a);memcpy(ub,b,sizeof b);
  for(i=0;i<7;i++)for(j=i+1;j<7;j++){if(ua[j]<ua[i]){int t=ua[i];ua[i]=ua[j];ua[j]=t;}if(ub[j]<ub[i]){int t=ub[i];ub[i]=ub[j];ub[j]=t;}}
  int e=1;for(i=0;i<7;i++)if(ua[i]!=ub[i])e=0; if(e)return 1;}
 return 0;}
void genshapes(){int cur[7][2],o[7][2],i;
 for(i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
 for(int r=0;r<4;r++){int t[7][2];for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}memcpy(cur,t,sizeof t);
  normshape(cur,o);if(!isdup(o)){memcpy(sh[nsh],o,sizeof o);nsh++;}
  int m[7][2];for(i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}normshape(m,o);if(!isdup(o)){memcpy(sh[nsh],o,sizeof o);nsh++;}}}
int bestcnt;
int rect(int w,int h,long lim){
  W=w;H=h;np=0;nodes=0;limit=lim;found=0;sn=0;
  for(int i=0;i<w*h;i++)cellCnt[i]=0;
  pl=malloc(sizeof(int)*7*20000);
  for(int s=0;s<nsh;s++){int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
   for(int ty=0;ty+mh<h;ty++)for(int tx=0;tx+mw<w;tx++){int*pp=pl+np*7;
    for(int i=0;i<7;i++){pp[i]=(ty+sh[s][i][1])*w+tx+sh[s][i][0];}
    for(int i=0;i<7;i++){if(cellCnt[pp[i]]==0)cellP[pp[i]]=malloc(sizeof(int)*4000);cellP[pp[i]][cellCnt[pp[i]]++]=np;}
    np++;}}
  memset(used,0,w*h);
  // dfs
  int total=w*h;
  long st=0;
  // iterative via recursion using explicit stack
  // simple recursive function
  struct F; 
  int dfs(int cov);
  // use a nested function via goto? do recursion with static function
  return 0;
}
int main(){genshapes();printf("nsh=%d\n",nsh);return 0;}
