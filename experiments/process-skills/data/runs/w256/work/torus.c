#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int p,q,NC2,NPL;
static int PL[4000][7];
static int occ[400], cnt[400];
static int usedp[400]; int nused;
static int nodes, nodelimit;
static int found=0;
static int cstart[401],clist[4000];
static int dfs(){
  if(nused*7==NC2) return 1;
  if(nodes++>nodelimit) return 0;
  int bestc=-1,bestv=1000;
  for(int c=0;c<NC2;c++) if(!occ[c]&&cnt[c]<bestv){bestv=cnt[c];bestc=c;}
  if(bestc<0) return 0;
  if(bestv==0) return 0;
  for(int t=cstart[bestc];t<cstart[bestc+1];t++){int pp=clist[t]; if(occ[PL[pp][0]]) continue;
    int good=1; for(int k=0;k<7;k++) if(occ[PL[pp][k]]){good=0;break;}
    if(!good) continue;
    for(int k=0;k<7;k++) occ[PL[pp][k]]=1;
    usedp[nused++]=pp;
    if(dfs()) return 1;
    nused--;
    for(int k=0;k<7;k++) occ[PL[pp][k]]=0;
    if(nodes>nodelimit) return 0;
  }
  return 0;
}
int main(){
  int shapes[8][7][2]; int ns=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int tmp[7][2]; for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    memcpy(cur,tmp,sizeof tmp);
    for(int m=0;m<2;m++){
      int c2[7][2]; for(int i=0;i<7;i++){c2[i][0]= m? -cur[i][0]:cur[i][0]; c2[i][1]=cur[i][1];}
      int mnx=100,mny=100; for(int i=0;i<7;i++){if(c2[i][0]<mnx)mnx=c2[i][0];if(c2[i][1]<mny)mny=c2[i][1];}
      int dup=0;
      for(int k=0;k<ns;k++){int ok=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++) if(shapes[k][j][0]==c2[i][0]-mnx&&shapes[k][j][1]==c2[i][1]-mny){f=1;break;} if(!f){ok=0;break;}} if(ok){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=c2[i][0]-mnx;shapes[ns][i][1]=c2[i][1]-mny;} ns++; }
    }
  }
  for(int a=4;a<=30;a++) for(int b=a;b<=30;b++){
    if(a*b%7) continue; if(a*b>260) continue;
    p=a;q=b;NC2=p*q;
    // torus placements
    NPL=0;
    for(int s=0;s<ns;s++) for(int oy=0;oy<q;oy++) for(int ox=0;ox<p;ox++){
      int ok=1;
      for(int i=0;i<7;i++){int x=(shapes[s][i][0]+ox)%p, y=(shapes[s][i][1]+oy)%q; PL[NPL][i]=y*p+x;}
      // check distinct
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(PL[NPL][i]==PL[NPL][j]) ok=0;
      if(ok) NPL++;
    }
    int tc[400]; memset(tc,0,sizeof tc);
    for(int i=0;i<NPL;i++) for(int k=0;k<7;k++) tc[PL[i][k]]++;
    cstart[0]=0; for(int i=0;i<NC2;i++) cstart[i+1]=cstart[i]+tc[i];
    memset(tc,0,sizeof tc);
    for(int i=0;i<NPL;i++) for(int k=0;k<7;k++){int c=PL[i][k]; clist[cstart[c]+tc[c]++]=i;}
    memset(occ,0,sizeof occ); nused=0; nodes=0; nodelimit=200000;
    for(int c=0;c<NC2;c++) cnt[c]=cstart[c+1]-cstart[c];
    int r=dfs();
    printf("torus %dx%d : %s (nodes %d)\n",p,q,r?"TILABLE":"no",nodes); fflush(stdout);
  }
  return 0;
}
