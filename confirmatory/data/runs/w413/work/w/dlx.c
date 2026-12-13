#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static const int N=47;
typedef unsigned long long u64;
u64 rows[64];
int best=0; int bestskip[8]; int bestpieces;
// placements
#define MAXP 40000
int pcnt=0;
int pcell[MAXP][7];
int *cellp[2209]; int cellpc[2209]; int cellcap[2209];
int cellidx(int x,int y){return y*N+x;}
int base[8][7][2];
int nshapes=0;
int shapes[8][7][2];
int normsh[8][7][2];
void normshp(int s){
  int mx=99,my=99;
  for(int i=0;i<7;i++){ if(shapes[s][i][0]<mx)mx=shapes[s][i][0]; if(shapes[s][i][1]<my)my=shapes[s][i][1];}
  for(int i=0;i<7;i++){normsh[s][i][0]=shapes[s][i][0]-mx;normsh[s][i][1]=shapes[s][i][1]-my;}
}
int same(int a,int b){
  int ca[7],cb[7];
  for(int i=0;i<7;i++){ca[i]=normsh[a][i][0]*100+normsh[a][i][1];cb[i]=normsh[b][i][0]*100+normsh[b][i][1];}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(ca[i]>ca[j]){int t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[i]>cb[j]){int t=cb[i];cb[i]=cb[j];cb[j]=t;}}
  for(int i=0;i<7;i++) if(ca[i]!=cb[i]) return 0;
  return 1;
}
int main(int argc,char**argv){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  // generate 8 orientations
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  int cand[16][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){cand[nc][i][0]=cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    for(int i=0;i<7;i++){cand[nc][i][0]=-cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
  }
  for(int c=0;c<nc;c++){
    int dup=0;
    for(int s=0;s<nshapes&&!dup;s++){ 
      // compare cand[c] to shapes[s]
      int mx=99,my=99; for(int i=0;i<7;i++){if(cand[c][i][0]<mx)mx=cand[c][i][0];if(cand[c][i][1]<my)my=cand[c][i][1];}
      int a[7],b[7];
      for(int i=0;i<7;i++){a[i]=(cand[c][i][0]-mx)*100+(cand[c][i][1]-my);b[i]=shapes[s][i][0]*100+shapes[s][i][1];}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(a[i]>a[j]){int t=a[i];a[i]=a[j];a[j]=t;}if(b[i]>b[j]){int t=b[i];b[i]=b[j];b[j]=t;}}
      int eq=1; for(int i=0;i<7;i++) if(a[i]!=b[i]) eq=0;
      if(eq)dup=1;
    }
    if(dup) continue;
    int mnx=99,mny=99; for(int i=0;i<7;i++){if(cand[c][i][0]<mnx)mnx=cand[c][i][0];if(cand[c][i][1]<mny)mny=cand[c][i][1];}
    for(int i=0;i<7;i++){shapes[nshapes][i][0]=cand[c][i][0]-mnx;shapes[nshapes][i][1]=cand[c][i][1]-mny;}
    nshapes++;
  }
  fprintf(stderr,"nshapes=%d\n",nshapes);
  for(int s=0;s<nshapes;s++){
    int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int dy=0;dy+h<N;dy++)for(int dx=0;dx+w<N;dx++){
      if(pcnt>=MAXP){fprintf(stderr,"overflow\n");return 1;}
      for(int i=0;i<7;i++) pcell[pcnt][i]=cellidx(dx+shapes[s][i][0],dy+shapes[s][i][1]);
      pcnt++;
    }
  }
  fprintf(stderr,"placements=%d\n",pcnt);
  for(int i=0;i<2209;i++){cellp[i]=malloc(sizeof(int)*200);cellpc[i]=0;}
  for(int p=0;p<pcnt;p++)for(int i=0;i<7;i++){int c=pcell[p][i];cellp[c][cellpc[c]++]=p;}
  // search
  // simple: find first empty cell row-major, try placements, allow skip up to 4
  // iterative recursion
  printf("%d\n",pcnt);
  return 0;
}
