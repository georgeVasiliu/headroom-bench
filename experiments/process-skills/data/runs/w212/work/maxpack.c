#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXW 20
#define MAXH 20
int W,H,N;
int shapes[8][7][2]; int nsh;
int pl[200000][7]; int npl;
int plmask_cell[200000][7];
int bycell[400][4000]; int nbycell[400];
int cover[400];
int best;
int bestsel[400], cursel[400], ncur;
int cells_left;

int cmp(const void*a,const void*b){return 0;}

void gen(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0;
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int tmp[7][2];
      for(int i=0;i<7;i++){tmp[i][0]=cur[i][0];tmp[i][1]=cur[i][1];}
      if(f)for(int i=0;i<7;i++)tmp[i][0]=-tmp[i][0];
      int mnx=100,mny=100;
      for(int i=0;i<7;i++){if(tmp[i][0]<mnx)mnx=tmp[i][0];if(tmp[i][1]<mny)mny=tmp[i][1];}
      int sh[7][2];
      for(int i=0;i<7;i++){sh[i][0]=tmp[i][0]-mnx;sh[i][1]=tmp[i][1]-mny;}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(sh[j][0]<sh[i][0]||(sh[j][0]==sh[i][0]&&sh[j][1]<sh[i][1])){int a=sh[i][0],b=sh[i][1];sh[i][0]=sh[j][0];sh[i][1]=sh[j][1];sh[j][0]=a;sh[j][1]=b;}
      }
      int dup=0;
      for(int k=0;k<ns;k++){int same=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=sh[i][0]||seen[k][i][1]!=sh[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=sh[i][0];seen[ns][i][1]=sh[i][1];}ns++;}
    }
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
  }
  nsh=ns;
  for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shapes[k][i][0]=seen[k][i][0];shapes[k][i][1]=seen[k][i][1];}
}

void build(){
  npl=0;
  for(int k=0;k<nsh;k++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[k][i][0]>w)w=shapes[k][i][0];if(shapes[k][i][1]>h)h=shapes[k][i][1];}
    w++;h++;
    for(int ox=0;ox+w<=W;ox++)for(int oy=0;oy+h<=H;oy++){
      for(int i=0;i<7;i++){pl[npl][i]=(oy+shapes[k][i][1])*W+ox+shapes[k][i][0];}
      npl++;
    }
  }
  for(int c=0;c<N;c++)nbycell[c]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){bycell[pl[p][i]][nbycell[pl[p][i]]++]=p;}
}

int maxdepth;
void rec(int nused,int left){
  if(nused+left/7<=best)return;
  int c=-1,bc=-1;
  for(int i=0;i<N;i++)if(cover[i]<0){
    int cnt=0;
    for(int j=0;j<nbycell[i];j++){int p=bycell[i][j];int ok=1;for(int k=0;k<7;k++)if(cover[pl[p][k]]>=0){ok=0;break;}if(ok)cnt++;}
    if(cnt==0){ if(c<0){c=i;} continue;}
    if(bc<0||cnt<bc){bc=cnt;c=i;if(cnt==1)break;}
  }
  if(c<0||bc<0){
    if(nused>best){best=nused;for(int i=0;i<ncur;i++)bestsel[i]=cursel[i];}
    return;
  }
  // option: leave c empty
  cover[c]=-2; rec(nused,left-1); cover[c]=-1;
  for(int j=0;j<nbycell[c];j++){
    int p=bycell[c][j];int ok=1;for(int k=0;k<7;k++)if(cover[pl[p][k]]>=0){ok=0;break;}
    if(!ok)continue;
    for(int k=0;k<7;k++)cover[pl[p][k]]=p;
    cursel[ncur++]=p;
    rec(nused+1,left-7);
    ncur--;
    for(int k=0;k<7;k++)cover[pl[p][k]]=-1;
  }
}

int main(int argc,char**argv){
  gen();
  int ws[]={7,8,9,10,11,12,13,14};
  for(int wi=0;wi<8;wi++){
    int w=ws[wi];
    for(int h=w;h<=w+3;h++){
      W=w;H=h;N=W*H;
      build();
      for(int i=0;i<N;i++)cover[i]=-1;
      best=0;ncur=0;
      rec(0,N);
      printf("%dx%d area=%d max=%d upper=%d\n",w,h,N,best,N/7);
      fflush(stdout);
    }
  }
  return 0;
}
