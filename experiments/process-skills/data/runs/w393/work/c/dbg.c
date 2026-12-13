#include <stdio.h>
#include <string.h>
int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int main(){
  int sh[8][7][2];int ns=0;int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int t=0;t<4;t++){
    int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    memcpy(cur,nx,sizeof(cur));
    for(int refl=0;refl<2;refl++){
      int mnx=100,mny=100;int tmp[7][2];
      for(int i=0;i<7;i++){tmp[i][0]=refl?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];if(tmp[i][0]<mnx)mnx=tmp[i][0];if(tmp[i][1]<mny)mny=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mnx;tmp[i][1]-=mny;}
      int dup2=0;
      for(int s=0;s<ns;s++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(sh[s][i][0]==tmp[j][0]&&sh[s][i][1]==tmp[j][1])cnt++;if(cnt==7)dup2=1;}
      if(!dup2){for(int i=0;i<7;i++){sh[ns][i][0]=tmp[i][0];sh[ns][i][1]=tmp[i][1];}ns++;}
    }
  }
  printf("ns=%d\n",ns);
  for(int s=0;s<ns;s++){printf("shape %d:",s);for(int i=0;i<7;i++)printf(" (%d,%d)",sh[s][i][0],sh[s][i][1]);printf("\n");}
  return 0;
}
