#include <stdio.h>
#define N 7
#define PS 7
int ori[8][PS][2]; int nori=0;
int main(){
 int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int cand[8][PS][2]; int n=0; int cur[PS][2],tmp[PS][2];
 for(int i=0;i<PS;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
 for(int r=0;r<4;r++){
   for(int i=0;i<PS;i++){int x=cur[i][0],y=cur[i][1];tmp[i][0]=y;tmp[i][1]=-x;}
   for(int i=0;i<PS;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
   for(int m=0;m<2;m++){
     int q[PS][2];
     for(int i=0;i<PS;i++){q[i][0]=m?-cur[i][0]:cur[i][0];q[i][1]=cur[i][1];}
     int mx=100,my=100;
     for(int i=0;i<PS;i++){if(q[i][0]<mx)mx=q[i][0];if(q[i][1]<my)my=q[i][1];}
     for(int i=0;i<PS;i++){q[i][0]-=mx;q[i][1]-=my;}
     for(int i=0;i<PS;i++)for(int j=i+1;j<PS;j++) if(q[j][0]<q[i][0]||(q[j][0]==q[i][0]&&q[j][1]<q[i][1])){int a=q[i][0],b=q[i][1];q[i][0]=q[j][0];q[i][1]=q[j][1];q[j][0]=a;q[j][1]=b;}
     int dup=0; for(int k=0;k<n;k++){int same=1;for(int i=0;i<PS;i++) if(cand[k][i][0]!=q[i][0]||cand[k][i][1]!=q[i][1]) same=0; if(same)dup=1;}
     if(!dup){for(int i=0;i<PS;i++){cand[n][i][0]=q[i][0];cand[n][i][1]=q[i][1];}n++;}
   }
 }
 nori=n; printf("n=%d\n",n);
 for(int k=0;k<n;k++){printf("o%d:",k);for(int i=0;i<PS;i++)printf(" (%d,%d)",cand[k][i][0],cand[k][i][1]);printf("\n");}
}
