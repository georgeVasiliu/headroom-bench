#include <stdio.h>
#include <string.h>
int shapes[8][7][2]; int ns=8;
int main(){
 int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int cur[7][2]; memcpy(cur,P,sizeof(P)); ns=0;
 for(int r=0;r<4;r++){
   for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
   for(int m=0;m<2;m++){
     int t[7][2]; int mx=99,my=99;
     for(int i=0;i<7;i++){t[i][0]=m? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1]; if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
     for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
     int dup=0;
     for(int k=0;k<ns;k++){int ok=1; for(int i=0;i<7;i++){int f=0; for(int j=0;j<7;j++) if(shapes[k][j][0]==t[i][0]&&shapes[k][j][1]==t[i][1]){f=1;break;} if(!f){ok=0;break;}} if(ok)dup=1;}
     if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=t[i][0];shapes[ns][i][1]=t[i][1];} ns++; }
   }
 }
 printf("ns=%d\n",ns);
 for(int k=0;k<ns;k++){printf("%d:",k);for(int i=0;i<7;i++)printf(" (%d,%d)",shapes[k][i][0],shapes[k][i][1]);printf("\n");}
}
