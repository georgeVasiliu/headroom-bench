#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 47
#define NC (N*N)
static const int SH[8][7][2]={
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
int rows[40000*7];int P;
int cellStart[NC+1];int cellList[40000*7];
int alive[40000];int colsize[NC];
int main(){
 P=0;
 for(int s=0;s<8;s++){int mx=0,my=0;
  for(int i=0;i<7;i++){if(SH[s][i][0]>mx)mx=SH[s][i][0];if(SH[s][i][1]>my)my=SH[s][i][1];}
  for(int oy=0;oy+my<N;oy++)for(int ox=0;ox+mx<N;ox++){
   for(int i=0;i<7;i++){int x=ox+SH[s][i][0],y=oy+SH[s][i][1];rows[P*7+i]=y*N+x;}
   P++;}}
 printf("P=%d\n",P);
 int cnt[NC];memset(cnt,0,sizeof cnt);
 for(int p=0;p<P;p++)for(int i=0;i<7;i++)cnt[rows[p*7+i]]++;
 int acc=0;for(int c=0;c<NC;c++){cellStart[c]=acc;acc+=cnt[c];}cellStart[NC]=acc;
 int fillp[NC];memset(fillp,0,sizeof fillp);
 for(int p=0;p<P;p++)for(int i=0;i<7;i++){int c=rows[p*7+i];cellList[cellStart[c]+fillp[c]++]=p;}
 for(int c=0;c<NC;c++){colsize[c]=cellStart[c+1]-cellStart[c];alive[c]=0;}
 for(int p=0;p<P;p++)alive[p]=1;
 // place row 0
 int p=0;
 for(int i=0;i<7;i++){int cell=rows[p*7+i];
   for(int k=cellStart[cell];k<cellStart[cell+1];k++){int q=cellList[k];
     if(alive[q]){alive[q]=0;for(int j=0;j<7;j++)colsize[rows[q*7+j]]--;}}}
 printf("alive rows covering cell1: ");
 int c1=0,c1a=0;
 for(int k=cellStart[1];k<cellStart[2];k++){c1++; if(alive[cellList[k]]){c1a++;}}
 printf("%d of %d\n",c1a,c1);
 printf("colsize1=%d\n",colsize[1]);
 int cov=0;
 for(int k=cellStart[1];k<cellStart[2];k++){int q=cellList[k];int has0=0;for(int j=0;j<7;j++)if(rows[q*7+j]==0)has0=1;cov+=has0;}
 printf("rows covering 1 and 0: %d\n",cov);
 return 0;}
