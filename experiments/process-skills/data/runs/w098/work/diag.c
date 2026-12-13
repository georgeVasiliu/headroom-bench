#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n;int L[32][32],A[32][32];
int trow(int M[32][32],int r1,int r2){int pos[32],c,d,s=0;for(c=0;c<n;c++)pos[M[r1][c]]=c;for(c=0;c<n;c++){d=pos[M[r2][c]];if(d>c&&pos[M[r2][d]]==c)s++;}return s;}
int total(int M[32][32]){int s=0,r1,r2;for(r1=0;r1<n;r1++)for(r2=r1+1;r2<n;r2++)s+=trow(M,r1,r2);return s;}
int main(int c,char**v){n=atoi(v[1]);FILE*f=fopen(v[2],"r");for(int i=0;i<n;i++)for(int j=0;j<n;j++)fscanf(f,"%d",&L[i][j]);
 int base=total(L);printf("base %d\n",base);int best=base,bc=0;
 for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){
   int pos[32],sig[32],seen[32];for(int c2=0;c2<n;c2++)pos[L[r1][c2]]=c2;
   for(int c2=0;c2<n;c2++)sig[c2]=pos[L[r2][c2]];
   memset(seen,0,sizeof(seen));
   for(int c2=0;c2<n;c2++)if(!seen[c2]){int cyc[32],len=0,i=c2;while(!seen[i]){seen[i]=1;cyc[len++]=i;i=sig[i];}
     if(len>=2){memcpy(A,L,sizeof(L));for(int k=0;k<len;k++){int cc=cyc[k];int t=A[r1][cc];A[r1][cc]=A[r2][cc];A[r2][cc]=t;}
       int val=total(A);if(val>best){best=val;bc=1;printf("improve %d rows %d %d len %d\n",val,r1,r2,len);} }
   }
 }
 printf("bestmove %d\n",best);return 0;}
