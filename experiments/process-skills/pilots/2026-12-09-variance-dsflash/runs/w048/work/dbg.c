#include <stdio.h>
#include <string.h>
#define N 20
static int S[N][N],IV[N][N];
static int pc(int a,int b){int pi[N],c,k=0;for(c=0;c<N;c++)pi[c]=IV[a][S[b][c]];
 for(c=0;c<N;c++){int p=pi[c];if(p!=c&&pi[p]==c)k++;}return k>>1;}
int main(){FILE*f=fopen("dihedral.txt","r");for(int r=0;r<N;r++)for(int c=0;c<N;c++)fscanf(f,"%d",&S[r][c]);
 for(int r=0;r<N;r++)for(int c=0;c<N;c++)IV[r][S[r][c]]=c;
 int tot=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)tot+=pc(i,j);
 printf("tot %d\n",tot);
 // try a swap: rows 0,1 on cycle of pi
 int r1=0,r2=1,pi[N];for(int c=0;c<N;c++)pi[c]=IV[r1][S[r2][c]];
 for(int c=0;c<N;c++)printf("%d ",pi[c]);printf("\n");
 // find first 2-cycle
 for(int c=0;c<N;c++)if(pi[c]!=c&&pi[pi[c]]==c){int c2=pi[c];
   int t=S[r1][c];S[r1][c]=S[r2][c];S[r2][c]=t;
   t=S[r1][c2];S[r1][c2]=S[r2][c2];S[r2][c2]=t;
   for(int cc=0;cc<N;cc++){IV[r1][S[r1][cc]]=cc;IV[r2][S[r2][cc]]=cc;}
   int nt=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)nt+=pc(i,j);
   printf("after %d (delta %d) cols %d %d\n",nt,nt-tot,c,c2);break;}
 return 0;}
