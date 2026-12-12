#include <stdio.h>
#include <stdlib.h>
#define N 20
typedef unsigned char u8;
u8 L[N][N];
int pair2(const u8*a,const u8*b){int p[N],cnt=0;for(int c=0;c<N;c++)p[b[c]]=c;for(int c=0;c<N;c++){int d=p[a[c]];if(d>c&&p[a[d]]==c)cnt++;}return cnt;}
int main(int argc,char**argv){FILE*f=fopen(argv[1],"r");if(!f)return 1;for(int i=0;i<N;i++)for(int j=0;j<N;j++){int v;if(fscanf(f,"%d",&v)!=1)return 1;L[i][j]=v;}fclose(f);int t=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)t+=pair2(L[i],L[j]);printf("SCORE %d\n",t);return 0;}
