#include <stdio.h>
#include <string.h>
#define N 77
int a[N][N],e[N][N],cn[N][N];
int main(int c,char**v){FILE*f=fopen(v[1],"r");int u,w,m=0;memset(a,0,sizeof a);
while(fscanf(f,"%d %d",&u,&w)==2){a[u][w]=a[w][u]=1;m++;}
printf("edges %d\n",m);
for(int x=0;x<N;x++)for(int y=x+1;y<N;y++){int k=0;for(int z=0;z<N;z++)if(a[x][z]&&a[y][z])k++;if(k>1){printf("C4 %d %d common %d\n",x,y,k);return 1;}}
printf("no C4\n");return 0;}
