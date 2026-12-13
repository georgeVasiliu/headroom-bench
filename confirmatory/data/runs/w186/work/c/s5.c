#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N],kk[N][N];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)fscanf(f,"%d",&L[i][j]);
  fclose(f);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){if(i==j){kk[i][j]=0;continue;}
    int pos[N],perm[N];
    for(int c=0;c<N;c++)pos[L[i][c]]=c;
    for(int a=0;a<N;a++)perm[a]=L[j][pos[a]];
    int cnt=0;for(int a=0;a<N;a++)if(perm[a]!=a&&perm[perm[a]]==a)cnt++;
    kk[i][j]=cnt/2;
  }
  int tot=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)tot+=kk[i][j];
  /* max 5-subset sum */
  int best=0;int bset[5];
  int s[5];
  for(s[0]=0;s[0]<N;s[0]++)for(s[1]=s[0]+1;s[1]<N;s[1]++)for(s[2]=s[1]+1;s[2]<N;s[2]++)for(s[3]=s[2]+1;s[3]<N;s[3]++)for(s[4]=s[3]+1;s[4]<N;s[4]++){
    int sm=0;
    for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)sm+=kk[s[a]][s[b]];
    if(sm>best){best=sm;memcpy(bset,s,sizeof(s));}
  }
  printf("total %d max5 %d (rows %d %d %d %d %d) bound %d\n",tot,best,bset[0],bset[1],bset[2],bset[3],bset[4],19*best);
  /* also max 4-subset */
  int b4=0;
  for(s[0]=0;s[0]<N;s[0]++)for(s[1]=s[0]+1;s[1]<N;s[1]++)for(s[2]=s[1]+1;s[2]<N;s[2]++)for(s[3]=s[2]+1;s[3]<N;s[3]++){
    int sm=0;for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)sm+=kk[s[a]][s[b]];
    if(sm>b4)b4=sm;
  }
  printf("max4 %d\n",b4);
  /* degree distribution */
  int deg[11];memset(deg,0,sizeof(deg));
  for(int i=0;i<N;i++){int d=0;for(int j=0;j<N;j++)if(i!=j)d+=kk[i][j];printf("row %d sum %d\n",i,d);}
  return 0;
}
