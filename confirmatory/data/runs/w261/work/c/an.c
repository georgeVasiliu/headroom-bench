#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n,L[32][32];
int t[32][32];
int main(int argc,char**argv){
  n=atoi(argv[1]); FILE*f=fopen(argv[2],"r"); for(int i=0;i<n;i++)for(int j=0;j<n;j++)fscanf(f,"%d",&L[i][j]); fclose(f);
  long tot=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int p[32]; for(int c=0;c<n;c++)p[L[i][c]]=L[j][c];
    int tt=0; for(int x=0;x<n;x++){int y=p[x]; if(y>x&&p[y]==x)tt++;}
    t[i][j]=t[j][i]=tt; tot+=tt;
  }
  printf("total=%ld\n",tot);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%2d ",i==j?-1:t[i][j]);printf("\n");}
  /* histogram of t values */
  int h[32]={0}; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)h[t[i][j]]++;
  for(int k=0;k<=n/2;k++) if(h[k]) printf("t=%d : %d pairs\n",k,h[k]);
  return 0;
}
