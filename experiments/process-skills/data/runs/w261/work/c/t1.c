#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n=12,L[24][24];
int islatin(){ for(int i=0;i<n;i++){int s[24]={0};for(int j=0;j<n;j++)s[L[i][j]]++;for(int k=0;k<n;k++)if(s[k]!=1)return 0;} for(int j=0;j<n;j++){int s[24]={0};for(int i=0;i<n;i++)s[L[i][j]]++;for(int k=0;k<n;k++)if(s[k]!=1)return 0;} return 1;}
long sc(){ long t=0; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int p[24];for(int c=0;c<n;c++)p[L[i][c]]=L[j][c];for(int x=0;x<n;x++){int y=p[x];if(y>x&&p[y]==x)t++;}} return t;}
int main(){
  FILE*f=fopen("/work/c/d12.txt","r"); for(int i=0;i<n;i++)for(int j=0;j<n;j++)fscanf(f,"%d",&L[i][j]); fclose(f);
  printf("latin=%d score=%ld\n",islatin(),sc());
  /* pick rows 0,1, do full cycle switch (all cycles) */
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int p[24]; for(int c=0;c<n;c++)p[L[i][c]]=L[j][c];
    /* select all cycles */
    for(int c=0;c<n;c++){ int t=L[i][c]; L[i][c]=L[j][c]; L[j][c]=t; }
    if(!islatin()){ printf("INVALID after full switch rows %d %d\n",i,j); return 1; }
    /* undo */
    for(int c=0;c<n;c++){ int t=L[i][c]; L[i][c]=L[j][c]; L[j][c]=t; }
  }
  printf("all full switches ok, score=%ld\n",sc());
  /* partial: select cycles individually */
  int ok=1;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int p[24]; for(int c=0;c<n;c++)p[L[i][c]]=L[j][c];
    int seen[24]={0};
    for(int x=0;x<n;x++) if(!seen[x]){
      /* this cycle */
      int cy[24],k=0,y=x; while(!seen[y]){seen[y]=1;cy[k++]=y;y=p[y];}
      for(int c=0;c<n;c++){ int s=L[i][c]; int in=0; for(int z=0;z<k;z++) if(cy[z]==s) in=1; if(in){int t=L[i][c];L[i][c]=L[j][c];L[j][c]=t;} }
      if(!islatin()){ printf("INVALID cycle switch rows %d %d len %d\n",i,j,k); ok=0; }
      for(int c=0;c<n;c++){ int s=L[i][c]; int in=0; for(int z=0;z<k;z++) if(cy[z]==s) in=1; if(in){int t=L[i][c];L[i][c]=L[j][c];L[j][c]=t;} }
    }
  }
  printf("cycle switches ok=%d score=%ld\n",ok,sc());
  return 0;
}
