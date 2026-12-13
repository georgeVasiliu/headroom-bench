#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N],pos[N][N],rs[N],stamp[N],curstamp=0;
static inline int twocyc(int r,int s){curstamp++;int cnt=0;const int*Ls=L[s];const int*pr=pos[r];
 for(int c=0;c<N;c++){if(stamp[c]==curstamp)continue;int x=c,len=0;
  while(stamp[x]!=curstamp){stamp[x]=curstamp;x=pr[Ls[x]];len++;} if(len==2)cnt++;}return cnt;}
static void recompute_row(int r){int t=0;for(int s=0;s<N;s++)if(s!=r)t+=twocyc(r,s);rs[r]=t;}
static int tot(void){int t=0;for(int r=0;r<N;r++)t+=rs[r];return t/2;}
int main(int argc,char**argv){
 FILE*f=fopen(argv[1],"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1)return 1;fclose(f);
 for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
 for(int r=0;r<N;r++)recompute_row(r);
 int base=tot(); printf("base %d\n",base);
 int bestd=-999,hist[201]; memset(hist,0,sizeof hist);
 for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
   int pi[N];for(int c=0;c<N;c++)pi[c]=pos[r][L[s][c]];
   int done[N];memset(done,0,sizeof done);
   for(int c0=0;c0<N;c0++){ if(done[c0])continue;
     int cyc[N],k=0,x=c0; do{cyc[k++]=x;done[x]=1;x=pi[x];}while(x!=c0);
     for(int i=0;i<k;i++){int c=cyc[i];int a=L[r][c],b=L[s][c];L[r][c]=b;L[s][c]=a;pos[r][b]=c;pos[s][a]=c;}
     int ors=rs[r],oss=rs[s];recompute_row(r);recompute_row(s);
     int d=(rs[r]+rs[s])-(ors+oss);
     if(d>bestd){bestd=d;}
     if(d>=-100&&d<=100)hist[d+100]++;
     for(int i=0;i<k;i++){int c=cyc[i];int a=L[r][c],b=L[s][c];L[r][c]=b;L[s][c]=a;pos[r][b]=c;pos[s][a]=c;}
     rs[r]=ors;rs[s]=oss;
   }
 }
 printf("best delta %d\n",bestd);
 for(int i=0;i<201;i++)if(hist[i])printf("  d=%d : %d\n",i-100,hist[i]);
 return 0;}
