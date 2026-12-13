#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N],pos[N][N],rs[N],stamp[N],curstamp=0;
static inline int twocyc(int r,int s){curstamp++;int cnt=0;const int*Ls=L[s];const int*pr=pos[r];
 for(int c=0;c<N;c++){if(stamp[c]==curstamp)continue;int x=c,len=0;
  while(stamp[x]!=curstamp){stamp[x]=curstamp;x=pr[Ls[x]];len++;} if(len==2)cnt++;}return cnt;}
static void recompute_row(int r){int t=0;for(int s=0;s<N;s++)if(s!=r)t+=twocyc(r,s);rs[r]=t;}
int main(int argc,char**argv){
 FILE*f=fopen(argv[1],"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++)fscanf(f,"%d",&L[r][c]);fclose(f);
 for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
 for(int r=0;r<N;r++)recompute_row(r);
 unsigned long long rng=12345;
 int hist[101]; for(int i=0;i<101;i++)hist[i]=0;
 int cyc[N];
 for(int it=0;it<20000;it++){
   rng^=rng<<13;rng^=rng>>7;rng^=rng<<17; int r=rng%N; rng^=rng<<13;rng^=rng>>7;rng^=rng<<17; int s=rng%N;
   if(r==s)continue; if(r>s){int t=r;r=s;s=t;}
   int pi[N];for(int c=0;c<N;c++)pi[c]=pos[r][L[s][c]];
   rng^=rng<<13;rng^=rng>>7;rng^=rng<<17; int c0=rng%N;
   int k=0,x=c0; do{cyc[k++]=x;x=pi[x];}while(x!=c0);
   for(int i=0;i<k;i++){int c=cyc[i];int a=L[r][c],b=L[s][c];L[r][c]=b;L[s][c]=a;pos[r][b]=c;pos[s][a]=c;}
   int ors=rs[r],oss=rs[s]; recompute_row(r);recompute_row(s);
   int d=(rs[r]+rs[s])-(ors+oss);
   if(d<-50)d=-50; if(d>50)d=50; hist[d+50]++;
   for(int i=0;i<k;i++){int c=cyc[i];int a=L[r][c],b=L[s][c];L[r][c]=b;L[s][c]=a;pos[r][b]=c;pos[s][a]=c;}
   rs[r]=ors;rs[s]=oss;
 }
 for(int i=0;i<101;i++) if(hist[i]) printf("delta %d : %d\n",i-50,hist[i]);
 return 0;}
