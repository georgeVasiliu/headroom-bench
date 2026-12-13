#include <stdio.h>
#include <stdlib.h>
#define N 20
static int L[N][N];
static unsigned long long rs=1234567ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int n){ return (int)(xr()%(unsigned)n);}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; rs+=seed*7919;
  int i,j,c;
  for(i=0;i<N;i++)for(j=0;j<N;j++) L[i][j]=(i+j)%N;
  for(int it=0;it<4000;it++){
    int i1=rnd(N),i2=rnd(N); if(i1==i2) continue;
    int pos[N]; for(c=0;c<N;c++) pos[L[i2][c]]=c;
    int sig[N]; for(c=0;c<N;c++) sig[c]=pos[L[i1][c]];
    int seen[N]; for(c=0;c<N;c++) seen[c]=0;
    int cyc[N][N],cl[N],nc=0;
    for(c=0;c<N;c++) if(!seen[c]){int len=0,x=c;while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=sig[x];}cl[nc++]=len;}
    int inS[N]; for(c=0;c<N;c++) inS[c]=0; int any=0;
    for(int k=0;k<nc;k++) if(cl[k]>=2 && rnd(2)){any=1;for(int q=0;q<cl[k];q++)inS[cyc[k][q]]=1;}
    if(!any){for(int k=0;k<nc;k++) if(cl[k]>=2){for(int q=0;q<cl[k];q++)inS[cyc[k][q]]=1;break;}}
    for(c=0;c<N;c++) if(inS[c]){int t=L[i1][c];L[i1][c]=L[i2][c];L[i2][c]=t;}
  }
  int sp[N]; for(i=0;i<N;i++)sp[i]=i; for(i=N-1;i>0;i--){int k=rnd(i+1);int t=sp[i];sp[i]=sp[k];sp[k]=t;}
  for(i=0;i<N;i++)for(j=0;j<N;j++)L[i][j]=sp[L[i][j]];
  FILE*f=fopen(argv[2],"w");
  for(i=0;i<N;i++){for(j=0;j<N;j++){if(j)fputc(' ',f);fprintf(f,"%d",L[i][j]);}fputc('\n',f);}
  fclose(f); return 0;
}
