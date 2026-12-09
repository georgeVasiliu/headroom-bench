#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int N;
static int L[40][40];
static int cnt[40][40];
static long long score;
static int pos_[40];

static int pc(int r,int s){
  int c;
  for(c=0;c<N;c++) pos_[L[s][c]]=c;
  int t=0;
  for(c=0;c<N;c++){ int c2=pos_[L[r][c]]; if(c2>c && L[r][c2]==L[s][c]) t++; }
  return t;
}
static void recount(void){
  score=0;
  for(int r=0;r<N;r++) for(int s=0;s<N;s++) cnt[r][s]=0;
  for(int r=0;r<N;r++) for(int s=r+1;s<N;s++){ int v=pc(r,s); cnt[r][s]=cnt[s][r]=v; score+=v; }
}
static void swap2(int r1,int r2,int c1,int c2){
  int t=L[r1][c1]; L[r1][c1]=L[r1][c2]; L[r1][c2]=t;
  t=L[r2][c1]; L[r2][c1]=L[r2][c2]; L[r2][c2]=t;
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  FILE*f=fopen(argv[2],"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1;
  fclose(f);
  recount();
  printf("score %lld\n",score);
  int bestd=-100000, npos=0, nzero=0, nneg=0;
  long long hist[200]; memset(hist,0,sizeof(hist));
  int br1=0,br2=0,bc1=0,bc2=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)
  for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++){
    long long old=0;
    for(int s=0;s<N;s++) if(s!=r1) old+=cnt[r1][s];
    for(int s=0;s<N;s++) if(s!=r2&&s!=r1) old+=cnt[r2][s];
    swap2(r1,r2,c1,c2);
    long long nw=0;
    for(int s=0;s<N;s++) if(s!=r1) nw+=pc(r1,s);
    for(int s=0;s<N;s++) if(s!=r2&&s!=r1) nw+=pc(r2,s);
    swap2(r1,r2,c1,c2);
    int d=(int)(nw-old);
    if(d>bestd){bestd=d;br1=r1;br2=r2;bc1=c1;bc2=c2;}
    if(d>0)npos++; else if(d==0)nzero++; else nneg++;
    if(d>-100&&d<100) hist[d+100]++;
  }
  printf("max delta %d at rows %d,%d cols %d,%d ; pos %d zero %d neg %d\n",bestd,br1,br2,bc1,bc2,npos,nzero,nneg);
  for(int d=-10;d<=10;d++) printf("delta %d: %lld\n",d,hist[d+100]);
  return 0;
}
