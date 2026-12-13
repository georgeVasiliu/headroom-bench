#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N], pos[N][N];
static int score(void){
  int tot=0;
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) pos[r][L[r][c]]=c;
  for(int r1=0;r1<N;r1++) for(int r2=r1+1;r2<N;r2++){
      const int*p1=L[r1]; const int*pos2=pos[r2]; int cnt=0;
      for(int c=0;c<N;c++){int d=pos2[p1[c]]; if(d!=c && pos2[p1[d]]==c) cnt++;}
      tot+=cnt>>1;
  }
  return tot;
}
static int latin(void){
  for(int r=0;r<N;r++){int s[N]={0};for(int c=0;c<N;c++){if(s[L[r][c]]++)return 0;}}
  for(int c=0;c<N;c++){int s[N]={0};for(int r=0;r<N;r++){if(s[L[r][c]]++)return 0;}}
  return 1;
}
int main(){
  FILE*f=fopen("d10.txt","r");
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)fscanf(f,"%d",&L[r][c]);
  fclose(f);
  printf("start %d latin %d\n",score(),latin());
  srand(12345);
  for(int t=0;t<20;t++){
    int r1=rand()%N,r2=rand()%N; if(r1==r2){t--;continue;}
    int sig[N]; for(int c=0;c<N;c++) sig[c]=pos[r2][L[r1][c]];
    int c0=rand()%N, k=0, c=c0, cols[N];
    do{cols[k++]=c;c=sig[c];}while(c!=c0&&k<N);
    for(int i=0;i<k;i++){int cc=cols[i];int tmp=L[r1][cc];L[r1][cc]=L[r2][cc];L[r2][cc]=tmp;}
    printf("t%d k=%d score %d latin %d\n",t,k,score(),latin());
  }
  return 0;
}
