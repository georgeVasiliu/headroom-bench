#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define N 20
static int alpha_[N];
static uint32_t usedcol[N];
static long nsol=0, maxsc=-1;
static int bestal[N];
static int L[N][N];
static long limit=20000000;

static long score_of(void){
  for(int a=0;a<N;a++)for(int c=0;c<N;c++) L[a][c]=(a+c*alpha_[a])%N;
  long t=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1]) t++;
  return t;
}
static void report(void){
  long s=score_of();
  if(s>maxsc){ maxsc=s; memcpy(bestal,alpha_,sizeof alpha_);
    printf("sol %ld score %ld alpha:",nsol,s);
    for(int i=0;i<N;i++)printf(" %d",alpha_[i]); printf("\n"); fflush(stdout);
    FILE*f=fopen("affbest.txt","w");
    for(int a=0;a<N;a++){for(int c=0;c<N;c++)fprintf(f,"%d%c",L[a][c],c==N-1?'\n':' ');}
    fclose(f);
  }
}
static void rec(int a){
  if(a==N){ nsol++; report(); return; }
  static const int units[8]={1,3,7,9,11,13,17,19};
  for(int k=0;k<8;k++){
    int v=units[k];
    int ok=1;
    for(int c=0;c<N && ok;c++){
      int val=(a + c*v)%N;
      if(usedcol[c]>>val & 1) ok=0;
    }
    if(!ok) continue;
    for(int c=0;c<N;c++){ int val=(a+c*v)%N; usedcol[c]|=1u<<val; }
    alpha_[a]=v;
    rec(a+1);
    for(int c=0;c<N;c++){ int val=(a+c*v)%N; usedcol[c]&=~(1u<<val); }
    if(nsol>limit) return;
  }
}
int main(int argc,char**argv){
  memset(usedcol,0,sizeof usedcol);
  rec(0);
  printf("total solutions %ld max score %ld\n",nsol,maxsc);
  return 0;
}
