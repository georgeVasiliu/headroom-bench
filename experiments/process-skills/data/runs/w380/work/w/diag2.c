#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
typedef long long ll;
static int L[N][N],pos[N][N];
static inline int cyc2(int a,int b){const int*pa=pos[a];const int*Lb=L[b];int cnt=0;
  for(int x=0;x<N;x++){int y=Lb[pa[x]];if(y!=x&&Lb[pa[y]]==x)cnt++;}return cnt>>1;}
static void build_aux(void){for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;}
static int full(void){int t=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)t+=cyc2(a,b);return t;}
int main(){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){int a=i/2,b=i%2,c=j/2,d=j%2;
    int aa=(a+(b?(10-c)%10:c))%10;L[i][j]=2*aa+((b+d)%2);}
  build_aux();
  int base=full(); printf("base=%d\n",base);
  /* all row-pair cycle moves */
  int best=-100000; int br1=-1,br2=-1,bk=-1; int seen[101]; memset(seen,0,sizeof seen);
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    int vis[N]={0};
    for(int x0=0;x0<N;x0++){ if(vis[x0])continue;
      int cyc[N],k=0,x=x0; do{vis[x]=1;cyc[k++]=x;x=L[r2][pos[r1][x]];}while(x!=x0);
      /* apply */
      for(int i=0;i<k;i++){int c=pos[r1][cyc[i]];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
      build_aux();
      int d=full()-base;
      seen[d+50]++;
      if(d>best){best=d;br1=r1;br2=r2;bk=k;}
      for(int i=0;i<k;i++){int c=pos[r1][cyc[i]];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
      build_aux();
    }
  }
  printf("best row-move delta=%d (r1=%d r2=%d k=%d)\n",best,br1,br2,bk);
  for(int i=0;i<101;i++) if(seen[i]) printf("  d=%d cnt=%d\n",i-50,seen[i]);
  return 0;
}
