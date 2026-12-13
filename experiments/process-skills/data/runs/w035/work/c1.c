#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 20
typedef unsigned long long u64;
static u64 rs=88172645463325252ULL;
static inline u64 xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rn(int n){ return (int)(xr()%(u64)n); }
int L[N][N];
int countAll(int n){
  int tot=0;
  for(int r1=0;r1<n;r1++){ int*a=L[r1];
    for(int r2=r1+1;r2<n;r2++){ int*b=L[r2]; int p[32];
      for(int c=0;c<n;c++) p[a[c]]=b[c];
      for(int x=0;x<n;x++){ int y=p[x]; if(y>x && p[y]==x) tot++; }
    }}
  return tot;
}
int main(){
  // 1) random 1-factorization of K_20 based squares: rows = id + 19 matchings
  // build random 1-factorization greedily by random perfect matchings (retry)
  int best=0;
  for(int trial=0;trial<200;trial++){
    static int M[19][10][2]; int nm=0;
    static int used[20][20];
    memset(used,0,sizeof(used));
    int ok=1;
    for(int t=0;t<19;t++){
      // find random perfect matching on remaining graph
      int done[20]={0}; int cnt=0;
      for(int i=0;i<20;i++){ if(done[i])continue; int cand[20],k=0;
        for(int j=i+1;j<20;j++) if(!done[j]&&!used[i][j]) cand[k++]=j;
        if(k==0){ok=0;break;}
        int j=cand[rn(k)]; done[i]=done[j]=1; M[t][cnt][0]=i;M[t][cnt][1]=j;cnt++;
      }
      if(!ok)break;
      for(int e=0;e<10;e++) used[M[t][e][0]][M[t][e][1]]=1;
    }
    if(!ok) continue;
    // build square: row0=id ; row 1+i = matching i as permutation
    for(int c=0;c<20;c++) L[0][c]=c;
    for(int t=0;t<19;t++){ for(int c=0;c<20;c++) L[1+t][c]=-1;
      for(int e=0;e<10;e++){ int a=M[t][e][0],b=M[t][e][1]; L[1+t][a]=b; L[1+t][b]=a; } }
    int v=countAll(20);
    if(v>best){best=v;}
  }
  printf("rand 1-factorization best: %d\n",best);
  return 0;
}
