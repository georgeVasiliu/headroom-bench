#include <stdio.h>
#include <stdlib.h>
/* enumerate order-5 latin squares (row0=id) and score sum_{i<i'}(64 tr + 24 fix) */
int P[5][5]; /* P[i][k] = symbol */
int best=-1; int bestsq[5][5];
int type_score(int a,int b){ /* rho(k) = P[b][ col j where P[a][j]=k ] */
  int inv[5]; for(int j=0;j<5;j++) inv[P[a][j]]=j;
  int rho[5]; for(int k=0;k<5;k++) rho[k]=P[b][inv[k]];
  int tr=0,fix=0;
  for(int k=0;k<5;k++){ if(rho[k]==k) fix++; else if(rho[rho[k]]==k && k<rho[k]) tr++; }
  return 64*tr+24*fix;
}
int perm[5][5];
int idx[5];
int used[5];
void rec(int row){
  if(row==5){
    /* check columns: for each col, symbols distinct */
    for(int c=0;c<5;c++){ int seen[5]={0,0,0,0,0}; for(int r=0;r<5;r++){ int s=P[r][c]; if(seen[s]) return; seen[s]=1; } }
    int sc=300;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++) sc+=type_score(i,j);
    if(sc>best){ best=sc; for(int r=0;r<5;r++)for(int c=0;c<5;c++) bestsq[r][c]=P[r][c]; }
    return;
  }
  /* choose permutation for row `row` among remaining symbols order */
  int perm5[5]; for(int i=0;i<5;i++) perm5[i]=i;
  /* iterate over all permutations of 0..4 */
  for(int a=0;a<120;a++){
    /* generate permutation by factoradic */
    int avail[5]={0,1,2,3,4}; int x=a; int pp[5];
    for(int i=0;i<5;i++){ int f=1; for(int t=2;t<=4-i;t++) f*=t; int q=x/f; x%=f; pp[i]=avail[q]; for(int t=q;t<4-i;t++) avail[t]=avail[t+1]; }
    for(int c=0;c<5;c++) P[row][c]=pp[c];
    if(row>0){ /* check row is a permutation (it is) ; also partial column check */
      int ok=1;
      for(int c=0;c<5;c++){ for(int r=0;r<row;r++) if(P[r][c]==P[row][c]) {ok=0;break;} if(!ok)break; }
      if(!ok) continue;
    }
    rec(row+1);
  }
}
int main(){
  for(int c=0;c<5;c++) P[0][c]=c;
  rec(1);
  printf("best %d\n",best);
  for(int r=0;r<5;r++){ for(int c=0;c<5;c++) printf("%d ",bestsq[r][c]); printf("\n"); }
  return 0;
}
