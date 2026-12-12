#include <stdio.h>
#define N 4
int L[N][N]; int colmask[N]; int best=0; long cntsq=0;
void rec(int r,int c){
  if(r==N){ cntsq++; return; }
  if(c==N){ rec(r+1,1); return; }
  if(r==0){ L[0][c]=c; colmask[c]|=1<<c; rec(0,c+1); colmask[c]&=~(1<<c); return; }
  if(c==0){ L[r][0]=r; colmask[0]|=1<<r; rec(r,1); colmask[0]&=~(1<<r); return; }
  int used=0; int k;
  for(k=0;k<c;k++) used|=1<<L[r][k];
  for(int v=0;v<N;v++){ if(used>>v&1) continue; if(colmask[c]>>v&1) continue;
    L[r][c]=v; colmask[c]|=1<<v; rec(r,c+1); colmask[c]&=~(1<<v); }
}
int main(){ rec(0,0); printf("squares=%ld\n",cntsq); return 0; }
