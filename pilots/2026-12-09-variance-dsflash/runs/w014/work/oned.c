#include <stdio.h>
#include <string.h>
int n=23;
int best=0; unsigned bestmask=0;
int cur[30];
void rec(int pos, int cnt, unsigned mask){
  if(pos==n){ if(cnt>best){best=cnt;bestmask=mask;} return; }
  // prune
  if(cnt + (n-pos) <= best) return;
  // try include pos: check pattern a,a+d,pos  and a, a+d... 
  // forbidden: pos is the largest of {a,a+d,a+3d}: pos=a+3d, need a and a+d in set: a=pos-3d, pos-2d
  int ok=1;
  for(int d=1; pos-3*d>=0; d++){ if((mask>>(pos-3*d)&1)&&(mask>>(pos-2*d)&1)){ok=0;break;} }
  if(ok) rec(pos+1,cnt+1,mask|(1u<<pos));
  rec(pos+1,cnt,mask);
}
int main(){
  rec(0,0,0);
  printf("n=%d max=%d mask=%u\n",n,best,bestmask);
  for(int i=0;i<n;i++) if(bestmask>>i&1) printf("%d ",i); printf("\n");
  return 0;
}
