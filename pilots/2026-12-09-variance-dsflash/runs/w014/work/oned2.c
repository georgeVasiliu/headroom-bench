#include <stdio.h>
int n=23; int best=0; unsigned bestmask=0;
void rec(int pos,int cnt,unsigned mask){
  if(pos==n){ if(cnt>best){best=cnt;bestmask=mask;} return; }
  if(cnt+(n-pos)<=best) return;
  int ok=1;
  // pos as largest: {a,a+d,pos}: a=pos-3d,pos-2d  (d>=1)
  for(int d=1; pos-3*d>=0; d++) if((mask>>(pos-3*d)&1)&&(mask>>(pos-2*d)&1)){ok=0;break;}
  // pos as middle: {a,pos,c}: gaps 2d,d -> a=pos-2d,c=pos+d ; or gaps d,2d -> a=pos-d, c=pos+2d
  if(ok) for(int d=1; pos-2*d>=0 && pos+d<n; d++) if((mask>>(pos-2*d)&1)&&(mask>>(pos+d)&1)){ok=0;break;}
  if(ok) for(int d=1; pos-d>=0 && pos+2*d<n; d++) if((mask>>(pos-d)&1)&&(mask>>(pos+2*d)&1)){ok=0;break;}
  if(ok) rec(pos+1,cnt+1,mask|(1u<<pos));
  rec(pos+1,cnt,mask);
}
int main(){ rec(0,0,0); printf("n=%d max=%d\n",n,best); for(int i=0;i<n;i++) if(bestmask>>i&1) printf("%d ",i); printf("\n"); }
