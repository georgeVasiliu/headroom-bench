#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int W,H;
int S[8][7][2]; int nsh=0;
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
void addshape(int c[7][2]){int o[7][2];norm(c,o);int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=S[i][j][0]*100+S[i][j][1];int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0;if(eq)return;}
 for(i=0;i<7;i++){S[nsh][i][0]=a[i]/100;S[nsh][i][1]=a[i]%100;}nsh++;}
int *pc; int np=0;
int *cpstart,*cplist;
char *occ;
int best=0; long long nodes=0;
int pos=0;
void rec(int cnt,int freecnt){
 nodes++;
 if(cnt>best){best=cnt; }
 if(cnt+(freecnt/7)<=best)return;
 if(freecnt<=0)return;
 // find first free cell >= pos
 int p=-1;
 for(int i=pos;i<W*H;i++)if(!occ[i]){p=i;break;}
 if(p<0)return;
 int oldpos=pos; pos=p;
 int x=p%W,y=p/W;
 for(int s=0;s<nsh;s++){
  int ok=1,cells[7];
  for(int i=0;i<7;i++){int nx=x+S[s][i][0],ny=y+S[s][i][1];if(nx>=W||ny>=H){ok=0;break;}int q=ny*W+nx;if(occ[q]){ok=0;break;}cells[i]=q;}
  if(!ok)continue;
  for(int i=0;i<7;i++)occ[cells[i]]=1;
  rec(cnt+1,freecnt-7);
  for(int i=0;i<7;i++)occ[cells[i]]=0;
 }
 // skip this cell (hole)
 occ[p]=1; pos=p+1;
 rec(cnt,freecnt-1);
 occ[p]=0;
 pos=oldpos;
}
int main(int argc,char**argv){
 W=atoi(argv[1]);H=atoi(argv[2]);
 int c[7][2];for(int i=0;i<7;i++){c[i][0]=piece[i][0];c[i][1]=piece[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){int t=c[i][0];c[i][0]=c[i][1];c[i][1]=-t;}addshape(c);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}
 occ=calloc(W*H,1);
 clock_t t0=clock();
 rec(0,W*H);
 printf("%dx%d max=%d of %d nodes=%lld t=%.2f\n",W,H,best,W*H/7,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
 return 0;
}
