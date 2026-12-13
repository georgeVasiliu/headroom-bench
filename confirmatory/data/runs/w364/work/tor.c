#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int shapes[8][7][2]; int ns=0;
void norm(int c[7][2], int out[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){out[i][0]=c[i][0]-mx; out[i][1]=c[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}
}
int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++){if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;}return 1;}
int W,H; int full;
unsigned long long pl[200000]; int np;
int sol[400]; int nsol; int found;
void dfs(unsigned long long cov,int depth){
  if(found) return;
  if(cov==full){found=1;nsol=depth;return;}
  int i=0; while(cov>>i&1)i++;
  for(int k=0;k<np;k++){
    if((pl[k]>>i&1)&&!(pl[k]&cov)){ sol[depth]=k; dfs(cov|pl[k],depth+1); if(found)return; }
  }
}
int main(){
  int c[7][2];
  for(int i=0;i<7;i++){c[i][0]=P[i][0];c[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    if(r){int nc[7][2];for(int i=0;i<7;i++){nc[i][0]=c[i][1];nc[i][1]=-c[i][0];}for(int i=0;i<7;i++){c[i][0]=nc[i][0];c[i][1]=nc[i][1];}}
    int out[7][2]; norm(c,out); int dup=0; for(int s=0;s<ns;s++) if(eq(shapes[s],out))dup=1;
    if(!dup){memcpy(shapes[ns],out,sizeof out);ns++;}
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}
    norm(m,out); dup=0; for(int s=0;s<ns;s++) if(eq(shapes[s],out))dup=1;
    if(!dup){memcpy(shapes[ns],out,sizeof out);ns++;}
  }
  printf("ns=%d\n",ns);
  int sizes[][2]={{7,4},{4,7},{7,7},{7,8},{8,7},{7,5},{5,7},{7,6},{6,7},{7,9},{9,7},{7,10},{10,7},{7,11},{11,7},{7,12},{12,7},{7,13},{13,7},{7,2},{2,7},{14,7},{7,14}};
  for(int si=0;si<(int)(sizeof(sizes)/sizeof(sizes[0]));si++){
    W=sizes[si][0];H=sizes[si][1];
    if((W*H)%7) continue;
    full=(1<<(W*H))-1;
    np=0;
    static unsigned long long seen[300000]; int nseen=0;
    for(int s=0;s<ns;s++)for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
      unsigned long long m=0;
      for(int i=0;i<7;i++){int x=(shapes[s][i][0]+dx)%W, y=(shapes[s][i][1]+dy)%H; m|=1ULL<<(y*W+x);}
      if(__builtin_popcountll(m)!=7) continue;
      int d=0; for(int q=0;q<nseen;q++) if(seen[q]==m){d=1;break;}
      if(d)continue; seen[nseen++]=m; pl[np++]=m;
    }
    found=0;
    dfs(0,0);
    printf("%dx%d np=%d %s\n",W,H,np,found?"TILING":"no"); fflush(stdout);
    if(found){
      for(int i=0;i<nsol;i++){printf("  ");for(int j=0;j<W*H;j++) if(pl[sol[i]]>>j&1)printf("(%d,%d)",j%W,j/W); printf("\n");}
    }
  }
  return 0;
}
