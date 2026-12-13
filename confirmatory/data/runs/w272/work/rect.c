#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct{int x,y;}C;
int ori[8][7][2]; int nori=0;
int W,H;
int occ[64][64];
int pieces[64][64]; // piece id at cell
int N; // cells
int rem;
int found;
int order[64*64];
void gen(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2];int ns=0;
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      C t[7];
      for(int i=0;i<7;i++){
        int x=base[i][0],y=base[i][1];
        if(m){x=-x;}
        for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}
        t[i].x=x;t[i].y=y;
      }
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i].x<mx)mx=t[i].x;if(t[i].y<my)my=t[i].y;}
      for(int i=0;i<7;i++){t[i].x-=mx;t[i].y-=my;}
      // normalize & dedupe
      C s[7];
      for(int i=0;i<7;i++){s[i]=t[i];}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(s[j].x<s[i].x||(s[j].x==s[i].x&&s[j].y<s[i].y)){C tmp=s[i];s[i]=s[j];s[j]=tmp;}}
      int dup=0;
      for(int k=0;k<ns;k++){int eq=1;for(int i=0;i<7;i++){if(seen[k][i][0]!=s[i].x||seen[k][i][1]!=s[i].y){eq=0;break;}}if(eq){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=s[i].x;seen[ns][i][1]=s[i].y;}ns++;}
    }
  }
  nori=ns;
  for(int k=0;k<ns;k++)for(int i=0;i<7;i++){ori[k][i][0]=seen[k][i][0];ori[k][i][1]=seen[k][i][1];}
}
int best;
int cnt;
int sol[64*64][3];
int foundcnt;
int record[64*64][3];
int timeup;
#include <time.h>
clock_t t0;
int dfs(){
  if(rem==0){return 1;}
  if(((double)(clock()-t0))/CLOCKS_PER_SEC>2.0) return -1;
  // find first empty cell (min index)
  int bx=-1,by=-1;
  for(int i=0;i<N;i++){int x=order[i]%W,y=order[i]/W;if(!occ[x][y]){bx=x;by=y;break;}}
  if(bx<0) return 0;
  for(int k=0;k<nori;k++){
    for(int a=0;a<7;a++){
      int dx=bx-ori[k][a][0], dy=by-ori[k][a][1];
      int ok=1;
      for(int i=0;i<7;i++){int x=ori[k][i][0]+dx,y=ori[k][i][1]+dy;if(x<0||y<0||x>=W||y>=H||occ[x][y]){ok=0;break;}}
      if(!ok)continue;
      for(int i=0;i<7;i++){occ[ori[k][i][0]+dx][ori[k][i][1]+dy]=1;}
      rem-=7;
      sol[cnt][0]=k;sol[cnt][1]=dx;sol[cnt][2]=dy;cnt++;
      int r=dfs();
      if(r==1)return 1;
      if(r==-1)return -1;
      cnt--;
      for(int i=0;i<7;i++){occ[ori[k][i][0]+dx][ori[k][i][1]+dy]=0;}
      rem+=7;
    }
  }
  return 0;
}
int main(){
  gen();
  printf("nori=%d\n",nori);
  for(int k=0;k<nori;k++){for(int i=0;i<7;i++)printf("(%d,%d)",ori[k][i][0],ori[k][i][1]);printf("\n");}
  for(W=1;W<=20;W++)for(H=1;H<=20;H++){
    if(W*H%7)continue;
    if(W>H)continue;
    N=W*H;
    memset(occ,0,sizeof(occ));
    for(int i=0;i<N;i++)order[i]=i;
    rem=N;cnt=0;t0=clock();
    int r=dfs();
    printf("%dx%d : %s\n",W,H,r==1?"TILABLE":(r==0?"NO":"TIMEOUT"));
    fflush(stdout);
    if(r==1){
      printf("  sol:");
      for(int i=0;i<cnt;i++)printf(" [%d %d %d]",sol[i][0],sol[i][1],sol[i][2]);
      printf("\n");
    }
  }
}
