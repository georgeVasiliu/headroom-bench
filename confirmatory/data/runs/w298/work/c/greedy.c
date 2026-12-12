#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int W=47,H=47;
unsigned char board[4096];
int O[8][7][2]; int oc;
void mkp(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0; int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
    }
  }
  oc=ns; for(int s=0;s<ns;s++)for(int i=0;i<7;i++){O[s][i][0]=seen[s][i][0];O[s][i][1]=seen[s][i][1];}
}
int bestglobal=0; int bestboard[4096];
// randomized greedy
int trial(unsigned int *seed,int noise){
  memset(board,0,sizeof(board));
  int count=0;
  int cand[400][7]; int nc;
  for(int i=0;i<W*H;i++){
    if(board[i])continue;
    int fx=i%W, fy=i/W; nc=0;
    for(int o=0;o<oc;o++)for(int k=0;k<7;k++){
      int ox=fx-O[o][k][0], oy=fy-O[o][k][1];
      int ok=1; int cs[7];
      for(int j=0;j<7;j++){
        int x=ox+O[o][j][0], y=oy+O[o][j][1];
        if(x<0||y<0||x>=W||y>=H||board[y*W+x]){ok=0;break;}
        cs[j]=y*W+x;
      }
      if(!ok)continue;
      // dedupe by cell set: just store
      for(int j=0;j<7;j++)cand[nc][j]=cs[j];
      nc++;
    }
    if(nc==0){ board[i]=2; continue; }
    int pick;
    if(noise==0) pick=0; else pick = rand_r(seed)%nc;
    for(int j=0;j<7;j++)board[cand[pick][j]]=1;
    count++;
  }
  return count;
}
int main(int argc,char**argv){
  mkp();
  W=atoi(argv[1]);H=atoi(argv[2]);int trials=atoi(argv[3]);int noise=atoi(argv[4]);
  unsigned int seed=12345;
  for(int t=0;t<trials;t++){
    int c=trial(&seed,noise);
    if(c>bestglobal){bestglobal=c;memcpy(bestboard,board,sizeof(board));printf("trial %d count %d\n",t,c);fflush(stdout);}
  }
  printf("BEST %d area %d waste %d\n",bestglobal,W*H, W*H-7*bestglobal);
  // dump
  FILE*f=fopen("/work/best_greedy.txt","w");
  fprintf(f,"%d %d\n",W,H);
  for(int y=0;y<H;y++){for(int x=0;x<W;x++)fputc(bestboard[y*W+x]==1?'#':'.',f);fputc('\n',f);}
  fclose(f);
  return 0;
}
