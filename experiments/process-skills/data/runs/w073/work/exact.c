#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef unsigned long long u64;
int W,H;
int ori[8][7][2]; int nori=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct{int c[7];}Pc;
Pc pc[30000]; int npc=0;
int cov[1024][3000]; int ncov[1024];
int board[1024]; int cnt=0,best=0; long long nodes=0, nodelim=0;
int tstamp[1024];
int cmp(const void*a,const void*b){return 0;}
void build(int w,int h){
  W=w;H=h;npc=0;nori=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int t[7][2],mx=100,my=100;
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(refl)x=-x; t[i][0]=x;t[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
      int s[7][2]; for(int i=0;i<7;i++){s[i][0]=t[i][0]-mx;s[i][1]=t[i][1]-my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[i][0]>s[j][0]||(s[i][0]==s[j][0]&&s[i][1]>s[j][1])){int a=s[i][0];s[i][0]=s[j][0];s[j][0]=a;a=s[i][1];s[i][1]=s[j][1];s[j][1]=a;}
      int dup=0; for(int k=0;k<nori;k++){int same=1;for(int i=0;i<7;i++) if(ori[k][i][0]!=s[i][0]||ori[k][i][1]!=s[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){ori[nori][i][0]=s[i][0];ori[nori][i][1]=s[i][1];} nori++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];} for(int i=0;i<7;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}
  }
  for(int o=0;o<nori;o++){
    int bw=0,bh=0; for(int i=0;i<7;i++){if(ori[o][i][0]>bw)bw=ori[o][i][0]; if(ori[o][i][1]>bh)bh=ori[o][i][1];}
    for(int ox=0;ox+bw<w;ox++) for(int oy=0;oy+bh<h;oy++){
      Pc*p=&pc[npc]; for(int i=0;i<7;i++) p->c[i]=(ox+ori[o][i][0])*h+(oy+ori[o][i][1]); npc++;
    }
  }
  for(int i=0;i<w*h;i++){ncov[i]=0;board[i]=0;}
  for(int j=0;j<npc;j++) for(int t=0;t<7;t++){int c=pc[j].c[t]; if(ncov[c]<3000) cov[c][ncov[c]++]=j;}
}
int total;
int dfs(){
  nodes++;
  if(nodelim && nodes>nodelim) return 0;
  int rem=0; for(int i=0;i<total;i++) if(!board[i]) rem++;
  if(cnt + rem/7 <= best) return 0;
  if(rem==0){ if(cnt>best) best=cnt; return 1; }
  int bc=-1,bcn=100000;
  for(int i=0;i<total;i++) if(!board[i]){
    int k=0; for(int j=0;j<ncov[i];j++){Pc*p=&pc[cov[i][j]]; int ok=1; for(int t=0;t<7;t++) if(board[p->c[t]]){ok=0;break;} if(ok)k++; }
    if(k<bcn){bcn=k;bc=i; if(k==0)break;}
  }
  if(bcn==0){ board[bc]=2; int r=dfs(); board[bc]=0; return r; }
  for(int j=0;j<ncov[bc];j++){ Pc*p=&pc[cov[bc][j]]; int ok=1;
    for(int t=0;t<7;t++) if(board[p->c[t]]){ok=0;break;} if(!ok)continue;
    for(int t=0;t<7;t++) board[p->c[t]]=1; cnt++;
    dfs(); cnt--; for(int t=0;t<7;t++) board[p->c[t]]=0;
  }
  // also allow wasting this cell
  board[bc]=2; dfs(); board[bc]=0;
  return 1;
}
int main(int argc,char**argv){
  int w=atoi(argv[1]),h=atoi(argv[2]); double tl=atof(argv[3]); nodelim=atoll(argv[4]);
  build(w,h); total=w*h; best=0; nodes=0; cnt=0;
  clock_t t0=clock();
  dfs();
  printf("%dx%d cells=%d area-bound=%d best=%d nodes=%lld time=%.1f\n",w,h,total,total/7,best,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
