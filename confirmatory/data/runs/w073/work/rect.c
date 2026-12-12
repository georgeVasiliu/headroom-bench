#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define MAXC 4096
int W,H;
unsigned long long full;
typedef struct { unsigned long long m; int cells[7]; } Pl;
Pl pl[200000]; int npl=0;
int *cov[1024]; int ncov[1024];
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int board[4096];
int chosen[4096]; int nch=0;
int nodes=0, limit_nodes=2000000;
int solve(){
  nodes++;
  if(nodes>limit_nodes) return -1;
  int best=-1; int bestcnt=1000000;
  for(int i=0;i<W*H;i++) if(!board[i]){ int c=ncov[i]; if(c<bestcnt){bestcnt=c;best=i; if(c==0) break;} }
  if(best<0) return 1;
  if(bestcnt==0) return 0;
  for(int k=0;k<ncov[best];k++){
    Pl*p=&pl[cov[best][k]];
    int ok=1;
    for(int t=0;t<7;t++) if(board[p->cells[t]]){ok=0;break;}
    if(!ok) continue;
    for(int t=0;t<7;t++) board[p->cells[t]]=1;
    chosen[nch++]=cov[best][k];
    int r=solve();
    if(r!=0){ for(int t=0;t<7;t++) board[p->cells[t]]=0; return r; }
    nch--;
    for(int t=0;t<7;t++) board[p->cells[t]]=0;
  }
  return 0;
}
int tryWH(int w,int h,int lim){
  W=w;H=h; npl=0; nodes=0; limit_nodes=lim; nch=0;
  memset(board,0,sizeof(int)*w*h);
  int ori[8][7][2]; int no=0;
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int mx=0,my=0;
      int t[7][2];
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(refl)x=-x; t[i][0]=x;t[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
      int dup=0;
      // normalize
      int s[7][2];
      for(int i=0;i<7;i++){s[i][0]=t[i][0]-mx;s[i][1]=t[i][1]-my;}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[i][0]>s[j][0]||(s[i][0]==s[j][0]&&s[i][1]>s[j][1])){int a=s[i][0];s[i][0]=s[j][0];s[j][0]=a;a=s[i][1];s[i][1]=s[j][1];s[j][1]=a;}
      for(int k=0;k<no;k++){int same=1;for(int i=0;i<7;i++) if(ori[k][i][0]!=s[i][0]||ori[k][i][1]!=s[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){ori[no][i][0]=s[i][0];ori[no][i][1]=s[i][1];} no++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];} for(int i=0;i<7;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}
  }
  for(int o=0;o<no;o++){
    int bw=0,bh=0; for(int i=0;i<7;i++){if(ori[o][i][0]>bw)bw=ori[o][i][0]; if(ori[o][i][1]>bh)bh=ori[o][i][1];}
    for(int ox=0;ox+bw<w;ox++) for(int oy=0;oy+bh<h;oy++){
      Pl*p=&pl[npl]; p->m=0;
      for(int i=0;i<7;i++){int c=(ori[o][i][0]+ox)*h+(ori[o][i][1]+oy); p->cells[i]=c; p->m|=1ULL<<c;}
      npl++;
    }
  }
  for(int i=0;i<w*h;i++) ncov[i]=0;
  for(int j=0;j<npl;j++) for(int t=0;t<7;t++){ int c=pl[j].cells[t]; if(ncov[c]<5000) cov[c][ncov[c]++]=j; }
  int r=solve();
  return r;
}
int main(int argc,char**argv){
  for(int i=0;i<1024;i++) cov[i]=malloc(sizeof(int)*20000);
  for(int w=1;w<=24;w++) for(int h=1;h<=24;h++){
    if((w*h)%7) continue;
    int r=tryWH(w,h,300000);
    printf("%dx%d area %d pieces %d -> %s (nodes %d)\n",w,h,w*h,w*h/7, r==1?"TILEABLE":(r==0?"IMPOSSIBLE":"UNKNOWN"),nodes);
    fflush(stdout);
  }
  return 0;
}
