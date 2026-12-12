#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,ncells;
#define MAXPL 40000
typedef struct{int c[7];}Pl;
Pl pl[MAXPL];int npl=0;
int cellstart[1024],cellpl[MAXPL*7],cov[1024];
int shape[8][7][2],nsh;
long long nodes;clock_t t0;double tl;
int solcount=0;
int solpl[200];
void norm(int s[7][2],int o[7][2]){int mx=1<<30,my=1<<30,i;for(i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<7;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
void gen(){int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int cur[7][2],t[7][2],i,j;for(i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}nsh=0;
 for(int r=0;r<4;r++){for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}for(i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
  for(int m=0;m<2;m++){int s2[7][2];for(i=0;i<7;i++){s2[i][0]=m?-cur[i][0]:cur[i][0];s2[i][1]=cur[i][1];}int o[7][2];norm(s2,o);int dup=0;
   for(int k=0;k<nsh;k++){int cnt=0;for(i=0;i<7;i++)for(j=0;j<7;j++)if(o[i][0]==shape[k][j][0]&&o[i][1]==shape[k][j][1]){cnt++;break;}if(cnt==7)dup=1;}
   if(!dup){for(i=0;i<7;i++){shape[nsh][i][0]=o[i][0];shape[nsh][i][1]=o[i][1];}nsh++;}}}}
int rec(int depth){
  nodes++;
  if((nodes&0xFFFFF)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tl) return -1;
  int i=0;while(i<ncells&&cov[i])i++;
  if(i>=ncells){solcount=depth;return 1;}
  for(int k=cellstart[i];k<cellstart[i+1];k++){int p=cellpl[k];int ok=1;
    for(int j=0;j<7;j++){int c=pl[p].c[j];if(cov[c]){ok=0;break;}}
    if(!ok)continue;
    for(int j=0;j<7;j++)cov[pl[p].c[j]]=1;
    solpl[depth]=p;
    int r=rec(depth+1);
    if(r==1) return 1;
    if(r==-1) {for(int j=0;j<7;j++)cov[pl[p].c[j]]=0; return -1;}
    for(int j=0;j<7;j++)cov[pl[p].c[j]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  gen();t0=clock();tl=atof(argv[1]);
  for(int W0=3;W0<=15;W0++)for(int H0=W0;H0<=16;H0++){
    if(W0*H0%7)continue;
    W=W0;H=H0;ncells=W*H;npl=0;
    for(int s=0;s<nsh;s++)for(int ox=0;ox<W;ox++)for(int oy=0;oy<H;oy++){
      int m[7][2];for(int i=0;i<7;i++){m[i][0]=(ox+shape[s][i][0])%W;m[i][1]=(oy+shape[s][i][1])%H;}
      int dup=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(m[i][0]==m[j][0]&&m[i][1]==m[j][1])dup=1;
      if(dup)continue;
      for(int i=0;i<7;i++)pl[npl].c[i]=m[i][1]*W+m[i][0];
      npl++;
    }
    int cnt[1024];memset(cnt,0,sizeof(int)*ncells);
    for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cnt[pl[p].c[j]]++;
    cellstart[0]=0;for(int i=0;i<ncells;i++)cellstart[i+1]=cellstart[i]+cnt[i];
    int fill[1024];memset(fill,0,sizeof(int)*ncells);
    for(int p=0;p<npl;p++)for(int j=0;j<7;j++){int c=pl[p].c[j];cellpl[cellstart[c]+fill[c]++]=p;}
    memset(cov,0,sizeof(int)*ncells);
    nodes=0;solcount=0;
    int r=rec(0);
    printf("%dx%d: %s (nodes %lld)\n",W0,H0, r==1?"TILING FOUND": (r==-1?"timeout":"none"), nodes);
    fflush(stdout);
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl*8) {printf("global stop\n");return 0;}
  }
  return 0;
}
