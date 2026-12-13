// exact tiling of w x h rectangle by the heptomino, no holes
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PS 7
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int W,H;
static int nshapes; static int shapes[8][PS];
static signed char g[64];
static int chosen[64]; static int np;
static long long nodes=0, limit=2000000;
static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static void build(void){
  int cur[PS][2],tmp[PS][2],ns=0;
  for(int i=0;i<PS;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<PS;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int m=0;m<2;m++){
      int s[PS][2];
      for(int i=0;i<PS;i++){s[i][0]=m?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}
      int mnx=99,mny=99;
      for(int i=0;i<PS;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
      int cc[PS];
      for(int i=0;i<PS;i++) cc[i]=(s[i][1]-mny)*W+(s[i][0]-mnx);
      qsort(cc,PS,sizeof(int),cmpint);
      int dup=0; for(int k=0;k<ns;k++) if(!memcmp(shapes[k],cc,sizeof(cc))){dup=1;break;}
      if(!dup){memcpy(shapes[ns],cc,sizeof(cc));ns++;}
    }
  }
  nshapes=ns;
}
static int dfs(void){
  if(++nodes>limit) return -1;
  int c=0; while(c<W*H&&g[c]) c++;
  if(c==W*H) return 1;
  int cx=c%W, cy=c/W;
  for(int s=0;s<nshapes;s++){
    int mx=0,my=0;
    for(int i=0;i<PS;i++){int x=shapes[s][i]%W,y=shapes[s][i]/W;if(x>mx)mx=x;if(y>my)my=y;}
    if(cx+mx>=W||cy+my>=H) continue;
    int cells[PS],ok=1;
    for(int i=0;i<PS;i++){cells[i]=shapes[s][i]+cy*W+cx; if(g[cells[i]]){ok=0;break;}}
    if(!ok) continue;
    for(int i=0;i<PS;i++) g[cells[i]]=1;
    chosen[np++]=s; // plus offset stored? just store s and re-derive later
    int r=dfs();
    if(r) return 1;
    np--; for(int i=0;i<PS;i++) g[cells[i]]=0;
    if(r==-1) return -1;
  }
  return 0;
}
int main(int argc,char**argv){
  // scan rectangles
  for(W=1;W<=20;W++) for(H=W;H<=40;H++){
    if((W*H)%7) continue;
    if(W*H>63) continue;
    build();
    memset(g,0,sizeof g); np=0; nodes=0;
    int r=dfs();
    if(r==1) printf("%d x %d tileable (%d pieces, %lld nodes)\n",W,H,np,nodes);
    else if(r==-1) printf("%d x %d UNKNOWN\n",W,H);
    fflush(stdout);
  }
  return 0;
}
