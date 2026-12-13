#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PS 7
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int W,H,nshapes;
static int sx[8][PS], sy[8][PS];
static signed char g[4096];
static int np; static long long nodes,limit=3000000;
static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static void build(void){
  int cur[PS][2],tmp[PS][2],ns=0;
  for(int i=0;i<PS;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<PS;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int m=0;m<2;m++){
      int px[PS],py[PS],mnx=99,mny=99;
      for(int i=0;i<PS;i++){px[i]=m?-cur[i][0]:cur[i][0];py[i]=cur[i][1];
        if(px[i]<mnx)mnx=px[i]; if(py[i]<mny)mny=py[i];}
      for(int i=0;i<PS;i++){px[i]-=mnx;py[i]-=mny;}
      // canonical key
      int key[PS]; for(int i=0;i<PS;i++) key[i]=py[i]*8+px[i];
      qsort(key,PS,sizeof(int),cmpint);
      int dup=0; for(int k=0;k<ns;k++){int kk[PS];for(int i=0;i<PS;i++)kk[i]=sy[k][i]*8+sx[k][i];
        qsort(kk,PS,sizeof(int),cmpint); if(!memcmp(kk,key,sizeof(key))){dup=1;break;}}
      if(!dup){memcpy(sx[ns],px,sizeof(px));memcpy(sy[ns],py,sizeof(py));ns++;}
    }
  }
  nshapes=ns;
}
static int dfs(void){
  if(++nodes>limit) return -1;
  int c=0; while(c<W*H&&g[c]) c++;
  if(c==W*H) return 1;
  int cx=c%W,cy=c/W;
  for(int s=0;s<nshapes;s++){
    int ok=1;
    for(int i=0;i<PS;i++){int x=cx+sx[s][i],y=cy+sy[s][i];
      if(x>=W||y>=H||g[y*W+x]){ok=0;break;}}
    if(!ok) continue;
    for(int i=0;i<PS;i++) g[(cy+sy[s][i])*W+cx+sx[s][i]]=1;
    np++;
    int r=dfs();
    if(r) return 1;
    np--;
    for(int i=0;i<PS;i++) g[(cy+sy[s][i])*W+cx+sx[s][i]]=0;
    if(r==-1) return -1;
  }
  return 0;
}
int main(void){
  for(W=4;W<=20;W++) for(H=W;H<=30;H++){
    if((W*H)%7) continue;
    if(W*H>1024) continue;
    build(); memset(g,0,sizeof g); np=0; nodes=0;
    int r=dfs();
    if(r==1) printf("%d x %d OK (%d pieces, %lld nodes)\n",W,H,np,nodes);
    else if(r==-1) printf("%d x %d UNKNOWN\n",W,H);
    fflush(stdout);
  }
  return 0;
}
