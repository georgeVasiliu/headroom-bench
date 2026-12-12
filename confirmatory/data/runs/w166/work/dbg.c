#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NP 7
static int W=7,H=7;
static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][7][2]; static int norient=0;
static void norm(int p[7][2]){
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(p[i][0]<mx)mx=p[i][0]; if(p[i][1]<my)my=p[i][1]; }
    for(int i=0;i<7;i++){ p[i][0]-=mx; p[i][1]-=my; }
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
      if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){int a=p[i][0],b=p[i][1];p[i][0]=p[j][0];p[i][1]=p[j][1];p[j][0]=a;p[j][1]=b;}
}
static int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void genorients(){
    int cur[7][2],tmp[7][2]; memcpy(cur,base,sizeof(cur));
    for(int r=0;r<4;r++){
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof(cur));
        for(int refl=0;refl<2;refl++){
            for(int i=0;i<7;i++){tmp[i][0]=refl?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];}
            norm(tmp); int dup=0; for(int k=0;k<norient;k++) if(same(orient[k],tmp))dup=1;
            if(!dup){memcpy(orient[norient],tmp,sizeof(tmp));norient++;}
        }
    }
}
int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);
    genorients();
    int cnt[1000]; memset(cnt,0,sizeof(cnt));
    int npl=0;
    for(int o=0;o<norient;o++) for(int dx=0;dx<W;dx++) for(int dy=0;dy<H;dy++){
        int ok=1;
        for(int i=0;i<7;i++){ int y=dy+orient[o][i][1]; if(y>=H){ok=0;break;} }
        if(!ok)continue;
        for(int i=0;i<7;i++){ int y=dy+orient[o][i][1]; int x=((dx+orient[o][i][0])%W+W)%W; cnt[x*H+y]++; }
        npl++;
    }
    int zero=0,mn=1<<30,mnc=-1;
    for(int c=0;c<W*H;c++){ if(cnt[c]==0){zero++; if(zero<20) printf("zero cell %d %d\n",c/H,c%H);} if(cnt[c]<mn){mn=cnt[c];mnc=c;} }
    printf("W=%d H=%d npl=%d zerocells=%d mincnt=%d at (%d,%d)\n",W,H,npl,zero,mn,mnc/H,mnc%H);
    for(int o=0;o<norient;o++){ printf("orient %d:",o); for(int i=0;i<7;i++) printf(" (%d,%d)",orient[o][i][0],orient[o][i][1]); printf("\n"); }
    return 0;
}
