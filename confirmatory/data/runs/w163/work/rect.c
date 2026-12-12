#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PS 7
static int shapes[8][PS][2]; static int nshapes=0;
static void norm(int s[PS][2],int o[PS][2]){int mx=99,my=99,i;for(i=0;i<PS;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<PS;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
static int same(int a[PS][2],int b[PS][2]){int ca[PS],cb[PS],i,j,t;for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}for(i=0;i<PS;i++)if(ca[i]!=cb[i])return 0;return 1;}
static void addshape(int s[PS][2]){int o[PS][2],i;norm(s,o);for(i=0;i<nshapes;i++)if(same(shapes[i],o))return;for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}nshapes++;}
static void gens(void){int b[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int c[PS][2],t[PS][2],m[PS][2],i,r;for(i=0;i<PS;i++){c[i][0]=b[i][0];c[i][1]=b[i][1];}for(r=0;r<4;r++){for(i=0;i<PS;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(i=0;i<PS;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}addshape(c);for(i=0;i<PS;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}}

static int W,H,NC;
static int P[4000][PS],np;
static int cl[400][60],cln[400];
static int cov[400];
static int chosen[400],nch;
static long nodes;
static int limit;

static int solve(void){
    if(++nodes>limit) return -1;
    int c=-1;
    for(int i=0;i<NC;i++) if(!cov[i]){c=i;break;}
    if(c<0) return 1;
    for(int k=0;k<cln[c];k++){
        int p=cl[c][k],ok=1;
        for(int j=0;j<PS;j++) if(cov[P[p][j]]){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<PS;j++) cov[P[p][j]]=1;
        chosen[nch++]=p;
        int r=solve();
        if(r) return r;
        nch--;
        for(int j=0;j<PS;j++) cov[P[p][j]]=0;
        if(nodes>limit) return -1;
    }
    return 0;
}
int main(int argc,char**argv){
    gens();
    for(int w=1;w<=20;w++)for(int h=1;h<=20;h++){
        if((w*h)%7) continue;
        W=w;H=h;NC=w*h;np=0;
        for(int s=0;s<nshapes;s++){
            int bw=0,bh=0;for(int i=0;i<PS;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}
            for(int dx=0;dx+bw<w;dx++)for(int dy=0;dy+bh<h;dy++){
                for(int i=0;i<PS;i++) P[np][i]=(shapes[s][i][1]+dy)*w+shapes[s][i][0]+dx;
                np++;
            }
        }
        for(int i=0;i<NC;i++){cov[i]=0;cln[i]=0;}
        for(int p=0;p<np;p++)for(int i=0;i<PS;i++) cl[P[p][i]][cln[P[p][i]]++]=p;
        nch=0;nodes=0;limit=2000000;
        int r=solve();
        if(r==1) printf("%dx%d TILEABLE\n",w,h);
        else if(r==0) printf("%dx%d no\n",w,h);
        else printf("%dx%d unknown(%ld)\n",w,h,nodes);
        fflush(stdout);
    }
    return 0;
}
