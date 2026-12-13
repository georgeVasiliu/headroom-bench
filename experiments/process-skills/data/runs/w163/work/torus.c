#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PS 7
static int shapes[8][PS][2]; static int nshapes=0;
static void norm(int s[PS][2],int o[PS][2]){int mx=99,my=99,i;for(i=0;i<PS;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<PS;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
static int same(int a[PS][2],int b[PS][2]){int ca[PS],cb[PS],i,j,t;for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}for(i=0;i<PS;i++)if(ca[i]!=cb[i])return 0;return 1;}
static void addshape(int s[PS][2]){int o[PS][2],i;norm(s,o);for(i=0;i<nshapes;i++)if(same(shapes[i],o))return;for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}nshapes++;}
static void gens(void){int b[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int c[PS][2],t[PS][2],m[PS][2],i,r;for(i=0;i<PS;i++){c[i][0]=b[i][0];c[i][1]=b[i][1];}for(r=0;r<4;r++){for(i=0;i<PS;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(i=0;i<PS;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}addshape(c);for(i=0;i<PS;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}}
static int w,h,NC;
static int P[3000][PS],np;
static int cl[300][100],cln[300],cov[300],nch;
static long nodes,limit;
static int solve(void){
    if(++nodes>limit)return -1;
    int c=-1,bestn=100000;
    for(int i=0;i<NC;i++)if(!cov[i]){int n=0;for(int k=0;k<cln[i];k++){int ok=1;for(int j=0;j<PS;j++)if(cov[P[cl[i][k]][j]]){ok=0;break;}n+=ok;}if(n<bestn){bestn=n;c=i;if(n<=1)break;}}
    if(c<0)return 1;
    if(bestn==0)return 0;
    for(int k=0;k<cln[c];k++){int p=cl[c][k],ok=1;for(int j=0;j<PS;j++)if(cov[P[p][j]]){ok=0;break;}if(!ok)continue;
        for(int j=0;j<PS;j++)cov[P[p][j]]=1;nch++;
        int r=solve(); if(r)return r; nch--;
        for(int j=0;j<PS;j++)cov[P[p][j]]=0;
        if(nodes>limit)return -1;}
    return 0;
}
int main(){
    gens();
    for(int a=2;a<=14;a++)for(int b=a;b<=14;b++){
        if((a*b)%7)continue;
        w=a;h=b;NC=a*b;np=0;
        for(int s=0;s<nshapes;s++)for(int dx=0;dx<w;dx++)for(int dy=0;dy<h;dy++){
            int used[PS],ok=1;
            for(int i=0;i<PS;i++){int x=((shapes[s][i][0]+dx)%w+w)%w,y=((shapes[s][i][1]+dy)%h+h)%h;P[np][i]=y*w+x;}
            /* check distinct */
            for(int i=0;i<PS&&ok;i++)for(int j=i+1;j<PS;j++)if(P[np][i]==P[np][j]){ok=0;break;}
            if(!ok)continue;
            np++;
        }
        for(int i=0;i<NC;i++){cov[i]=0;cln[i]=0;}
        for(int p=0;p<np;p++)for(int i=0;i<PS;i++)cl[P[p][i]][cln[P[p][i]]++]=p;
        nch=0;nodes=0;limit=3000000;
        int r=solve();
        printf("torus %dx%d: %s (%ld nodes, np=%d)\n",a,b,r==1?"TILEABLE":(r==0?"no":"unknown"),nodes,np);
        fflush(stdout);
    }
    return 0;
}
