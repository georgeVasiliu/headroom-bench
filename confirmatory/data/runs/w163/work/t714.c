#include <stdio.h>
#include <string.h>
#define PS 7
static int shapes[8][PS][2]; static int nshapes=0;
static void norm(int s[PS][2],int o[PS][2]){int mx=99,my=99,i;for(i=0;i<PS;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<PS;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
static int same(int a[PS][2],int b[PS][2]){int ca[PS],cb[PS],i,j,t;for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}for(i=0;i<PS;i++)if(ca[i]!=cb[i])return 0;return 1;}
static void addshape(int s[PS][2]){int o[PS][2],i;norm(s,o);for(i=0;i<nshapes;i++)if(same(shapes[i],o))return;for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}nshapes++;}
static void gens(void){int b[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int c[PS][2],t[PS][2],m[PS][2],i,r;for(i=0;i<PS;i++){c[i][0]=b[i][0];c[i][1]=b[i][1];}for(r=0;r<4;r++){for(i=0;i<PS;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(i=0;i<PS;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}addshape(c);for(i=0;i<PS;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}}
#define W 7
#define H 14
#define NC (W*H)
static int P[3000][PS],np;
static int cl[NC][100],cln[NC],cov[NC],chosen[100],nch;
static int solve(void){
    int c=-1,bestn=100000;
    for(int i=0;i<NC;i++)if(!cov[i]){int n=0;for(int k=0;k<cln[i];k++){int ok=1;for(int j=0;j<PS;j++)if(cov[P[cl[i][k]][j]]){ok=0;break;}n+=ok;}if(n<bestn){bestn=n;c=i;if(n<=1)break;}}
    if(c<0)return 1; if(bestn==0)return 0;
    for(int k=0;k<cln[c];k++){int p=cl[c][k],ok=1;for(int j=0;j<PS;j++)if(cov[P[p][j]]){ok=0;break;}if(!ok)continue;
        for(int j=0;j<PS;j++)cov[P[p][j]]=1;chosen[nch++]=p;
        if(solve())return 1; nch--;
        for(int j=0;j<PS;j++)cov[P[p][j]]=0;}
    return 0;
}
int main(){
    gens(); np=0;
    for(int s=0;s<nshapes;s++)for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
        int ok=1;
        for(int i=0;i<PS;i++){int x=((shapes[s][i][0]+dx)%W+W)%W,y=((shapes[s][i][1]+dy)%H+H)%H;P[np][i]=y*W+x;}
        for(int i=0;i<PS&&ok;i++)for(int j=i+1;j<PS;j++)if(P[np][i]==P[np][j]){ok=0;break;}
        if(ok)np++;
    }
    for(int i=0;i<NC;i++){cov[i]=0;cln[i]=0;}
    for(int p=0;p<np;p++)for(int i=0;i<PS;i++)cl[P[p][i]][cln[P[p][i]]++]=p;
    nch=0; if(!solve()){printf("fail\n");return 1;}
    /* print grid */
    char g[H][W+1];
    for(int y=0;y<H;y++){for(int x=0;x<W;x++)g[y][x]='.';g[y][W]=0;}
    char sym[]="0123456789abcdefghijklm";
    for(int i=0;i<nch;i++)for(int j=0;j<PS;j++){int c=P[chosen[i]][j];g[c/W][c%W]=sym[i];}
    for(int y=0;y<H;y++)printf("%s\n",g[y]);
    printf("pieces=%d\n",nch);
    return 0;
}
