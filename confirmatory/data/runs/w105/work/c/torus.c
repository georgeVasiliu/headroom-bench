#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int A,B,NN;
static int base[8][7][2]; static int norient;
static int PL[100000][7][2]; static int PLN;
static int *cellHead,*nextPl,*plOfEntry;
static int occ[4096]; static int firstEmpty; static long long nodes,lim; static int aborted;
static int sol[4096]; static int solN;
static int dfs(void){
    if(aborted)return 0; nodes++; if(nodes>lim){aborted=1;return 0;}
    int c=firstEmpty; if(c>=NN) return 1;
    for(int e=cellHead[c];e>=0;e=nextPl[e]){
        int p=plOfEntry[e];int ok=1;
        for(int k=0;k<7;k++){int cc=((PL[p][k][1]%B+B)%B)*A+((PL[p][k][0]%A+A)%A); if(occ[cc]){ok=0;break;}}
        if(!ok)continue;
        for(int k=0;k<7;k++){int cc=((PL[p][k][1]%B+B)%B)*A+((PL[p][k][0]%A+A)%A);occ[cc]=1;}
        sol[solN++]=p;
        int old=firstEmpty; int nf=c+1; while(nf<NN&&occ[nf])nf++; firstEmpty=nf;
        if(dfs())return 1;
        firstEmpty=old; solN--;
        for(int k=0;k<7;k++){int cc=((PL[p][k][1]%B+B)%B)*A+((PL[p][k][0]%A+A)%A);occ[cc]=0;}
        if(aborted)return 0;
    }
    return 0;
}
int main(int argc,char**argv){
    A=atoi(argv[1]);B=atoi(argv[2]);lim=atoll(argv[3]); NN=A*B;
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,P,sizeof P); int cnt=0;
    for(int r=0;r<4;r++){
        for(int f2=0;f2<2;f2++){
            int mx=999,my=999; int tmp[7][2];
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(f2)x=-x; tmp[i][0]=x; tmp[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
            for(int i=0;i<7;i++){tmp[i][0]-=mx;tmp[i][1]-=my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            int found=0;
            for(int o=0;o<cnt;o++){int s=1;for(int i=0;i<7;i++)if(base[o][i][0]!=tmp[i][0]||base[o][i][1]!=tmp[i][1]){s=0;break;} if(s){found=1;break;}}
            if(!found){for(int i=0;i<7;i++){base[cnt][i][0]=tmp[i][0];base[cnt][i][1]=tmp[i][1];}cnt++;}
        }
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof cur);
    }
    norient=cnt; PLN=0;
    for(int o=0;o<norient;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(base[o][i][0]+1>w)w=base[o][i][0]+1; if(base[o][i][1]+1>h)h=base[o][i][1]+1;}
        if(w>A||h>B) continue;
        for(int ty=0;ty<B;ty++)for(int tx=0;tx<A;tx++){
            int ok=1; int used2[4096]; memset(used2,0,sizeof used2);
            for(int i=0;i<7;i++){int x=(tx+base[o][i][0])%A,y=(ty+base[o][i][1])%B; int c=y*A+x; if(used2[c]){ok=0;break;} used2[c]=1; PL[PLN][i][0]=tx+base[o][i][0];PL[PLN][i][1]=ty+base[o][i][1];}
            if(ok)PLN++;
        }
    }
    cellHead=malloc(4*NN); nextPl=malloc(4*(size_t)PLN*7); plOfEntry=malloc(4*(size_t)PLN*7);
    for(int i=0;i<NN;i++)cellHead[i]=-1; int ne=0;
    for(int p=0;p<PLN;p++)for(int k=0;k<7;k++){int c=((PL[p][k][1]%B+B)%B)*A+((PL[p][k][0]%A+A)%A);plOfEntry[ne]=p;nextPl[ne]=cellHead[c];cellHead[c]=ne++;}
    memset(occ,0,NN); firstEmpty=0; nodes=0; aborted=0; solN=0;
    int r=dfs();
    printf("torus %dx%d pieces=%d result=%d nodes=%lld aborted=%d\n",A,B,PLN,r,nodes,aborted);
    if(r){ for(int i=0;i<solN;i++){int p=sol[i];for(int k=0;k<7;k++)printf("%d %d ",PL[p][k][0],PL[p][k][1]);printf("\n");} }
    return 0;
}
