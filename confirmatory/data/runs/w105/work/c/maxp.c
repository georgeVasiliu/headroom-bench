#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int N,M,NN;
static int base[8][7][2]; static int norient;
static int PL[60000][7][2]; static int PLN;
static int *cellHead,*nextPl,*plOfEntry;
static int occ[4096]; static int firstEmpty;
static int curCnt,bestCnt; static int bestOcc[4096];
static long long nodes,lim; static int aborted;
static int freeCnt;
static void dfs(void){
    if(aborted)return; nodes++; if(nodes>lim){aborted=1;return;}
    if(curCnt+freeCnt/7<=bestCnt)return;
    int c=firstEmpty; if(c>=NN){ if(curCnt>bestCnt){bestCnt=curCnt;memcpy(bestOcc,occ,4*NN);} return;}
    for(int e=cellHead[c];e>=0;e=nextPl[e]){
        int p=plOfEntry[e];int ok=1;
        for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(occ[cc]){ok=0;break;}}
        if(!ok)continue;
        for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=1;}
        curCnt++;freeCnt-=7;
        int old=firstEmpty; int nf=c+1; while(nf<NN&&occ[nf])nf++; firstEmpty=nf;
        dfs();
        firstEmpty=old; freeCnt+=7; curCnt--;
        for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=0;}
        if(aborted)return;
    }
    occ[c]=2; freeCnt--;
    {int old=firstEmpty;int nf=c+1;while(nf<NN&&occ[nf])nf++;firstEmpty=nf; dfs(); firstEmpty=old;}
    freeCnt++; occ[c]=0;
}
int main(int argc,char**argv){
    N=atoi(argv[1]);M=atoi(argv[2]);lim=atoll(argv[3]); NN=N*M;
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
        for(int ty=0;ty+h<=M;ty++)for(int tx=0;tx+w<=N;tx++){
            for(int i=0;i<7;i++){PL[PLN][i][0]=tx+base[o][i][0];PL[PLN][i][1]=ty+base[o][i][1];}
            PLN++;
        }
    }
    cellHead=malloc(4*NN); nextPl=malloc(4*(size_t)PLN*7); plOfEntry=malloc(4*(size_t)PLN*7);
    for(int i=0;i<NN;i++)cellHead[i]=-1; int ne=0;
    for(int p=0;p<PLN;p++)for(int k=0;k<7;k++){int c=PL[p][k][1]*N+PL[p][k][0];plOfEntry[ne]=p;nextPl[ne]=cellHead[c];cellHead[c]=ne++;}
    memset(occ,0,NN); firstEmpty=0; curCnt=0; bestCnt=0; nodes=0; aborted=0; freeCnt=NN;
    dfs();
    printf("%dx%d max=%d bound=%d aborted=%d nodes=%lld\n",N,M,bestCnt,NN/7,aborted,nodes);
    if(bestCnt){
      for(int y=0;y<M;y++){for(int x=0;x<N;x++)putchar(bestOcc[y*N+x]==2?'.':(bestOcc[y*N+x]==1?'#':'?'));putchar('\n');}
    }
    return 0;
}
