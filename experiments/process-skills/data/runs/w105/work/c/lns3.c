#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXPL 40000
static int N=47,M=47,NN=2209;
static int base[8][7][2]; static int norient;
static int PLN; static int PL[MAXPL][7][2];
static int *cellHead,*nextPl,*plOfEntry;
static int occ[4096];
static unsigned char used[MAXPL];
static int solCnt=0;
static unsigned long long rng=1;
static inline unsigned long long xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static inline unsigned rnd(unsigned n){return (unsigned)(xr()%n);}
static unsigned char reg[4096];
static int regCells[4096]; static int nreg;
static int bestGlobal=0;
static double tstart;
static int cand[2048];
static void save(void){
    FILE*f=fopen("best_lns3.txt","w");
    for(int p=0;p<PLN;p++) if(used[p]){for(int k=0;k<7;k++)fprintf(f,"%d %d ",PL[p][k][0],PL[p][k][1]);fprintf(f,"\n");}
    fclose(f);
}
static void greedyFromScratch(void){
    memset(occ,0,NN);memset(used,0,PLN);solCnt=0;
    for(int c=0;c<NN;c++){
        if(occ[c])continue;
        int nc=0;
        for(int e=cellHead[c];e>=0&&nc<2048;e=nextPl[e]){
            int p=plOfEntry[e];int ok=1;
            for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(occ[cc]){ok=0;break;}}
            if(ok)cand[nc++]=p;
        }
        if(!nc)continue;
        int p=cand[rnd(nc)];
        for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=p+1;
        used[p]=1;solCnt++;
    }
}
int main(int argc,char**argv){
    int iters=atoi(argv[1]); rng=(unsigned long long)atoll(argv[2])|1;
    int minSide=atoi(argv[3]), maxSide=atoi(argv[4]);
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
    for(int i=0;i<NN;i++)cellHead[i]=-1;
    int ne=0;
    for(int p=0;p<PLN;p++)for(int k=0;k<7;k++){int c=PL[p][k][1]*N+PL[p][k][0];plOfEntry[ne]=p;nextPl[ne]=cellHead[c];cellHead[c]=ne++;}
    for(int it=0;it<2000;it++){ greedyFromScratch(); if(solCnt>bestGlobal){bestGlobal=solCnt;save();} }
    fprintf(stderr,"greedy best %d\n",bestGlobal);
    /* rebuild best from file */
    {FILE*f=fopen("best_lns3.txt","r"); memset(occ,0,NN);memset(used,0,PLN);solCnt=0;
     int a[7],b[7]; int x,y;
     while(1){int ok=1; for(int k=0;k<7;k++){ if(fscanf(f,"%d %d",&x,&y)!=2){ok=0;break;} a[k]=x;b[k]=y;}
       if(!ok)break;
       /* find placement */
       int p=-1;
       for(int e=cellHead[b[0]*N+a[0]];e>=0;e=nextPl[e]){int q=plOfEntry[e];int s=1;for(int k=0;k<7;k++)if(PL[q][k][0]!=a[k]||PL[q][k][1]!=b[k]){s=0;break;} if(s){p=q;break;}}
       if(p<0){fprintf(stderr,"err find\n");break;}
       for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=p+1; used[p]=1; solCnt++;
     }
     fclose(f); fprintf(stderr,"loaded %d\n",solCnt);
    }
    static int removed[4096];
    for(int it=0;it<iters;it++){
        int s=minSide+(int)rnd(maxSide-minSide+1);
        int x0=(int)rnd(N-s+1), y0=(int)rnd(M-s+1);
        int nremoved=0; nreg=0;
        for(int y=y0;y<y0+s;y++)for(int x=x0;x<x0+s;x++){
            int c=y*N+x;
            if(occ[c]>0){int p=occ[c]-1;
                for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=0;}
                used[p]=0;solCnt--;removed[nremoved++]=p;}
        }
        for(int y=y0;y<y0+s;y++)for(int x=x0;x<x0+s;x++){int c=y*N+x; if(!occ[c]&&!reg[c]){reg[c]=1;regCells[nreg++]=c;}}
        for(int i=0;i<nremoved;i++){int p=removed[i];for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(!reg[cc]){reg[cc]=1;regCells[nreg++]=cc;}}}
        for(int i=1;i<nreg;i++){int v=regCells[i],j=i-1;while(j>=0&&regCells[j]>v){regCells[j+1]=regCells[j];j--;}regCells[j+1]=v;}
        int added=0; static int addList[4096]; int addN=0;
        for(int i=0;i<nreg;i++){
            int c=regCells[i]; if(occ[c])continue;
            int nc=0;
            for(int e=cellHead[c];e>=0&&nc<2048;e=nextPl[e]){
                int p=plOfEntry[e];int ok=1;
                for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(!reg[cc]||occ[cc]){ok=0;break;}}
                if(ok)cand[nc++]=p;
            }
            if(!nc)continue;
            int p=cand[rnd(nc)];
            for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=p+1;
            used[p]=1;solCnt++;added++;addList[addN++]=p;
        }
        int accept = (added>nremoved) || (added==nremoved) || (added+1==nremoved && rnd(100)<3);
        if(!accept){
            for(int i=0;i<addN;i++){int p=addList[i];for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=0;used[p]=0;solCnt--;}
            for(int i=0;i<nreg;i++){int c=regCells[i]; if(occ[c]){/*shouldn't*/}}
            for(int i=0;i<nremoved;i++){int p=removed[i];used[p]=1;solCnt++;for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=p+1;}
        }
        for(int i=0;i<nreg;i++) reg[regCells[i]]=0;
        if(solCnt>bestGlobal){bestGlobal=solCnt;fprintf(stderr,"it %d best %d\n",it,bestGlobal);save();}
    }
    printf("%d\n",bestGlobal);
    return 0;
}
