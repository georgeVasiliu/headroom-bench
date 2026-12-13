#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define H 47
#define NC (W*H)
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

typedef struct{int c[7];}Pl;
static Pl pls[20000]; static int npl=0;
static int cf[NC+1], cl[200000];

static int occ[NC];
static int ishole[NC];

static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}

static void build(){
    for(int ref=0;ref<2;ref++)for(int r=0;r<4;r++){
        int xs[7],ys[7];
        for(int i=0;i<7;i++){int x=PX[i],y=PY[i];if(ref)x=-x;
            for(int k=0;k<r;k++){int t=x;x=-y;y=t;}xs[i]=x;ys[i]=y;}
        int mnx=0,mny=0,mxx=0,mxy=0;
        for(int i=0;i<7;i++){if(xs[i]<mnx)mnx=xs[i];if(xs[i]>mxx)mxx=xs[i];if(ys[i]<mny)mny=ys[i];if(ys[i]>mxy)mxy=ys[i];}
        int w=mxx-mnx+1,h=mxy-mny+1;
        for(int oy=0;oy+h<=H;oy++)for(int ox=0;ox+w<=W;ox++){
            int cells[7];
            for(int i=0;i<7;i++)cells[i]=(oy+ys[i]-mny)*W+(ox+xs[i]-mnx);
            int dup=0;
            for(int p=0;p<npl&&!dup;p++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(pls[p].c[i]==cells[j]){cnt++;break;}if(cnt==7)dup=1;}
            if(dup)continue;
            for(int i=0;i<7;i++)pls[npl].c[i]=cells[i];
            npl++;
        }
    }
    static int cnt[NC];
    memset(cnt,0,sizeof(cnt));
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cnt[pls[p].c[i]]++;
    cf[0]=0;for(int c=0;c<NC;c++)cf[c+1]=cf[c]+cnt[c];
    static int pos[NC];memcpy(pos,cf,sizeof(pos));
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cl[pos[pls[p].c[i]]++]=p;
}
static inline int fits(int p){for(int i=0;i<7;i++){int c=pls[p].c[i];if(occ[c]>=0||ishole[c])return 0;}return 1;}
static inline void put(int p){for(int i=0;i<7;i++)occ[pls[p].c[i]]=p;}
static inline void unput(int p){for(int i=0;i<7;i++)occ[pls[p].c[i]]=-1;}

static int holes=0;
static int countHoles(){int h=0;for(int c=0;c<NC;c++)if(occ[c]==-1)h++;return h;}
static int bestHoles=1<<30;
static int bestN=0;
static void saveBest(){
    FILE*f=fopen("best.txt","w");
    int n=0;
    for(int c=0;c<NC;c++){int p=occ[c];if(p>=0){int first=1;for(int i=0;i<7;i++)if(pls[p].c[i]<c)first=0;
        if(first){n++;for(int j=0;j<7;j++)fprintf(f,"%d %d ",pls[p].c[j]%W,pls[p].c[j]/W);fprintf(f,"\n");}}}
    fclose(f);bestN=n;
}
static void tryRecord(){
    int h=countHoles();
    if(h<bestHoles){bestHoles=h;saveBest();
        printf("best holes=%d pieces=%d\n",h,bestN);fflush(stdout);}
}

/* ---------------- sub-solve over region ---------------- */
static int Ridx[NC];
static int Rcells[1600]; static int nR;
static int Floc[1600]; static int nF; static int pos;
static int subSol[500]; static int subN;
static int subBest; static int nodeLimit; static long long nodes; static int abortFlag;
static int budget;
static int pieceList[500]; static int npieces;

static void sub_dfs(int used){
    if(abortFlag)return;
    if(++nodes>nodeLimit){abortFlag=1;return;}
    while(pos<nF){int cc=Floc[pos];if(occ[cc]<0&&!ishole[cc])break;pos++;}
    if(pos>=nF){
        if(used<subBest){subBest=used;subN=npieces;memcpy(subSol,pieceList,sizeof(int)*npieces);}
        if(used==0)abortFlag=2;
        return;
    }
    int c=Floc[pos];
    int savedpos=pos;
    for(int t=cf[c];t<cf[c+1];t++){
        int p=cl[t];int ok=1;
        for(int i=0;i<7;i++){int cc=pls[p].c[i];if(Ridx[cc]<0||occ[cc]>=0||ishole[cc]){ok=0;break;}}
        if(!ok)continue;
        pos=savedpos;
        put(p);pieceList[npieces++]=p;
        sub_dfs(used);
        npieces--;unput(p);
        if(abortFlag)return;
    }
    if(used<budget){
        pos=savedpos;
        ishole[c]=1;
        sub_dfs(used+1);
        ishole[c]=0;
        if(abortFlag)return;
    }
}

static int holeList[2209];
static void lns(int ws){
    int seed=-1;
    if((rnd()&3)&&holes>0){
        int k=0;
        for(int c=0;c<NC;c++)if(occ[c]==-1)holeList[k++]=c;
        if(k)seed=holeList[rndi(k)];
    }
    int wx,wy;
    if(seed>=0){wx=seed%W-ws/2;wy=seed/W-ws/2;}
    else{wx=rndi(W-ws+1);wy=rndi(H-ws+1);}
    if(wx<0)wx=0;if(wy<0)wy=0;if(wx+ws>W)wx=W-ws;if(wy+ws>H)wy=H-ws;
    static int mark[20000]; static int stamp=0; stamp++;
    int removed[600];int nrem=0;
    memset(Ridx,0xff,sizeof(Ridx));
    nR=0;
    for(int y=wy;y<wy+ws;y++)for(int x=wx;x<wx+ws;x++){int c=y*W+x;if(Ridx[c]<0){Ridx[c]=1;Rcells[nR++]=c;}
        int p=occ[y*W+x];if(p>=0&&mark[p]!=stamp){mark[p]=stamp;if(nrem<600)removed[nrem++]=p;}}
    if(nrem==0)return;
    for(int i=0;i<nrem;i++){int p=removed[i];for(int j=0;j<7;j++){int c=pls[p].c[j];if(Ridx[c]<0){Ridx[c]=1;Rcells[nR++]=c;}}}
    for(int i=1;i<nR;i++){int v=Rcells[i],j=i-1;while(j>=0&&Rcells[j]>v){Rcells[j+1]=Rcells[j];j--;}Rcells[j+1]=v;}
    for(int i=0;i<nR;i++)Ridx[Rcells[i]]=i;
    int oldHoles=0;
    for(int i=0;i<nR;i++)if(occ[Rcells[i]]==-1)oldHoles++;
    for(int i=0;i<nrem;i++)unput(removed[i]);
    nF=0;
    for(int i=0;i<nR;i++){int c=Rcells[i];if(occ[c]==-1)Floc[nF++]=c;}
    nodes=0;abortFlag=0;subBest=1<<30;subN=0;npieces=0;budget=oldHoles;pos=0;
    sub_dfs(0);
    int accept=0;
    if(subN>0||subBest==0){
        if(subBest<oldHoles)accept=1;
        else if(subBest==oldHoles)accept=(rnd()%4)!=0;
    }
    if(accept&&subBest<=oldHoles){for(int i=0;i<subN;i++)put(subSol[i]);}
    else {for(int i=0;i<nrem;i++)put(removed[i]);}
    holes=countHoles();
    tryRecord();
}

int main(int argc,char**argv){
    long long iters=atoll(argv[1]);
    if(argc>2)rngs=strtoull(argv[2],0,10)*2654435761ULL+12345;
    nodeLimit=argc>3?atoi(argv[3]):2000;
    int tlimit=argc>5?atoi(argv[5]):1000;
    build();
    memset(occ,-1,sizeof(occ));memset(ishole,0,sizeof(ishole));
    FILE*f=fopen(argv[4],"r");
    if(!f){
        for(int c=0;c<NC;c++){
            if(occ[c]>=0||ishole[c])continue;
            int cand[256],k=0;
            for(int t=cf[c];t<cf[c+1];t++){int p=cl[t];if(fits(p)&&k<256)cand[k++]=p;}
            if(k==0){ishole[c]=1;continue;}
            put(cand[rndi(k)]);
        }
        memset(ishole,0,sizeof(ishole));
    } else {
        char line[512];
        while(fgets(line,sizeof(line),f)){
            int v[14];int n=0;char*tok=strtok(line," \n");
            while(tok&&n<14){v[n++]=atoi(tok);tok=strtok(NULL," \n");}
            if(n<14)continue;
            int cells[7];
            for(int i=0;i<7;i++)cells[i]=v[2*i+1]*W+v[2*i];
            for(int p=0;p<npl;p++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(pls[p].c[i]==cells[j]){cnt++;break;}
                if(cnt==7){put(p);break;}}
        }
        fclose(f);
    }
    holes=countHoles();
    fprintf(stderr,"initial holes=%d\n",holes);
    tryRecord();
    time_t t0=time(NULL);
    for(long long it=0;it<iters;it++){
        int ws;
        int r=rndi(100);
        if(r<60)ws=5+rndi(5);
        else if(r<92)ws=9+rndi(6);
        else ws=15+rndi(8);
        lns(ws);
        if(bestHoles==4)break;
        if((it&31)==0&&time(NULL)-t0>=tlimit)break;
    }
    printf("FINAL holes=%d pieces=%d\n",bestHoles,bestN);
    return 0;
}
