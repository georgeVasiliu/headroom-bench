#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int W,H,NC;
int covered[4096];
typedef struct{int cells[7];}Pl;
Pl *pls;int npl=0;
int *cf,*cl;
int chosen[4096],isHole[4096];
int nSol=0,found=0;
long long nodes=0,nodeLimit=50000000LL;
int HOLES=0,holesUsed=0;
int dfs(int depth){
    if(nodes++>nodeLimit)return -1;
    int c=-1;
    for(int i=0;i<NC;i++)if(!covered[i]){c=i;break;}
    if(c<0){
        if(!found){found=1;nSol=depth;
            fprintf(stderr,"TORUS FOUND holes=%d nodes=%lld\n",holesUsed,nodes);
            for(int d=0;d<depth;d++){int p=chosen[d];for(int i=0;i<7;i++)printf("%d %d ",pls[p].cells[i]%W,pls[p].cells[i]/W);printf("\n");}}
        return 1;
    }
    for(int t=cf[c];t<cf[c+1];t++){
        int p=cl[t];int ok=1;
        for(int i=0;i<7;i++)if(covered[pls[p].cells[i]]){ok=0;break;}
        if(!ok)continue;
        for(int i=0;i<7;i++)covered[pls[p].cells[i]]=1;
        chosen[depth]=p;
        int r=dfs(depth+1);
        for(int i=0;i<7;i++)covered[pls[p].cells[i]]=0;
        if(r)return r;
    }
    return 0;
}
int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);NC=W*H;
    if(argc>3)nodeLimit=atoll(argv[3]);
    if(NC%7){printf("area not divisible\n");return 0;}
    pls=malloc(sizeof(Pl)*NC*20);
    /* all placements = (orientation, origin cell of shape's (0,0) anchor) -> use anchor = first cell */
    for(int ref=0;ref<2;ref++)for(int r=0;r<4;r++){
        int xs[7],ys[7];
        for(int i=0;i<7;i++){int x=PX[i],y=PY[i];if(ref)x=-x;
            for(int k=0;k<r;k++){int t=x;x=-y;y=t;}xs[i]=x;ys[i]=y;}
        int mnx=0,mny=0;for(int i=0;i<7;i++){if(xs[i]<mnx)mnx=xs[i];if(ys[i]<mny)mny=ys[i];}
        for(int i=0;i<7;i++){xs[i]-=mnx;ys[i]-=mny;}
        for(int oy=0;oy<H;oy++)for(int ox=0;ox<W;ox++){
            int cells[7],bad=0;
            for(int i=0;i<7;i++){int x=((ox+xs[i])%W+W)%W,y=((oy+ys[i])%H+H)%H;cells[i]=y*W+x;}
            for(int i=0;i<7&&!bad;i++)for(int j=i+1;j<7;j++)if(cells[i]==cells[j]){bad=1;break;}
            if(bad)continue;
            int dup=0;
            for(int p=0;p<npl&&!dup;p++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(pls[p].cells[i]==cells[j]){cnt++;break;}if(cnt==7)dup=1;}
            if(dup)continue;
            for(int i=0;i<7;i++)pls[npl].cells[i]=cells[i];
            npl++;
        }
    }
    fprintf(stderr,"torus %dx%d placements=%d\n",W,H,npl);
    int *cnt=calloc(NC,sizeof(int));
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cnt[pls[p].cells[i]]++;
    cf=malloc(sizeof(int)*(NC+1));cf[0]=0;for(int c=0;c<NC;c++)cf[c+1]=cf[c]+cnt[c];
    cl=malloc(sizeof(int)*(cf[NC]+1));
    int *pos=malloc(sizeof(int)*NC);memcpy(pos,cf,sizeof(int)*NC);
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cl[pos[pls[p].cells[i]]++]=p;
    memset(covered,0,sizeof(covered));
    int r=dfs(0);
    printf("%dx%d torus: %s (nodes=%lld)\n",W,H,found?"TILABLE":"no",nodes);
    return 0;
}
