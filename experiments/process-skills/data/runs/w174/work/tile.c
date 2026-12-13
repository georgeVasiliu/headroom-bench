#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXW 64
#define MAXH 64
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

int W,H,HOLES,NC;
int covered[MAXW*MAXH];
int holesUsed=0;
typedef struct { int cells[7]; } Pl;
Pl *pls; int npl;
int *cellFirst,*cellList;
int chosen[MAXW*MAXH], isHole[MAXW*MAXH];
int saved[MAXW*MAXH], savedHole[MAXW*MAXH];
int nSol=0,bestHoles=99,found=0;
long long nodes=0,nodeLimit=200000000LL;

void addplace(int cells[7]){
    for(int i=0;i<7;i++) pls[npl].cells[i]=cells[i];
    npl++;
}

int dfs(int depth){
    if(nodes++>nodeLimit) return -1; /* abort */
    int c=-1;
    for(int i=0;i<NC;i++) if(!covered[i]){c=i;break;}
    if(c<0){
        if(!found||holesUsed<bestHoles){
            bestHoles=holesUsed;found=1;nSol=depth;
            memcpy(saved,chosen,sizeof(int)*depth); memcpy(savedHole,isHole,sizeof(int)*depth);
            fprintf(stderr,"FOUND holes=%d nodes=%lld\n",holesUsed,nodes);
            if(bestHoles==0) return 1;
        }
        return 0;
    }
    for(int t=cellFirst[c];t<cellFirst[c+1];t++){
        int p=cellList[t]; int ok=1;
        for(int i=0;i<7;i++) if(covered[pls[p].cells[i]]){ok=0;break;}
        if(!ok)continue;
        for(int i=0;i<7;i++) covered[pls[p].cells[i]]=1;
        chosen[depth]=p; isHole[depth]=0;
        int r=dfs(depth+1);
        for(int i=0;i<7;i++) covered[pls[p].cells[i]]=0;
        if(r==1) return 1;
        if(r==-1) return -1;
    }
    if(holesUsed<HOLES){
        covered[c]=2; holesUsed++; chosen[depth]=c; isHole[depth]=1;
        int r=dfs(depth+1);
        covered[c]=0; holesUsed--;
        if(r==1) return 1;
        if(r==-1) return -1;
    }
    return 0;
}

int main(int argc,char**argv){
    W=atoi(argv[1]); H=atoi(argv[2]); HOLES=atoi(argv[3]);
    if(argc>4) nodeLimit=atoll(argv[4]);
    NC=W*H;
    int cap=NC*16+1000;
    pls=malloc(sizeof(Pl)*cap); npl=0;
    for(int ref=0;ref<2;ref++)for(int r=0;r<4;r++){
        int xs[7],ys[7];
        for(int i=0;i<7;i++){int x=PX[i],y=PY[i]; if(ref)x=-x;
            for(int k=0;k<r;k++){int t=x;x=-y;y=t;}
            xs[i]=x;ys[i]=y;}
        int mnx=0,mny=0,mxx=0,mxy=0;
        for(int i=0;i<7;i++){if(xs[i]<mnx)mnx=xs[i];if(xs[i]>mxx)mxx=xs[i];if(ys[i]<mny)mny=ys[i];if(ys[i]>mxy)mxy=ys[i];}
        int w=mxx-mnx+1,h=mxy-mny+1;
        for(int oy=0;oy+h<=H;oy++)for(int ox=0;ox+w<=W;ox++){
            int cells[7];
            for(int i=0;i<7;i++) cells[i]=(oy+ys[i]-mny)*W+(ox+xs[i]-mnx);
            int dup=0;
            for(int p=0;p<npl&&!dup;p++){
                int cnt=0; for(int i=0;i<7;i++)for(int j=0;j<7;j++) if(pls[p].cells[i]==cells[j]){cnt++;break;}
                if(cnt==7)dup=1;
            }
            if(!dup) addplace(cells);
        }
    }
    fprintf(stderr,"W=%d H=%d placements=%d holes=%d\n",W,H,npl,HOLES);
    int *cnt=calloc(NC,sizeof(int));
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cnt[pls[p].cells[i]]++;
    cellFirst=malloc(sizeof(int)*(NC+1));
    cellFirst[0]=0;for(int c=0;c<NC;c++)cellFirst[c+1]=cellFirst[c]+cnt[c];
    cellList=malloc(sizeof(int)*(cellFirst[NC]+1));
    int *pos=malloc(sizeof(int)*NC);memcpy(pos,cellFirst,sizeof(int)*NC);
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cellList[pos[pls[p].cells[i]]++]=p;
    free(pos);free(cnt);
    memset(covered,0,sizeof(covered));
    dfs(0);
    if(found){
        printf("SOLUTION holes=%d\n",bestHoles);
        for(int d=0;d<nSol;d++){
            if(savedHole[d]){printf("HOLE %d %d\n",saved[d]%W,saved[d]/W);continue;}
            int p=saved[d];
            for(int i=0;i<7;i++){int cc=pls[p].cells[i];printf("%d %d ",cc%W,cc/W);}
            printf("\n");
        }
    } else printf("NONE\n");
    fprintf(stderr,"nodes=%lld found=%d best=%d\n",nodes,found,bestHoles);
    return 0;
}
