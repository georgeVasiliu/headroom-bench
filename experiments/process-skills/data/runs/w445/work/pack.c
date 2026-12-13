#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXW 64
#define NW 47
#define NH 47
#define NC (NW*NH)
#define MAXP 30000

int orients[8][7][2], nor;
int place[MAXP][7];
int pbox[MAXP][4]; /* x0,y0,w,h */
int nplace;
int cellplace[NC][200];
int ncellplace[NC];
unsigned char occupied[NC];
int cnt[NC];
unsigned char feas[MAXP];
int region[NC]; /* 1 if cell is in active region */
int kept[NC];   /* piece id+1 for kept pieces, 0 empty */
int sol[400][7]; /* best solution cell coords */
int bestcount=-1;
int solplace[400][7];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

void canon(int c[7][2]){
    int mx=99,my=99,i;
    for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(c[b][0]<c[a][0]||(c[b][0]==c[a][0]&&c[b][1]<c[a][1])){int t=c[a][0];c[a][0]=c[b][0];c[b][0]=t;t=c[a][1];c[a][1]=c[b][1];c[b][1]=t;}
}
void genorients(){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cand[8][7][2]; int nc=0; int c[7][2],i,j,t;
    for(i=0;i<7;i++){c[i][0]=base[i][0];c[i][1]=base[i][1];}
    for(t=0;t<4;t++){
        if(t>0){ for(i=0;i<7;i++){int x=c[i][0],y=c[i][1]; c[i][0]=y; c[i][1]=-x;} }
        for(j=0;j<2;j++){
            int d[7][2];
            for(i=0;i<7;i++){ d[i][0]= j? -c[i][0]:c[i][0]; d[i][1]=c[i][1]; }
            canon(d);
            for(i=0;i<nc;i++) if(memcmp(cand[i],d,sizeof(d))==0) break;
            if(i==nc){ memcpy(cand[nc],d,sizeof(d)); nc++; }
        }
    }
    nor=nc; memcpy(orients,cand,sizeof(cand));
}
void build(){
    nplace=0;
    for(int o=0;o<nor;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(orients[o][i][0]>w)w=orients[o][i][0]; if(orients[o][i][1]>h)h=orients[o][i][1]; }
        for(int dx=0;dx+w<NW;dx++)for(int dy=0;dy+h<NH;dy++){
            for(int i=0;i<7;i++) place[nplace][i]=(orients[o][i][1]+dy)*NW+orients[o][i][0]+dx;
            pbox[nplace][0]=dx;pbox[nplace][1]=dy;pbox[nplace][2]=w+1;pbox[nplace][3]=h+1;
            nplace++;
        }
    }
    memset(ncellplace,0,sizeof(ncellplace));
    for(int p=0;p<nplace;p++) for(int i=0;i<7;i++){ int c=place[p][i]; cellplace[c][ncellplace[c]++]=p; }
}
void rebuild(){
    for(int c=0;c<NC;c++) cnt[c]=0;
    for(int p=0;p<nplace;p++){
        int ok=1;
        for(int i=0;i<7;i++) if(occupied[place[p][i]]){ok=0;break;}
        feas[p]=ok;
        if(ok) for(int i=0;i<7;i++) cnt[place[p][i]]++;
    }
}
void do_place(int p){
    for(int i=0;i<7;i++) occupied[place[p][i]]=1;
    for(int i=0;i<7;i++){
        int x=place[p][i]; int *cl=cellplace[x]; int m=ncellplace[x];
        for(int k=0;k<m;k++){ int q=cl[k]; if(feas[q]){ feas[q]=0; for(int j=0;j<7;j++) cnt[place[q][j]]--; } }
    }
}
/* greedy fill restricted to region cells; returns number placed, list in outplace */
int greedy(int outplace[400][7], int maxtries){
    int np=0;
    for(;;){
        int best=-1,bc=1<<30; int ties[NC]; int nt=0;
        for(int c=0;c<NC;c++){
            if(occupied[c]||!region[c]||cnt[c]==0) continue;
            if(cnt[c]<bc){ bc=cnt[c]; best=c; nt=0; ties[nt++]=c; }
            else if(cnt[c]==bc){ if(nt<NC) ties[nt++]=c; }
        }
        if(best<0) break;
        /* pick a random tie */
        int c = (nt>1 && (xr()&3)==0) ? ties[rnd(nt)] : best;
        if(cnt[c]<=0) { /* stale */ continue; }
        /* collect feasible placements covering c */
        int opts[200]; int no=0;
        int *cl=cellplace[c]; int m=ncellplace[c];
        for(int k=0;k<m;k++){ int q=cl[k]; if(feas[q]) opts[no++]=q; }
        if(no==0){ region[c]=0; continue; }
        int p=opts[rnd(no)];
        do_place(p);
        memcpy(outplace[np],place[p],sizeof(int)*7); np++;
        if(np>=maxtries) break;
    }
    return np;
}
void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<bestcount;i++){
        for(int j=0;j<7;j++) fprintf(f,"%d %d%s",solplace[i][j]%NW, solplace[i][j]/NW, j==6?"\n":" ");
    }
    fclose(f);
}
int main(int argc,char**argv){
    genorients(); build();
    double tlimit = argc>1?atof(argv[1]):60.0;
    rngstate = argc>2?strtoull(argv[2],0,10):12345;
    clock_t t0=clock();
    int nplaced;
    int outplace[400][7];
    int curpieces[400]; int ncur=0;
    int tmp[400][7];
    /* initial full greedy */
    memset(occupied,0,sizeof(occupied));
    for(int c=0;c<NC;c++) region[c]=1;
    rebuild();
    nplaced=greedy(outplace,400);
    memcpy(solplace,outplace,sizeof(int)*7*nplaced);
    bestcount=nplaced; save("best.txt");
    printf("init %d\n",bestcount); fflush(stdout);
    int iter=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        /* ruin & recreate from best solution */
        int px=rnd(NW), py=rnd(NH);
        int rw=4+rnd(12), rh=4+rnd(12);
        int x0=px-rw/2, x1=x0+rw, y0=py-rh/2, y1=y0+rh;
        /* rebuild board from best, removing pieces intersecting region */
        memset(occupied,0,sizeof(occupied));
        ncur=0;
        for(int i=0;i<bestcount;i++){
            int hit=0;
            for(int j=0;j<7;j++){ int x=solplace[i][j]%NW, y=solplace[i][j]/NW; if(x>=x0&&x<x1&&y>=y0&&y<y1){hit=1;break;} }
            if(!hit){ for(int j=0;j<7;j++) occupied[solplace[i][j]]=1; curpieces[ncur++]=i; }
        }
        for(int c=0;c<NC;c++){
            int x=c%NW,y=c/NW;
            region[c]=(x>=x0-1&&x<x1+1&&y>=y0-1&&y<y1+1)?1:0;
        }
        rebuild();
        int add=greedy(outplace,400);
        int total=ncur+add;
        if(total>=bestcount){
            /* compose new solution */
            int idx=0;
            for(int i=0;i<ncur;i++){ memcpy(solplace[idx],solplace[curpieces[i]],sizeof(int)*7); idx++; }
            for(int i=0;i<add;i++){ memcpy(solplace[idx],outplace[i],sizeof(int)*7); idx++; }
            bestcount=idx;
            save("best.txt");
            printf("iter %d total %d\n",iter,bestcount); fflush(stdout);
        }
    }
    printf("final %d iters %d\n",bestcount,iter);
    return 0;
}
