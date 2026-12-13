#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NW 47
#define NH 47
#define NC (NW*NH)
#define MAXP 40000

int orients[8][7][2], nor;
int place[MAXP][7];
int nplace;
int cellplace[NC][80];
int ncellplace[NC];
unsigned char occupied[NC];
int cnt[NC];
unsigned char feas[MAXP];
unsigned char region[NC];
int sol[400][7];
int solc[400][7]; /* cell coords of current best */
int bestcount=-1;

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
            nplace++;
        }
    }
    memset(ncellplace,0,sizeof(ncellplace));
    for(int p=0;p<nplace;p++) for(int i=0;i<7;i++){ int c=place[p][i]; if(ncellplace[c]<80) cellplace[c][ncellplace[c]++]=p; }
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
int greedy(int outplace[800][7], int useRegion){
    int np=0;
    for(;;){
        int best=-1,bc=1<<30; int ties[64]; int nt=0;
        for(int c=0;c<NC;c++){
            if(occupied[c]||cnt[c]==0) continue;
            if(useRegion&&!region[c]) continue;
            if(cnt[c]<bc){ bc=cnt[c]; best=c; nt=0; ties[nt++]=c; }
            else if(cnt[c]==bc){ if(nt<64) ties[nt++]=c; }
        }
        if(best<0) break;
        int c = (nt>1 && (xr()&1)) ? ties[rnd(nt)] : best;
        if(cnt[c]<=0) continue;
        int opts[80]; int no=0;
        int *cl=cellplace[c]; int m=ncellplace[c];
        for(int k=0;k<m;k++){ int q=cl[k]; if(feas[q]) opts[no++]=q; }
        if(no==0){ region[c]=0; if(useRegion) continue; else continue; }
        int p=opts[rnd(no)];
        do_place(p);
        memcpy(outplace[np],place[p],sizeof(int)*7); np++;
        if(np>=780) break;
    }
    return np;
}
char outpath[256]="best.txt";
void save(const char*path){
    if(bestcount<1||bestcount>315) return;
    char tmp[300]; snprintf(tmp,sizeof(tmp),"%s.tmp",path);
    FILE*f=fopen(tmp,"w");
    for(int i=0;i<bestcount;i++)
        for(int j=0;j<7;j++) fprintf(f,"%d %d%s",sol[i][j]%NW, sol[i][j]/NW, j==6?"\n":" ");
    fclose(f);
    rename(tmp,path);
}
int main(int argc,char**argv){
    genorients(); build();
    double tlimit = argc>1?atof(argv[1]):60.0;
    rngstate = argc>2?strtoull(argv[2],0,10):12345;
    clock_t t0=clock();
    int outplace[800][7];
    /* initial: full greedy */
    memset(occupied,0,sizeof(occupied));
    rebuild();
    int nplaced=greedy(outplace,0);
    memcpy(sol,outplace,sizeof(int)*7*nplaced);
    if(argc>3) strncpy(outpath,argv[3],255);
    bestcount=nplaced; save(outpath);
    printf("init %d nplace %d\n",bestcount,nplace); fflush(stdout);
    /* piece-cell index for each solution piece */
    int solcell[400][7];
    int iter=0, acc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        /* choose ruin: BFS cluster of pieces */
        int useRect = (xr()%8)==0;
        int rx0=0,rx1=0,ry0=0,ry1=0;
        if(useRect){ int px=rnd(NW),py=rnd(NH); int rw=3+rnd(14),rh=3+rnd(14); rx0=px-rw/2;rx1=rx0+rw;ry0=py-rh/2;ry1=ry0+rh; }
        int startp = rnd(bestcount);
        int target = 4+rnd(20);
        int cellToPiece[NC]; for(int c=0;c<NC;c++) cellToPiece[c]=-1;
        for(int k=0;k<bestcount;k++) for(int j=0;j<7;j++) cellToPiece[sol[k][j]]=k;
        int chosen[400]; int nch=0; unsigned char mark[400]; memset(mark,0,sizeof(mark));
        int queue[400]; int qh=0,qt=0;
        if(useRect){
            for(int k=0;k<bestcount;k++){ int hit=0;
                for(int j=0;j<7;j++){ int c=sol[k][j]; int x=c%NW,y=c/NW; if(x>=rx0&&x<rx1&&y>=ry0&&y<ry1){hit=1;break;} }
                if(hit){ chosen[nch++]=k; mark[k]=1; } }
            if(nch==0){ chosen[nch++]=startp; mark[startp]=1; }
        } else { queue[qt++]=startp; mark[startp]=1; }
        while(qh<qt && nch<target){
            int p=queue[qh++]; chosen[nch++]=p;
            for(int i=0;i<7;i++){
                int c=sol[p][i];
                int x=c%NW,y=c/NW;
                for(int dx=-2;dx<=2;dx++)for(int dy=-2;dy<=2;dy++){
                    int xx=x+dx,yy=y+dy;
                    if(xx<0||xx>=NW||yy<0||yy>=NH) continue;
                    int k=cellToPiece[yy*NW+xx];
                    if(k>=0&&!mark[k]){ mark[k]=1; if(qt<400) queue[qt++]=k; }
                }
            }
        }
        /* build occupancy without chosen pieces */
        memset(occupied,0,sizeof(occupied));
        memset(region,0,sizeof(region));
        unsigned char rem[400]; memset(rem,0,sizeof(rem));
        for(int i=0;i<nch;i++) rem[chosen[i]]=1;
        int kept=0;
        for(int k=0;k<bestcount;k++) if(!rem[k]){ for(int j=0;j<7;j++) occupied[sol[k][j]]=1; kept++; }
        for(int i=0;i<nch;i++) for(int j=0;j<7;j++){ int c=sol[chosen[i]][j]; region[c]=1; }
        /* dilate region by 1 to include adjacent empty cells */
        for(int i=0;i<nch;i++) for(int j=0;j<7;j++){ int c=sol[chosen[i]][j]; int x=c%NW,y=c/NW;
            for(int dx=-1;dx<=1;dx++)for(int dy=-1;dy<=1;dy++){ int xx=x+dx,yy=y+dy; if(xx<0||xx>=NW||yy<0||yy>=NH)continue; region[yy*NW+xx]=1; } }
        rebuild();
        int add=greedy(outplace,1);
        if(add<380){ int more=greedy(outplace+add,0); add+=more; }
        int total=kept+add;
        if(total>315) { continue; }
        if(total>=bestcount){
            acc++;
            int idx=0;
            int newp[800][7];
            for(int k=0;k<bestcount;k++) if(!rem[k]){ memcpy(newp[idx],sol[k],sizeof(int)*7); idx++; }
            for(int i=0;i<add;i++){ memcpy(newp[idx],outplace[i],sizeof(int)*7); idx++; }
            memcpy(sol,newp,sizeof(int)*7*idx);
            bestcount=idx;
            save(outpath);
            printf("iter %d total %d\n",iter,bestcount); fflush(stdout);
        }
    }
    printf("final %d iters %d acc %d\n",bestcount,iter,acc);
    return 0;
}
