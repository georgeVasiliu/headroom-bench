#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
static int W=47,H=47,NC;
#define MAXP 20000
#define MAXNODE 200000
static int pl[MAXP][7]; static int np;
static int *cellpl[MAXNODE]; static int cellpln[MAXNODE]; static int cellcap[MAXNODE];
static int free_[MAXNODE], avail[MAXNODE];
static int stamp_[MAXP]; static int curstamp=1;
static struct timeval t0; static double elapsed(){struct timeval t;gettimeofday(&t,0);return (t.tv_sec-t0.tv_sec)+(t.tv_usec-t0.tv_usec)*1e-6;}
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nshapes;
static void normshape(int cells[7][2],int out[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(cells[i][0]<mx)mx=cells[i][0];if(cells[i][1]<my)my=cells[i][1];}for(int i=0;i<7;i++){out[i][0]=cells[i][0]-mx;out[i][1]=cells[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int a=out[i][0],b=out[i][1];out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}}
static void addshape(int s[7][2]){int n[7][2];normshape(s,n);for(int k=0;k<nshapes;k++){int same=1;for(int i=0;i<7;i++)if(shapes[k][i][0]!=n[i][0]||shapes[k][i][1]!=n[i][1]){same=0;break;}if(same)return;}for(int i=0;i<7;i++){shapes[nshapes][i][0]=n[i][0];shapes[nshapes][i][1]=n[i][1];}nshapes++;}
static void genshapes(){int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}addshape(cur);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}addshape(m);}}
static int placed[MAXP]; static int nplaced;
static int plid[MAXP];
static void place(int p){
    for(int i=0;i<7;i++) free_[pl[p][i]]=0;
    curstamp++;
    for(int i=0;i<7;i++){int c=pl[p][i];for(int k=0;k<cellpln[c];k++){int q=cellpl[c][k];if(stamp_[q]==curstamp)continue;stamp_[q]=curstamp;for(int j=0;j<7;j++){int d=pl[q][j];if(free_[d])avail[d]--;}}}
    placed[nplaced++]=p;
}
static void reset_all(){
    for(int c=0;c<NC;c++){free_[c]=1;avail[c]=cellpln[c];}
    for(int q=0;q<np;q++)stamp_[q]=0;
    curstamp=1; nplaced=0;
}
static int greedy_fill(int useMRV){
    int empty=0;
    for(int c=0;c<NC;c++) if(free_[c]&&avail[c]>0) empty++;
    while(empty>0){
        int best=-1,bv=1<<30;
        /* find min avail among free cells */
        for(int c=0;c<NC;c++){ if(free_[c]&&avail[c]>0&&avail[c]<bv){bv=avail[c];best=c;} }
        if(best<0)break;
        /* among placements covering best that are fully free, pick random */
        int cand[600],nc2=0;
        for(int k=0;k<cellpln[best];k++){int q=cellpl[best][k];int ok=1;for(int j=0;j<7;j++)if(!free_[pl[q][j]]){ok=0;break;}if(ok)cand[nc2++]=q;}
        if(nc2==0){ /* shouldn't happen since avail>0 */
            avail[best]=0; empty--; continue; }
        int p=cand[rand()%nc2];
        place(p);
        empty=0; for(int c=0;c<NC;c++) if(free_[c]&&avail[c]>0) empty++;
    }
    return nplaced;
}
int main(int argc,char**argv){
    double timelimit=30; unsigned seed=1; const char*outf="sol.txt";
    for(int i=1;i<argc;i++){if(!strcmp(argv[i],"-t"))timelimit=atof(argv[++i]);else if(!strcmp(argv[i],"-seed"))seed=atoi(argv[++i]);else if(!strcmp(argv[i],"-o"))outf=argv[++i];}
    gettimeofday(&t0,0); srand(seed);
    NC=W*H; genshapes();
    np=0;
    for(int s=0;s<nshapes;s++)for(int dx=-4;dx<W+4;dx++)for(int dy=-4;dy<H+4;dy++){int ok=1;for(int i=0;i<7;i++){int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy;if(x<0||x>=W||y<0||y>=H){ok=0;break;}pl[np][i]=y*W+x;}if(ok)np++;}
    for(int c=0;c<NC;c++){cellpln[c]=0;cellcap[c]=64;cellpl[c]=malloc(sizeof(int)*64);}
    for(int q=0;q<np;q++)for(int i=0;i<7;i++){int c=pl[q][i];if(cellpln[c]>=cellcap[c]){cellcap[c]*=2;cellpl[c]=realloc(cellpl[c],sizeof(int)*cellcap[c]);}cellpl[c][cellpln[c]++]=q;}
    int bestcount=-1; static int bestsol[MAXP];
    long long runs=0;
    while(elapsed()<timelimit){
        reset_all();
        greedy_fill(1);
        runs++;
        if(nplaced>bestcount){bestcount=nplaced;memcpy(bestsol,placed,sizeof(int)*nplaced);
            FILE*f=fopen(outf,"w");
            for(int i=0;i<nplaced;i++){int p=bestsol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pl[p][j]%W,pl[p][j]/W);fprintf(f,"\n");}
            fclose(f);
            fprintf(stderr,"run %lld best=%d t=%.1f\n",runs,bestcount,elapsed());
        }
    }
    printf("BEST %d\n",bestcount);
    return 0;
}
