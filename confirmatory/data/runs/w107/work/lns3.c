#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define MAXPL 16000

static int npl;
static int pl[MAXPL][7];
static int cellStart[NN+1];
static int cellList[MAXPL*7];
static unsigned char occ[NN];

static int curCells[400][7]; static int nc;
static int bestCells[400][7]; static int nbest;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

static int shapes[8][7][2]; static int nshapes;
static void norm(int c[7][2], int out[7][2]){
    int mx=1000,my=1000,i;
    for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(i=0;i<7;i++){ out[i][0]=c[i][0]-mx; out[i][1]=c[i][1]-my; }
}
static void addshape(int c[7][2]){
    int o[7][2],i,j; norm(c,o);
    for(i=0;i<nshapes;i++){ int s=1;
        for(j=0;j<7;j++) if(shapes[i][j][0]!=o[j][0]||shapes[i][j][1]!=o[j][1]){s=0;break;}
        if(s) return; }
    for(j=0;j<7;j++){shapes[nshapes][j][0]=o[j][0];shapes[nshapes][j][1]=o[j][1];}
    nshapes++;
}
static void buildshapes(void){
    int b[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int c2[7][2],m[7][2],i,j,k;
    memcpy(c2,b,sizeof(c2));
    for(k=0;k<4;k++){
        for(i=0;i<7;i++){ m[i][0]=c2[i][1]; m[i][1]=-c2[i][0]; }
        memcpy(c2,m,sizeof(c2)); addshape(c2);
        for(i=0;i<7;i++){ m[i][0]=-c2[i][0]; m[i][1]=c2[i][1]; }
        addshape(m);
    }
}
static void buildplacements(void){
    int s,i,j,tx,ty,w,h;
    npl=0;
    for(s=0;s<nshapes;s++){
        w=0;h=0;
        for(j=0;j<7;j++){ if(shapes[s][j][0]+1>w)w=shapes[s][j][0]+1; if(shapes[s][j][1]+1>h)h=shapes[s][j][1]+1; }
        for(ty=0;ty+h<=N;ty++) for(tx=0;tx+w<=N;tx++){
            for(j=0;j<7;j++) pl[npl][j]=(ty+shapes[s][j][1])*N+(tx+shapes[s][j][0]);
            npl++; }
    }
    int *cnt=calloc(NN,sizeof(int));
    for(i=0;i<npl;i++) for(j=0;j<7;j++) cnt[pl[i][j]]++;
    int acc=0;
    for(i=0;i<NN;i++){ cellStart[i]=acc; acc+=cnt[i]; }
    cellStart[NN]=acc;
    int *pos=malloc(sizeof(int)*NN);
    for(i=0;i<NN;i++) pos[i]=cellStart[i];
    for(i=0;i<npl;i++) for(j=0;j<7;j++) cellList[pos[pl[i][j]]++]=i;
    free(cnt); free(pos);
}
static int freebuf[NN];
static int greedy_fill(int *ord,int nord){
    int i,j,k,added=0;
    for(i=0;i<nord;i++){
        int cell=ord[i];
        if(occ[cell]) continue;
        int s=cellStart[cell], e=cellStart[cell+1];
        int cntc=e-s; if(cntc<=0) continue;
        int off=rndi(cntc), found=-1;
        for(j=0;j<cntc;j++){
            int p=cellList[s+(off+j)%cntc]; int ok=1;
            for(k=0;k<7;k++) if(occ[pl[p][k]]){ok=0;break;}
            if(ok){ found=p; break; }
        }
        if(found>=0){
            for(j=0;j<7;j++){ occ[pl[found][j]]=1; curCells[nc][j]=pl[found][j]; }
            nc++; added++;
        }
    }
    return added;
}
static void writesol(const char*path,int cellarr[][7],int n){
    FILE*f=fopen(path,"w"); int i,j;
    for(i=0;i<n;i++){ for(j=0;j<7;j++) fprintf(f,"%d %d ",cellarr[i][j]%N,cellarr[i][j]/N); fprintf(f,"\n"); }
    fclose(f);
}
static int load(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return 0;
    int v[14],n=0,i,j;
    while(1){
        int got=0;
        for(i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1) break; got++; }
        if(got<14) break;
        for(j=0;j<7;j++){ curCells[n][j]=v[2*j+1]*N+v[2*j]; occ[curCells[n][j]]=1; }
        n++;
    }
    fclose(f); return n;
}

int main(int argc,char**argv){
    double tl= argc>1? atof(argv[1]):10.0;
    rs = argc>2? strtoull(argv[2],0,10):12345;
    if(!rs) rs=88172645463325252ULL;
    buildshapes(); buildplacements();
    clock_t t0=clock();
    int i,j,k;
    memset(occ,0,sizeof(occ));
    nc=load("/work/best.txt");
    if(nc<=0){ /* fallback greedy */
        int ord[NN]; for(i=0;i<NN;i++) ord[i]=i; greedy_fill(ord,NN);
    }
    nbest=nc; memcpy(bestCells,curCells,sizeof(curCells));
    fprintf(stderr,"start %d\n",nc);
    long iters=0,sinceimp=0;
    double el;
    while((el=(double)(clock()-t0)/CLOCKS_PER_SEC) < tl){
        iters++;
        int cx=rndi(N), cy=rndi(N);
        int rx=1+rndi(10), ry=1+rndi(10);
        int x0=cx-rx; if(x0<0)x0=0; int x1=cx+rx; if(x1>N-1)x1=N-1;
        int y0=cy-ry; if(y0<0)y0=0; int y1=cy+ry; if(y1>N-1)y1=N-1;
        static int removed[400][7]; int nrem=0;
        int newnc=0;
        for(i=0;i<nc;i++){
            int hit=0;
            for(j=0;j<7;j++){ int c=curCells[i][j]; int x=c%N,y=c/N;
                if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;} }
            if(hit){ for(j=0;j<7;j++){ removed[nrem][j]=curCells[i][j]; occ[curCells[i][j]]=0; } nrem++; }
            else { for(j=0;j<7;j++) curCells[newnc][j]=curCells[i][j]; newnc++; }
        }
        nc=newnc;
        int oldnc=nc;
        int nf=0;
        for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){ int c=y*N+x; if(!occ[c]) freebuf[nf++]=c; }
        for(i=nf-1;i>0;i--){ j=rndi(i+1); k=freebuf[i];freebuf[i]=freebuf[j];freebuf[j]=k; }
        greedy_fill(freebuf,nf);
        if(nc>=oldnc||rndi(15)==0){
            if(nc>nbest){ nbest=nc; memcpy(bestCells,curCells,sizeof(curCells)); writesol("/work/best.txt",bestCells,nbest); sinceimp=0; }
            else sinceimp++;
        } else {
            for(i=oldnc;i<nc;i++) for(j=0;j<7;j++) occ[curCells[i][j]]=0;
            nc=oldnc;
            for(i=0;i<nrem;i++){ for(j=0;j<7;j++){ occ[removed[i][j]]=1; curCells[nc][j]=removed[i][j]; } nc++; }
            sinceimp++;
        }
        if(sinceimp>30000){
            memset(occ,0,sizeof(occ)); nc=nbest; memcpy(curCells,bestCells,sizeof(curCells));
            for(i=0;i<nc;i++) for(j=0;j<7;j++) occ[curCells[i][j]]=1;
            sinceimp=0;
            int bx=rndi(N-16), by=rndi(N-16), nn=0;
            for(i=0;i<nc;i++){
                int hit=0;
                for(j=0;j<7;j++){ int c=curCells[i][j]; int x=c%N,y=c/N; if(x>=bx&&x<bx+16&&y>=by&&y<by+16){hit=1;break;} }
                if(hit){ for(j=0;j<7;j++) occ[curCells[i][j]]=0; }
                else { for(j=0;j<7;j++) curCells[nn][j]=curCells[i][j]; nn++; }
            }
            nc=nn;
            int nf2=0;
            for(int y=by;y<by+16&&y<N;y++) for(int x=bx;x<bx+16&&x<N;x++){ int c=y*N+x; if(!occ[c]) freebuf[nf2++]=c; }
            for(i=nf2-1;i>0;i--){ j=rndi(i+1); k=freebuf[i];freebuf[i]=freebuf[j];freebuf[j]=k; }
            greedy_fill(freebuf,nf2);
            if(nc>nbest){ nbest=nc; memcpy(bestCells,curCells,sizeof(curCells)); writesol("/work/best.txt",bestCells,nbest); }
        }
    }
    fprintf(stderr,"iters %ld best %d\n",iters,nbest);
    printf("SCORE %d\n",nbest);
    return 0;
}
