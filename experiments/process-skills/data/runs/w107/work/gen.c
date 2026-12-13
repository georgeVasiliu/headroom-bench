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
static int chosen[400]; static int nchosen;
static int best[400]; static int nbest;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

static int shapes[8][7][2];
static int nshapes;

static void norm(int c[7][2], int out[7][2]){
    int mx=1000,my=1000,i;
    for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(i=0;i<7;i++){ out[i][0]=c[i][0]-mx; out[i][1]=c[i][1]-my; }
}

static void addshape(int c[7][2]){
    int o[7][2],i,j; norm(c,o);
    // dedupe
    for(i=0;i<nshapes;i++){
        int same=1;
        for(j=0;j<7;j++) if(shapes[i][j][0]!=o[j][0]||shapes[i][j][1]!=o[j][1]){same=0;break;}
        if(same) return;
    }
    for(j=0;j<7;j++){shapes[nshapes][j][0]=o[j][0];shapes[nshapes][j][1]=o[j][1];}
    nshapes++;
}

static void buildshapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],m[7][2],i,j,k;
    memcpy(cur,base,sizeof(cur));
    for(k=0;k<4;k++){
        for(i=0;i<7;i++){ m[i][0]=cur[i][1]; m[i][1]=-cur[i][0]; }
        memcpy(cur,m,sizeof(cur));
        addshape(cur);
        for(i=0;i<7;i++){ m[i][0]=-cur[i][0]; m[i][1]=cur[i][1]; }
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
            npl++;
        }
    }
    // cell -> placement lists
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

static int order[NN];

static int greedy(void){
    int i,j,c;
    memset(occ,0,sizeof(occ));
    nchosen=0;
    for(i=0;i<NN;i++) order[i]=i;
    // shuffle order
    for(i=NN-1;i>0;i--){ j=rndi(i+1); c=order[i];order[i]=order[j];order[j]=c; }
    for(i=0;i<NN;i++){
        int cell=order[i];
        if(occ[cell]) continue;
        int s=cellStart[cell], e=cellStart[cell+1];
        // random start offset scan
        int cntcand=e-s;
        int off=rndi(cntcand);
        int found=-1;
        for(j=0;j<cntcand;j++){
            int p=cellList[s+(off+j)%cntcand];
            int k,ok=1;
            for(k=0;k<7;k++) if(occ[pl[p][k]]){ok=0;break;}
            if(ok){ found=p; break; }
        }
        if(found>=0){
            for(j=0;j<7;j++) occ[pl[found][j]]=1;
            chosen[nchosen++]=found;
        }
    }
    return nchosen;
}

static void writesol(const char*path,int*sel,int n){
    FILE*f=fopen(path,"w");
    int i,j;
    for(i=0;i<n;i++){
        int*p=pl[sel[i]];
        for(j=0;j<7;j++) fprintf(f,"%d %d ",p[j]%N,p[j]/N);
        fprintf(f,"\n");
    }
    fclose(f);
}

int main(int argc,char**argv){
    double tl= argc>1? atof(argv[1]):5.0;
    rs = argc>2? strtoull(argv[2],0,10):12345;
    if(!rs) rs=88172645463325252ULL;
    buildshapes();
    buildplacements();
    fprintf(stderr,"shapes %d placements %d\n",nshapes,npl);
    clock_t t0=clock();
    long iters=0;
    nbest=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
        int n=greedy();
        iters++;
        if(n>nbest){ nbest=n; memcpy(best,chosen,sizeof(int)*n); writesol("/work/best.txt",best,nbest); }
    }
    fprintf(stderr,"iters %ld best %d\n",iters,nbest);
    printf("SCORE %d\n",nbest);
    return 0;
}
