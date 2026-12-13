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

static int cur[400]; static int nc;
static int best[400]; static int nbest;
static int chosen[400]; static int nchosen;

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
    int cur2[7][2],m[7][2],i,j,k;
    memcpy(cur2,base,sizeof(cur2));
    for(k=0;k<4;k++){
        for(i=0;i<7;i++){ m[i][0]=cur2[i][1]; m[i][1]=-cur2[i][0]; }
        memcpy(cur2,m,sizeof(cur2));
        addshape(cur2);
        for(i=0;i<7;i++){ m[i][0]=-cur2[i][0]; m[i][1]=cur2[i][1]; }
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

/* greedy over cells in given order, only cells currently free; returns added count appended to cur */
static int greedy_fill(int *ord,int nord){
    int i,j,k;
    int added=0;
    for(i=0;i<nord;i++){
        int cell=ord[i];
        if(occ[cell]) continue;
        int s=cellStart[cell], e=cellStart[cell+1];
        int cntc=e-s; if(cntc<=0) continue;
        int off=rndi(cntc);
        int found=-1;
        for(j=0;j<cntc;j++){
            int p=cellList[s+(off+j)%cntc];
            int ok=1;
            for(k=0;k<7;k++) if(occ[pl[p][k]]){ok=0;break;}
            if(ok){ found=p; break; }
        }
        if(found>=0){
            for(j=0;j<7;j++) occ[pl[found][j]]=1;
            cur[nc++]=found; added++;
        }
    }
    return added;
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

static int freebuf[NN];

int main(int argc,char**argv){
    double tl= argc>1? atof(argv[1]):10.0;
    rs = argc>2? strtoull(argv[2],0,10):12345;
    if(!rs) rs=88172645463325252ULL;
    buildshapes(); buildplacements();
    clock_t t0=clock();
    int i,j,k;
    nbest=0;
    /* phase 1: greedy restarts with row-major order, random orientation preference */
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl*0.15){
        memset(occ,0,sizeof(occ)); nc=0;
        for(i=0;i<NN;i++) order[i]=i;
        int n=greedy_fill(order,NN);
        if(n>nbest){ nbest=n; memcpy(best,cur,sizeof(int)*n); writesol("/work/best.txt",best,nbest); }
    }
    /* phase 2: LNS from best */
    memset(occ,0,sizeof(occ)); nc=nbest; memcpy(cur,best,sizeof(int)*nbest);
    for(i=0;i<nc;i++) for(j=0;j<7;j++) occ[pl[cur[i]][j]]=1;
    long iters=0, sinceimp=0;
    double el;
    while((el=(double)(clock()-t0)/CLOCKS_PER_SEC) < tl){
        iters++;
        int cx=rndi(N), cy=rndi(N);
        int rx=1+rndi(6), ry=1+rndi(6);
        int x0=cx-rx; if(x0<0)x0=0; int x1=cx+rx; if(x1>N-1)x1=N-1;
        int y0=cy-ry; if(y0<0)y0=0; int y1=cy+ry; if(y1>N-1)y1=N-1;
        /* remove pieces intersecting window */
        static int removed[400]; int nrem=0;
        int newnc=0;
        for(i=0;i<nc;i++){
            int p=cur[i]; int hit=0;
            for(j=0;j<7;j++){
                int c=pl[p][j]; int x=c%N,y=c/N;
                if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;}
            }
            if(hit){ removed[nrem++]=p; for(j=0;j<7;j++) occ[pl[p][j]]=0; }
            else cur[newnc++]=p;
        }
        nc=newnc;
        int oldnc=nc;
        /* free cells in window */
        int nf=0;
        for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){ int c=y*N+x; if(!occ[c]) freebuf[nf++]=c; }
        for(i=nf-1;i>0;i--){ j=rndi(i+1); k=freebuf[i];freebuf[i]=freebuf[j];freebuf[j]=k; }
        greedy_fill(freebuf,nf);
        if(nc>=oldnc){
            if(nc>nbest){ nbest=nc; memcpy(best,cur,sizeof(int)*nc); writesol("/work/best.txt",best,nbest); sinceimp=0; }
            else sinceimp++;
        } else {
            /* revert: unplace added, restore removed */
            for(i=oldnc;i<nc;i++) for(j=0;j<7;j++) occ[pl[cur[i]][j]]=0;
            nc=oldnc;
            for(i=0;i<nrem;i++){ for(j=0;j<7;j++) occ[pl[removed[i]][j]]=1; cur[nc++]=removed[i]; }
            sinceimp++;
        }
        if(sinceimp>20000){
            /* restart from best with random shake */
            memset(occ,0,sizeof(occ)); nc=nbest; memcpy(cur,best,sizeof(int)*nbest);
            for(i=0;i<nc;i++) for(j=0;j<7;j++) occ[pl[cur[i]][j]]=1;
            sinceimp=0;
            /* remove a random 15x15 chunk */
            int bx=rndi(N-14), by=rndi(N-14);
            int nn=0;
            for(i=0;i<nc;i++){
                int p=cur[i]; int hit=0;
                for(j=0;j<7;j++){ int c=pl[p][j]; int x=c%N,y=c/N; if(x>=bx&&x<bx+15&&y>=by&&y<by+15){hit=1;break;} }
                if(hit){ for(j=0;j<7;j++) occ[pl[p][j]]=0; } else cur[nn++]=p;
            }
            nc=nn;
            int nf2=0;
            for(int y=by;y<by+15;y++) for(int x=bx;x<bx+15;x++){ int c=y*N+x; if(!occ[c]) freebuf[nf2++]=c; }
            for(i=nf2-1;i>0;i--){ j=rndi(i+1); k=freebuf[i];freebuf[i]=freebuf[j];freebuf[j]=k; }
            greedy_fill(freebuf,nf2);
            if(nc>nbest){ nbest=nc; memcpy(best,cur,sizeof(int)*nc); writesol("/work/best.txt",best,nbest); }
        }
    }
    fprintf(stderr,"iters %ld best %d\n",iters,nbest);
    printf("SCORE %d\n",nbest);
    return 0;
}
