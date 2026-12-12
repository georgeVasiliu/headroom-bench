#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXP 400
static int W=47,H=47,N=2209;
static unsigned short occ[64*64];
static int shapes[8][7][2]; static int ns;
static int pc[MAXP][7];
static int nPieces;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static int best[MAXP][7], nBest;
static int (*cand)[7];
static int ncand[64*64];
static int cnt[64*64];

static void genshapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    for(int refl=0;refl<2;refl++)for(int rot=0;rot<4;rot++){
        int p[7][2];
        for(int i=0;i<7;i++){ int x=base[i][0],y=base[i][1]; if(refl)x=-x;
            for(int r=0;r<rot;r++){int nx=y,ny=-x;x=nx;y=ny;} p[i][0]=x;p[i][1]=y; }
        int mx=1000,my=1000;
        for(int i=0;i<7;i++){if(p[i][0]<mx)mx=p[i][0];if(p[i][1]<my)my=p[i][1];}
        for(int i=0;i<7;i++){p[i][0]-=mx;p[i][1]-=my;}
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
            if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){
                int t=p[i][0];p[i][0]=p[j][0];p[j][0]=t;t=p[i][1];p[i][1]=p[j][1];p[j][1]=t;}
        int dup=0;
        for(int k=0;k<nseen;k++){int same=1;
            for(int i=0;i<7;i++) if(seen[k][i][0]!=p[i][0]||seen[k][i][1]!=p[i][1]){same=0;break;}
            if(same){dup=1;break;}}
        if(!dup){for(int i=0;i<7;i++){seen[nseen][i][0]=p[i][0];seen[nseen][i][1]=p[i][1];}nseen++;}
    }
    ns=nseen;
    for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shapes[k][i][0]=seen[k][i][0];shapes[k][i][1]=seen[k][i][1];}
}

static void buildcand(void){
    cand=malloc(sizeof(int)*7*56*N);
    for(int c=0;c<N;c++){
        int x=c%W,y=c/W; ncand[c]=0;
        for(int s=0;s<ns;s++)for(int ai=0;ai<7;ai++){
            int ax=shapes[s][ai][0],ay=shapes[s][ai][1],ok=1;
            int t[7];
            for(int j=0;j<7;j++){
                int nx=x+shapes[s][j][0]-ax, ny=y+shapes[s][j][1]-ay;
                if(nx<0||nx>=W||ny<0||ny>=H){ok=0;break;}
                t[j]=ny*W+nx;
            }
            if(!ok) continue;
            for(int j=0;j<7;j++) cand[(size_t)c*56+ncand[c]][j]=t[j];
            ncand[c]++;
        }
    }
}
static inline int okp(int c,int k){
    int *t=cand[(size_t)c*56+k];
    for(int j=0;j<7;j++) if(occ[t[j]]) return 0;
    return 1;
}
static int recount(int c){
    int n=0,nc=ncand[c];
    for(int k=0;k<nc;k++) if(okp(c,k)) n++;
    return n;
}
static void save_best(void){
    if(nPieces>nBest){
        nBest=nPieces;
        memcpy(best,pc,sizeof(int)*7*nPieces);
        FILE*f=fopen("ff_best.txt","w");
        for(int i=0;i<nBest;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",best[i][j]%W,best[i][j]/W); fprintf(f,"\n"); }
        fclose(f);
        fprintf(stderr,"BEST %d\n",nBest);
    }
}
static void placepiece(int c,int k){
    int *t=cand[(size_t)c*56+k];
    for(int j=0;j<7;j++){ occ[t[j]]=nPieces+1; pc[nPieces][j]=t[j]; cnt[t[j]]=-1; }
    nPieces++;
}
static void update_around(int c){
    int x=c%W,y=c/W;
    int x0=x-4,x1=x+4,y0=y-4,y1=y+4;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=W)x1=W-1; if(y1>=H)y1=H-1;
    for(int yy=y0;yy<=y1;yy++)for(int xx=x0;xx<=x1;xx++){
        int cc=yy*W+xx;
        if(!occ[cc]) cnt[cc]=recount(cc);
    }
}
int main(int argc,char**argv){
    if(argc>1) rs=strtoull(argv[1],0,10);
    int restarts = argc>2?atoi(argv[2]):1;
    genshapes(); buildcand();
    for(int r=0;r<restarts;r++){
        memset(occ,0,sizeof(occ)); nPieces=0;
        for(int c=0;c<N;c++) cnt[c]=recount(c);
        for(;;){
            int bestc=-1,bestn=1000000;
            for(int c=0;c<N;c++) if(!occ[c]&&cnt[c]>0&&cnt[c]<bestn){bestn=cnt[c];bestc=c;}
            if(bestc<0) break;
            /* choose random valid placement at bestc */
            int valid[56],nv=0,nc=ncand[bestc];
            for(int k=0;k<nc;k++) if(okp(bestc,k)) valid[nv++]=k;
            if(!nv) { cnt[bestc]=0; continue; }
            int k=valid[rndi(nv)];
            placepiece(bestc,k);
            int *t=cand[(size_t)bestc*56+k];
            for(int j=0;j<7;j++) update_around(t[j]);
        }
        fprintf(stderr,"restart %d -> %d\n",r,nPieces);
        save_best();
    }
    return 0;
}
