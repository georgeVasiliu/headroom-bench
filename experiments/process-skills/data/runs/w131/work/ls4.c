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
static int savedPiece[MAXP][7];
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
static int recount(int c){ int n=0,nc=ncand[c]; for(int k=0;k<nc;k++) if(okp(c,k)) n++; return n; }
static void placepiece(int c,int k){
    int *t=cand[(size_t)c*56+k];
    for(int j=0;j<7;j++){ occ[t[j]]=nPieces+1; pc[nPieces][j]=t[j]; cnt[t[j]]=-1; }
    nPieces++;
}
static void copy_piece(int dst,int src){ for(int j=0;j<7;j++) pc[dst][j]=pc[src][j]; }
static void load_file(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no file %s\n",fn);return;}
    char line[512]; nPieces=0;
    while(fgets(line,sizeof line,f)){
        int v[14]; int k=0; char*p=line;
        while(k<14){ char*e; long x=strtol(p,&e,10); if(e==p) break; v[k++]=(int)x; p=e; }
        if(k<14) continue;
        for(int j=0;j<7;j++){ int c=v[2*j+1]*W+v[2*j]; occ[c]=nPieces+1; pc[nPieces][j]=c; }
        nPieces++;
    }
    fclose(f);
}
static void save_best(void){
    if(nPieces>nBest){
        nBest=nPieces;
        memcpy(best,pc,sizeof(int)*7*nPieces);
        FILE*f=fopen("sol_ff.txt","w");
        for(int i=0;i<nBest;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",best[i][j]%W,best[i][j]/W); fprintf(f,"\n"); }
        fclose(f);
        fprintf(stderr,"BEST %d\n",nBest);
    }
}
static int S[600], nS;
static unsigned char inS[64*64];

int main(int argc,char**argv){
    if(argc>1) rs=strtoull(argv[1],0,10);
    long long iters = argc>2?atoll(argv[2]):200000;
    int KMIN = argc>3?atoi(argv[3]):8;
    int KMAX = argc>4?atoi(argv[4]):14;
    int mode = argc>5?atoi(argv[5]):0;   /* 0=failfirst, 1=random */
    genshapes(); buildcand();
    memset(occ,0,sizeof(occ)); nPieces=0;
    load_file(argc>6?argv[6]:"solution.txt");
    nBest=nPieces; memcpy(best,pc,sizeof(int)*7*nPieces);
    fprintf(stderr,"start %d\n",nPieces);
    int removed[MAXP], nrem;
    static unsigned char mark[MAXP];
    for(long long it=0; it<iters; it++){
        int K = KMIN + rndi(KMAX-KMIN+1);
        int cx=rndi(W), cy=rndi(H);
        int x0=cx-K/2, y0=cy-K/2, x1=x0+K, y1=y0+K;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>W)x1=W; if(y1>H)y1=H;
        nrem=0;
        for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
            int id=occ[y*W+x];
            if(id && !mark[id-1]){ mark[id-1]=1; removed[nrem++]=id-1; }
        }
        if(!nrem) continue;
        int before=nrem;
        for(int i=0;i<nrem;i++) for(int j=0;j<7;j++) savedPiece[i][j]=pc[removed[i]][j];
        { int w=0; for(int i=0;i<nPieces;i++) if(!mark[i]){ if(w!=i) copy_piece(w,i); w++; } nPieces=w;
          for(int i=0;i<nrem;i++) mark[removed[i]]=0; }
        nS=0;
        for(int i=0;i<nrem;i++) for(int j=0;j<7;j++){ int c=savedPiece[i][j]; occ[c]=0; if(!inS[c]){inS[c]=1;S[nS++]=c;} }
        for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){ int c=y*W+x; if(!occ[c]&&!inS[c]){inS[c]=1;S[nS++]=c;} }
        if(mode==0) for(int i=0;i<nS;i++) cnt[S[i]]=recount(S[i]);
        int added=0;
        for(;;){
            int bc=-1,bn=1000000;
            if(mode==0){
                for(int i=0;i<nS;i++){ int c=S[i]; if(!occ[c]&&cnt[c]>0&&cnt[c]<bn){bn=cnt[c];bc=c;} }
            } else {
                int nf=0;
                for(int i=0;i<nS;i++){ int c=S[i]; if(!occ[c]&&recount(c)>0){ if(rndi(++nf)==0) bc=c; } }
            }
            if(bc<0) break;
            int valid[56],nv=0,nc=ncand[bc];
            for(int k=0;k<nc;k++) if(okp(bc,k)) valid[nv++]=k;
            if(!nv){ if(mode==0) cnt[bc]=0; continue; }
            int k=valid[rndi(nv)];
            int *t=cand[(size_t)bc*56+k];
            int tx[7]; for(int j=0;j<7;j++) tx[j]=t[j];
            placepiece(bc,k); added++;
            if(mode==0){
                int lo=1<<30,hi=-1;
                for(int j=0;j<7;j++){ int x=tx[j]%W,y=tx[j]/W; if(x<lo)lo=x; if(x>hi)hi=x; if(y<lo)lo=y; if(y>hi)hi=y; }
                /* recompute cnt for free cells in S near placed cells */
                for(int i=0;i<nS;i++){ int c=S[i]; if(occ[c]) continue; int x=c%W,y=c/W;
                    if(x>=lo-4&&x<=hi+4&&y>=lo-4&&y<=hi+4) cnt[c]=recount(c); }
            }
        }
        if(added>=before){ save_best(); }
        else{
            for(int i=nPieces-1;i>=nPieces-added;i--) for(int j=0;j<7;j++) occ[pc[i][j]]=0;
            nPieces-=added;
            for(int i=0;i<nrem;i++){ for(int j=0;j<7;j++){ occ[savedPiece[i][j]]=nPieces+1; pc[nPieces][j]=savedPiece[i][j]; } nPieces++; }
        }
        for(int i=0;i<nS;i++) inS[S[i]]=0;
    }
    fprintf(stderr,"final best=%d\n",nBest);
    return 0;
}
