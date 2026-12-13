#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXP 400
static int W=47,H=47,N=2209;
static unsigned short occ[64*64];   /* 0 free, else piece id+1 */
static int shapes[8][7][2]; static int ns;
static int pc[MAXP][7];
static int nPieces;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static int best[MAXP][7], nBest;
static int savedPiece[MAXP][7];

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

static inline int tryplace_at(int c, int out[7]){
    int x=c%W,y=c/W;
    int cs[64],ca[64],nc=0;
    for(int s=0;s<ns;s++)for(int ai=0;ai<7;ai++){
        int ok=1;
        int ax=shapes[s][ai][0],ay=shapes[s][ai][1];
        for(int j=0;j<7;j++){
            int nx=x+shapes[s][j][0]-ax, ny=y+shapes[s][j][1]-ay;
            if(nx<0||nx>=W||ny<0||ny>=H){ok=0;break;}
            if(occ[ny*W+nx]){ok=0;break;}
        }
        if(ok){cs[nc]=s;ca[nc]=ai;nc++;}
    }
    if(!nc) return 0;
    int pick=rndi(nc);
    int s=cs[pick],ai=ca[pick];
    int ax=shapes[s][ai][0],ay=shapes[s][ai][1];
    for(int j=0;j<7;j++){ int nx=x+shapes[s][j][0]-ax, ny=y+shapes[s][j][1]-ay; out[j]=ny*W+nx; }
    return 1;
}

static void place(int idx,int t[7]){ for(int j=0;j<7;j++){ occ[t[j]]=idx+1; pc[idx][j]=t[j]; } }
static void unplace(int idx){ for(int j=0;j<7;j++) occ[pc[idx][j]]=0; }
static void copy_piece(int dst,int src){ for(int j=0;j<7;j++) pc[dst][j]=pc[src][j]; }

static int flist[64*64];
static int greedy_region(int nfree){
    int start=nPieces;
    /* shuffle free cells */
    for(int i=nfree-1;i>0;i--){ int j=rndi(i+1); int t=flist[i];flist[i]=flist[j];flist[j]=t; }
    int pass=0;
    while(pass<6){
        int any=0;
        for(int i=0;i<nfree;i++){
            int c=flist[i];
            if(occ[c]) continue;
            int t[7];
            if(tryplace_at(c,t)){
                place(nPieces,t); nPieces++; any=1;
                for(int j=0;j<7;j++) occ[t[j]]=nPieces; /* ids already set in place */
            }
        }
        if(!any) break;
        pass++;
    }
    return nPieces-start;
}

static void save_best(void){
    if(nPieces>nBest){
        nBest=nPieces;
        memcpy(best,pc,sizeof(int)*7*nPieces);
        FILE*f=fopen("ls5_best.txt","w");
        for(int i=0;i<nBest;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",best[i][j]%W,best[i][j]/W); fprintf(f,"\n"); }
        fclose(f);
        fprintf(stderr,"BEST %d\n",nBest);
    }
}

int main(int argc,char**argv){
    if(argc>1) rs=strtoull(argv[1],0,10);
    long long iters = argc>2?atoll(argv[2]):1000000;
    int KMIN = argc>3?atoi(argv[3]):7;
    int KMAX = argc>4?atoi(argv[4]):13;
    genshapes();
    memset(occ,0,N); nPieces=0; nBest=0;
    /* initial fill: whole board, or load */
    if(argc>6){ FILE*f=fopen(argv[6],"r"); char line[512];
      while(f&&fgets(line,sizeof line,f)){ int v[14],k=0; char*p=line;
        while(k<14){ char*e; long x=strtol(p,&e,10); if(e==p)break; v[k++]=(int)x; p=e; }
        if(k<14) continue;
        for(int j=0;j<7;j++){ int c=v[2*j+1]*W+v[2*j]; occ[c]=nPieces+1; pc[nPieces][j]=c; }
        nPieces++; }
      if(f) fclose(f);
    } else { int nf=0; for(int i=0;i<N;i++) flist[nf++]=i; greedy_region(nf); }
    save_best();
    int removed[MAXP], nrem;
    for(long long it=0; it<iters; it++){
        int K = KMIN + rndi(KMAX-KMIN+1);
        int cx, cy;
        if(rndi(100)<50){
            /* pick a random free cell as center */
            int tries=0, c=-1;
            while(tries<200){ int t=rndi(N); if(!occ[t]){c=t;break;} tries++; }
            if(c<0){ cx=rndi(W); cy=rndi(H);} else {cx=c%W; cy=c/W;}
        } else { cx = rndi(W); cy = rndi(H); }
        int x0=cx-K/2, y0=cy-K/2, x1=x0+K, y1=y0+K;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>W)x1=W; if(y1>H)y1=H;
        static unsigned char mark[MAXP];
        nrem=0;
        for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
            int id=occ[y*W+x];
            if(id && !mark[id-1]){ mark[id-1]=1; removed[nrem++]=id-1; }
        }
        if(!nrem) continue;
        int before=nrem;
        for(int i=0;i<nrem;i++) for(int j=0;j<7;j++) savedPiece[i][j]=pc[removed[i]][j];
        /* rebuild piece list without removed ones */
        { int w=0;
          for(int i=0;i<nPieces;i++) if(!mark[i]){ if(w!=i) copy_piece(w,i); w++; }
          nPieces=w; }
        int nfree=0;
        for(int i=0;i<nrem;i++){ for(int j=0;j<7;j++){ int c=savedPiece[i][j]; occ[c]=0; flist[nfree++]=c; } }
        for(int i=0;i<nrem;i++) mark[removed[i]]=0;
        int added=greedy_region(nfree);
        if(added>=before || (added==before-1 && rndi(1000)<25)) save_best();
        else{
            for(int i=nPieces-1;i>=nPieces-added;i--) unplace(i);
            nPieces-=added;
            for(int i=0;i<nrem;i++){ place(nPieces,savedPiece[i]); nPieces++; }
        }
    }
    fprintf(stderr,"final best=%d\n",nBest);
    return 0;
}
