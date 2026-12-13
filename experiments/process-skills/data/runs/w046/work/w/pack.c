#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 2000

static int shp[8][7][2];
static int nsh=0;

typedef struct { unsigned char x[7], y[7]; } Pl;
static Pl *pl;
static int npl;
static int pstart[NC+1];
static int *plist;

static int board[NC];
static int pcs[MAXP][7];
static int npc=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int bestboard[MAXP][7];
static int bestn=-1;

static void save(const char *fn,int n){
    FILE *f=fopen(fn,"w");
    for(int i=0;i<n;i++){
        for(int t=0;t<7;t++){ fprintf(f,"%d %d ", pcs[i][t]%N, pcs[i][t]/N); }
        fprintf(f,"\n");
    }
    fclose(f);
}

/* ---- DFS refill of a rectangle ---- */
static int rectx0,recty0,rectw,recth;
static int free_[NC];
static int curpath[MAXP], curdepth;
static int bestpath[MAXP], bestdepth;
static long nodes, nodelimit;

static int aborted;
static int dfs(void){
    if(aborted) return 0;
    if(curdepth>bestdepth){ bestdepth=curdepth; memcpy(bestpath,curpath,bestdepth*sizeof(int)); }
    nodes++;
    if(nodes>nodelimit){ aborted=1; return 0; }
    int c=-1;
    for(int y=recty0;y<recty0+recth;y++){
        int base=y*N;
        for(int x=rectx0;x<rectx0+rectw;x++){ int idx=base+x; if(free_[idx]){c=idx;goto found;} }
    }
    found:
    if(c<0) return 1;
    int st=pstart[c], en=pstart[c+1];
    for(int k=st;k<en;k++){
        int p=plist[k];
        Pl *P=&pl[p];
        int ok=1;
        for(int t=0;t<7;t++){ if(!free_[P->y[t]*N+P->x[t]]){ ok=0; break; } }
        if(!ok) continue;
        for(int t=0;t<7;t++) free_[P->y[t]*N+P->x[t]]=0;
        curpath[curdepth++]=p;
        if(dfs()) return 1;
        curdepth--;
        for(int t=0;t<7;t++) free_[P->y[t]*N+P->x[t]]=1;
    }
    free_[c]=0;
    int r=dfs();
    free_[c]=1;
    return r;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
    rs = seed*2654435761ULL+88172645463325252ULL;

    /* build shapes */
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2];
    for(int rot=0;rot<4;rot++){
        int cur[7][2];
        for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
        for(int r=0;r<rot;r++){ for(int i=0;i<7;i++){ int a=cur[i][0],b=cur[i][1]; cur[i][0]=b; cur[i][1]=-a; } }
        for(int mir=0;mir<2;mir++){
            int s[7][2];
            for(int i=0;i<7;i++){ s[i][0]= mir? -cur[i][0]:cur[i][0]; s[i][1]=cur[i][1]; }
            int mx=100,my=100;
            for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
            for(int i=0;i<7;i++){ s[i][0]-=mx; s[i][1]-=my; }
            /* dedupe */
            int dup=0;
            for(int q=0;q<nsh;q++){
                int cnt=0;
                for(int i=0;i<7;i++) for(int j=0;j<7;j++) if(shp[q][i][0]==s[j][0]&&shp[q][i][1]==s[j][1]){cnt++;}
                if(cnt==7){dup=1;break;}
            }
            if(!dup){ for(int i=0;i<7;i++){shp[nsh][i][0]=s[i][0];shp[nsh][i][1]=s[i][1];} nsh++; }
        }
    }
    fprintf(stderr,"shapes %d\n",nsh);

    /* placements */
    npl=0;
    int cap=8*N*N;
    pl=malloc(sizeof(Pl)*cap);
    for(int s=0;s<nsh;s++){
        int sw=0,sh=0;
        for(int i=0;i<7;i++){ if(shp[s][i][0]>sw)sw=shp[s][i][0]; if(shp[s][i][1]>sh)sh=shp[s][i][1]; }
        for(int dx=0;dx+sw<N;dx++) for(int dy=0;dy+sh<N;dy++){
            Pl *P=&pl[npl++];
            for(int i=0;i<7;i++){ P->x[i]=dx+shp[s][i][0]; P->y[i]=dy+shp[s][i][1]; }
        }
    }
    fprintf(stderr,"placements %d\n",npl);
    int *cnt=calloc(NC,sizeof(int));
    for(int p=0;p<npl;p++) for(int t=0;t<7;t++) cnt[pl[p].y[t]*N+pl[p].x[t]]++;
    pstart[0]=0;
    for(int i=0;i<NC;i++) pstart[i+1]=pstart[i]+cnt[i];
    plist=malloc(sizeof(int)*pstart[NC]);
    int *fill=calloc(NC,sizeof(int));
    for(int p=0;p<npl;p++) for(int t=0;t<7;t++){ int idx=pl[p].y[t]*N+pl[p].x[t]; plist[pstart[idx]+fill[idx]++]=p; }

    int order[NC];
    double t0=now();
    int best=0;
    /* greedy restarts */
    int restarts=0;
    while(now()-t0<tlimit*0.15){
        restarts++;
        memset(board,0,sizeof(board)); npc=0;
        for(int i=0;i<NC;i++) order[i]=i;
        for(int i=NC-1;i>0;i--){int j=rndint(i+1); int t=order[i];order[i]=order[j];order[j]=t;}
        for(int oi=0;oi<NC;oi++){
            int c=order[oi];
            if(board[c]) continue;
            int st=pstart[c], en=pstart[c+1];
            int cand[256]; int nc2=0;
            for(int k=st;k<en;k++){
                int p=plist[k]; Pl *P=&pl[p]; int ok=1;
                for(int t=0;t<7;t++){ if(board[P->y[t]*N+P->x[t]]){ok=0;break;} }
                if(ok){ cand[nc2++]=p; if(nc2>=256)break; }
            }
            if(!nc2) continue;
            int p=cand[rndint(nc2)];
            Pl *P=&pl[p];
            npc++;
            for(int t=0;t<7;t++){ int idx=P->y[t]*N+P->x[t]; board[idx]=npc; pcs[npc-1][t]=idx; }
        }
        if(npc>best){ best=npc; memcpy(bestboard,pcs,sizeof(int)*7*best); save("/work/w/best.txt",best); fprintf(stderr,"greedy %d (r=%d)\n",best,restarts); }
    }
    fprintf(stderr,"restarts %d best %d\n",restarts,best);
    if(npc>0 && npc>best){ best=npc; memcpy(bestboard,pcs,sizeof(int)*7*best); }
    /* load best */
    memcpy(pcs,bestboard,sizeof(int)*7*best); npc=best;
    memset(board,0,sizeof(board));
    for(int i=0;i<npc;i++) for(int t=0;t<7;t++) board[pcs[i][t]]=i+1;

    /* LNS */
    long iters=0;
    int holelist[NC];
    int nplaced=best;
    int stale=0;
    while(now()-t0<tlimit){
        iters++;
        int w=5+rndint(10), h=5+rndint(10);
        int x0,y0;
        if(rnd()%2){
            int nh=0;
            for(int i=0;i<NC;i++) if(!board[i]) holelist[nh++]=i;
            if(nh==0) break;
            int c=holelist[rndint(nh)];
            x0=c%N - w/2; y0=c/N - h/2;
        } else { x0=rndint(N-w+1); y0=rndint(N-h+1); }
        if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w>N)x0=N-w; if(y0+h>N)y0=N-h;
        rectx0=x0; recty0=y0; rectw=w; recth=h;
        int rem[64]; int nrem=0;
        static int touched[MAXP]; static int tlist[NC]; int nt=0;
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){
            int idx=y*N+x;
            if(board[idx]){ int pid=board[idx]-1; if(!touched[pid]){touched[pid]=1;tlist[nt++]=pid;} }
        }
        for(int i=0;i<nt;i++){ int pid=tlist[i]; touched[pid]=0; for(int t=0;t<7;t++) board[pcs[pid][t]]=0; rem[nrem++]=pid; }
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){ int idx=y*N+x; free_[idx]= board[idx]?0:1; }
        curdepth=0; bestdepth=0; nodes=0; aborted=0;
        nodelimit = 300 + 150*(long)(w*h);
        dfs();
        if(bestdepth>=nrem){
            for(int i=0;i<bestdepth;i++){
                Pl *P=&pl[bestpath[i]];
                if(npc>=MAXP){ fprintf(stderr,"overflow\n"); exit(1);}
                for(int t=0;t<7;t++){ int idx=P->y[t]*N+P->x[t]; board[idx]=npc+1; pcs[npc][t]=idx; }
                npc++;
            }
            nplaced += bestdepth - nrem;
            if(nplaced>best){ best=nplaced; save("/work/w/best.txt",best); fprintf(stderr,"LNS %d iters %ld t=%.1f\n",best,iters,now()-t0); }
            if(nplaced>=315){ fprintf(stderr,"PERFECT\n"); save("/work/w/best.txt",best); break; }
        } else {
            for(int i=0;i<nrem;i++){ int pid=rem[i]; for(int t=0;t<7;t++) board[pcs[pid][t]]=pid+1; }
        }
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++) free_[y*N+x]=0;
        if(npc>nplaced+40){
            int m=0; static int newpcs[MAXP][7];
            for(int i=0;i<npc;i++){
                int c0=pcs[i][0];
                if(board[c0]==i+1){ for(int t=0;t<7;t++) newpcs[m][t]=pcs[i][t]; m++; }
            }
            memset(board,0,sizeof(board));
            for(int i=0;i<m;i++) for(int t=0;t<7;t++) board[newpcs[i][t]]=i+1;
            memcpy(pcs,newpcs,sizeof(int)*7*m);
            npc=m;
        }
    }
    fprintf(stderr,"final %d iters %ld npc %d\n",nplaced,iters,npc);
    save("/work/w/best.txt",best);
    return 0;
}
