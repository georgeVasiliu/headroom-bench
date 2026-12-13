#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define D0 7
#define D1 8
#define D2 9
#define NV (D0*D1*D2)
#define CAP 2048

int nbr[NV][6];
int inS[NV], cnt[NV];
int buf[CAP], lo, hi;
int bmark[NV];
unsigned rs = 2463534242u;

int bestLen=0, bestPath[NV];
int curLen=0, curPath[NV];
static double t0;
static long iters=0;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static inline int idx(int x,int y,int z){ return (x*D1+y)*D2+z; }
static double now(void){ return (double)clock()/(double)CLOCKS_PER_SEC; }

void build(void){
    int x,y,z,k;
    for(x=0;x<D0;x++)for(y=0;y<D1;y++)for(z=0;z<D2;z++){
        int v=idx(x,y,z); k=0;
        nbr[v][k++]=idx((x+1)%D0,y,z);
        nbr[v][k++]=idx((x+D0-1)%D0,y,z);
        nbr[v][k++]=idx(x,(y+1)%D1,z);
        nbr[v][k++]=idx(x,(y+D1-1)%D1,z);
        nbr[v][k++]=idx(x,y,(z+1)%D2);
        nbr[v][k++]=idx(x,y,(z+D2-1)%D2);
    }
}
void saveBest(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<bestLen;i++){
        int v=bestPath[i];
        int z=v%D2, t=v/D2, y=t%D1, x=t/D1;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}
static inline void addV(int v){ inS[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void remV(int v){ inS[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }
static inline int onward(int v){
    int c=0;
    for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!inS[w] && cnt[w]==0) c++; }
    return c;
}
void loadPath(int *p,int n){
    memset(inS,0,NV*sizeof(int)); memset(cnt,0,NV*sizeof(int));
    lo=CAP/2; hi=lo+n-1;
    for(int i=0;i<n;i++){ int v=p[i]; buf[lo+i]=v; addV(v); }
}
int grow(int randpct){
    while(1){
        int eA=buf[lo], eB=buf[hi];
        int cand[2][6], nc[2]={0,0};
        for(int side=0; side<2; side++){
            int e = side? eB: eA;
            for(int k=0;k<6;k++){
                int v=nbr[e][k];
                if(!inS[v] && cnt[v]==1) cand[side][nc[side]++]=v;
            }
        }
        if(nc[0]==0&&nc[1]==0) break;
        int side;
        if(nc[0]==0) side=1; else if(nc[1]==0) side=0;
        else side = (nc[0]<nc[1]) ? 0 : (nc[1]<nc[0]? 1 : (int)(rnd()&1));
        int n=nc[side]; int *cd=cand[side];
        int pick;
        if((int)(rnd()%100) < randpct) pick = (int)(rnd()%n);
        else {
            int bo=99, nb=0, bidx[6];
            for(int i=0;i<n;i++){ int o=onward(cd[i]); if(o<bo){bo=o;nb=0;bidx[nb++]=i;} else if(o==bo) bidx[nb++]=i; }
            pick = bidx[rnd()%nb];
        }
        int v=cd[pick];
        addV(v);
        if(side==0) buf[--lo]=v; else buf[++hi]=v;
    }
    return hi-lo+1;
}

/* ---- reroute: remove middle of size M, reconnect a=P[i] to b=P[j] ---- */
int conn[512], connlen, found;
void dfsConn(int e,int b,int M,long *budget){
    for(int k=0;k<6;k++){
        if(*budget<=0) return;
        int v=nbr[e][k];
        if(inS[v] || cnt[v]!=1) continue;
        if(bmark[v]){
            if(connlen+1>M && cnt[b]<=1){
                (*budget)--; addV(v); conn[connlen++]=v; found=1; return;
            }
            continue;
        }
        (*budget)--;
        addV(v); conn[connlen++]=v;
        dfsConn(v,b,M,budget);
        if(found) return;
        connlen--; remV(v);
    }
}

/* returns new length (path left in buf/lo/hi) or -1 on failure (state restored) */
int reroute(int M,long budget){
    int n=hi-lo+1;
    if(n<M+2) return -1;
    int i=(int)(rnd()%(unsigned)(n-M-1));
    int j=i+M+1;
    for(int t=i+1;t<j;t++) remV(buf[lo+t]);
    int a=buf[lo+i], b=buf[lo+j];
    for(int k=0;k<6;k++) bmark[nbr[b][k]]=1;
    connlen=0; found=0;
    dfsConn(a,b,M,&budget);
    for(int k=0;k<6;k++) bmark[nbr[b][k]]=0;
    if(!found){
        for(int t=i+1;t<j;t++) addV(buf[lo+t]);
        return -1;
    }
    static int np[NV]; int m=0;
    for(int t=0;t<=i;t++) np[m++]=buf[lo+t];
    for(int t=0;t<connlen;t++) np[m++]=conn[t];
    for(int t=j;t<n;t++) np[m++]=buf[lo+t];
    loadPath(np,m);
    return m;
}


int verifyState(int *p,int n,const char*tag){
    static int ti[NV], tc[NV];
    memset(ti,0,sizeof ti); memset(tc,0,sizeof tc);
    for(int i=0;i<n;i++){
        if(p[i]<0||p[i]>=NV){ fprintf(stderr,"BAD %s idx %d\n",tag,p[i]); return 0; }
        if(ti[p[i]]){ fprintf(stderr,"BAD %s dup %d at %d (n=%d)\n",tag,p[i],i,n); return 0; }
        ti[p[i]]=1;
    }
    for(int v=0;v<NV;v++) if(ti[v]) for(int k=0;k<6;k++) tc[nbr[v][k]]++;
    for(int v=0;v<NV;v++) if(ti[v]!=inS[v]||tc[v]!=cnt[v]){ fprintf(stderr,"BAD %s state v=%d inS %d/%d cnt %d/%d\n",tag,v,inS[v],ti[v],cnt[v],tc[v]); return 0; }
    return 1;
}

int main(int argc,char**argv){
    double tlim = argc>1 ? atof(argv[1]) : 10.0;
    int randpct = argc>2 ? atoi(argv[2]) : 20;
    if(argc>3) rs = (unsigned)atoi(argv[3]);
    long budget0 = argc>4 ? atol(argv[4]) : 3000;
    build();
    t0=now();
    /* initial greedy restarts */
    while(now()-t0 < tlim*0.10){
        loadPath((int[]){ (int)(rnd()%NV) },1);
        int L=grow(randpct); iters++;
        if(L>curLen){ curLen=L; memcpy(curPath,buf+lo,L*sizeof(int)); }
        if(L>bestLen){ bestLen=L; memcpy(bestPath,buf+lo,L*sizeof(int)); }
    }
    long budget=budget0;
    while(now()-t0 < tlim){
        int m=(int)(rnd()%100);
        int L=-1;
        if(m<85){
            int M = 1 + (int)(rnd()%(unsigned)((rnd()%100<70)?12:40));
            int nn0=hi-lo+1; L=reroute(M,budget); if(!verifyState(buf+lo,hi-lo+1,"in-reroute")){fprintf(stderr,"R M=%d L=%d n0=%d n=%d\n",M,L,nn0,hi-lo+1);exit(1);}
        }
        if(L<0){
            /* truncate & regrow */
            int n=curLen;
            int i,j;
            if(m<50){ int keep=n-1-(int)(rnd()%12); if(keep<1)keep=1; i=0;j=keep-1; }
            else if(m<80){ int keep=n-1-(int)(rnd()%12); if(keep<1)keep=1; i=n-keep;j=n-1; }
            else { i=(int)(rnd()%(unsigned)n); j=i+(int)(rnd()%(unsigned)(n-i)); if(j-i+1>n-1) j=n-1; }
            loadPath(curPath+i, j-i+1);
            L=grow(randpct);
        }
        iters++;
        if(L>bestLen){ bestLen=L; memcpy(bestPath,buf+lo,L*sizeof(int));
            fprintf(stderr,"t=%.2f best=%d\n",now()-t0,bestLen); }
        if(L>=curLen){ curLen=L; memcpy(curPath,buf+lo,L*sizeof(int)); }
        else if(L>=curLen-3 && (rnd()%100)<10){ curLen=L; memcpy(curPath,buf+lo,L*sizeof(int)); }
        else { loadPath(curPath,curLen); }
        if(!verifyState(buf+lo,hi-lo+1,"after-accept")){ fprintf(stderr,"L=%d curLen=%d it=%ld\n",L,curLen,iters); exit(1);}
        if((iters&1023)==0 && now()-t0>tlim*0.5){ /* occasionally jump to best */
            if((rnd()%100)<30){ loadPath(bestPath,bestLen); curLen=bestLen; }
        }
    }
    fprintf(stderr,"final best=%d iters=%ld\n",bestLen,iters);
    saveBest("solution.txt");
    printf("SCORE %d\n",bestLen);
    return 0;
}
