#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];

static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static void dec(int i,int*x,int*y,int*z){*z=i%NZ;i/=NZ;*y=i%NY;*x=i/NY;}

#define BUFSZ 1024
#define MASK (BUFSZ-1)
static int buf[BUFSZ];
static int head, plen;
static int pos[N];   /* absolute buffer slot of vertex in path, or -1 */

static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}

#define V(i) buf[((head)+(i))&MASK]
#define REL(v) (((pos[v])-(head))&MASK)

static int bestbuf[BUFSZ];
static int bestlen=0;
static const char* outfile="best.txt";

static void savebest(void){
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<bestlen;i++){
        int x,y,z; dec(bestbuf[i],&x,&y,&z);
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

static void build(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int i=idx(x,y,z),k=0;
        adj[i][k++]=idx((x+1)%NX,y,z);
        adj[i][k++]=idx((x+NX-1)%NX,y,z);
        adj[i][k++]=idx(x,(y+1)%NY,z);
        adj[i][k++]=idx(x,(y+NY-1)%NY,z);
        adj[i][k++]=idx(x,y,(z+1)%NZ);
        adj[i][k++]=idx(x,y,(z+NZ-1)%NZ);
    }
}

static void init_path(void){
    for(int i=0;i<N;i++)pos[i]=-1;
    head=256; plen=0;
    int s=rndi(N);
    buf[head]=s; pos[s]=head; plen=1;
}

static int try_extend(void){
    int front = rndi(2);
    int e = front?V(0):V(plen-1);
    int cand[6],nc=0;
    for(int k=0;k<6;k++){
        int u=adj[e][k];
        if(pos[u]>=0) continue;
        int ok=1;
        for(int t=0;t<6;t++){
            int w=adj[u][t];
            if(w!=e && pos[w]>=0){ok=0;break;}
        }
        if(ok) cand[nc++]=u;
    }
    if(nc==0) return 0;
    int u=cand[rndi(nc)];
    if(front){
        head=(head-1)&MASK; buf[head]=u; pos[u]=head; plen++;
    } else {
        int s=(head+plen)&MASK; buf[s]=u; pos[u]=s; plen++;
    }
    return 1;
}

static void greedy_fill(void){ while(try_extend()); }

/* move record for undo */
static int mu, mj, mnrem, moldplen, mtype;
static int mrem[BUFSZ];

static void do_front(void){
    mtype=0; mu=-1; mnrem=0; moldplen=plen;
    int e=V(0);
    int u=adj[e][rndi(6)];
    if(pos[u]>=0) return;
    mu=u;
    int j=-1;
    for(int t=0;t<6;t++){
        int w=adj[u][t];
        if(pos[w]>=0){int r=REL(w); if(r>j)j=r;}
    }
    mj=j;
    if(j<0){
        head=(head-1)&MASK; buf[head]=u; pos[u]=head; plen++;
    } else {
        mnrem=j;
        for(int i=0;i<j;i++){int w=buf[(head+i)&MASK]; mrem[i]=w; pos[w]=-1;}
        int s=(head+j-1)&MASK;
        buf[s]=u; pos[u]=s; head=s; plen=plen-j+1;
    }
}

static void undo_front(void){
    if(mu<0) return;
    int u=mu;
    if(mj<0){ pos[u]=-1; head=(head+1)&MASK; plen--; return; }
    int j=mj;
    int nh=(head-(j-1))&MASK;
    for(int i=0;i<j;i++){int s=(nh+i)&MASK; buf[s]=mrem[i]; pos[mrem[i]]=s;}
    pos[u]=-1; head=nh; plen=moldplen;
}

static void do_back(void){
    mtype=1; mu=-1; mnrem=0; moldplen=plen;
    int e=V(plen-1);
    int u=adj[e][rndi(6)];
    if(pos[u]>=0) return;
    mu=u;
    int j=plen;
    for(int t=0;t<6;t++){
        int w=adj[u][t];
        if(pos[w]>=0){int r=REL(w); if(r<j)j=r;}
    }
    mj=j;
    if(j>=plen){
        int s=(head+plen)&MASK; buf[s]=u; pos[u]=s; plen++;
    } else {
        int nrem=plen-j-1;
        mnrem=nrem;
        for(int i=0;i<nrem;i++){int w=buf[(head+j+1+i)&MASK]; mrem[i]=w; pos[w]=-1;}
        int s=(head+j+1)&MASK;
        buf[s]=u; pos[u]=s; plen=j+2;
    }
}

static void undo_back(void){
    if(mu<0) return;
    int u=mu;
    if(mj>=moldplen){ pos[u]=-1; plen--; return; }
    int j=mj, nrem=mnrem;
    for(int i=0;i<nrem;i++){int s=(head+j+1+i)&MASK; buf[s]=mrem[i]; pos[mrem[i]]=s;}
    pos[u]=-1; plen=moldplen;
}

int main(int argc,char**argv){
    rs=88172645463325252ULL ^ (unsigned long long)(argc>1?atoll(argv[1]):12345);
    double T0 = argc>2?atof(argv[2]):3.0;
    double T1 = argc>3?atof(argv[3]):0.35;
    long long iters = argc>4?atoll(argv[4]):20000000LL;
    if(argc>5) outfile=argv[5];
    build();
    init_path();
    greedy_fill();
    bestlen=plen; for(int i=0;i<plen;i++) bestbuf[i]=V(i);
    savebest();
    double logT0=log(T0),logT1=log(T1);
    for(long long it=0; it<iters; it++){
        double frac=(double)it/(double)iters;
        double T=exp(logT0+(logT1-logT0)*frac);
        int oldlen=plen;
        int t=rndi(2);
        if(t==0) do_front(); else do_back();
        int newlen=plen;
        if(newlen>oldlen || (newlen<oldlen && rndd()<exp((double)(newlen-oldlen)/T))){
            if(newlen>bestlen){
                bestlen=newlen;
                for(int i=0;i<plen;i++) bestbuf[i]=V(i);
                savebest();
            }
        } else {
            if(t==0) undo_front(); else undo_back();
        }
    }
    fprintf(stderr,"best %d\n",bestlen);
    return 0;
}
