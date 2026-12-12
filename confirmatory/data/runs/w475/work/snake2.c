#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int adj[N][6];
static int cnt[N], inS[N];
static int buf[4096];
static int h, t;
static int best[600], bestlen = 0;
static int curlen = 0;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int myr(int n){ return (int)(rnd()%(uint64_t)n); }
static inline double urand(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int opv[8192]; static signed char opk[8192]; static int opn;

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static inline void addF(int v){ buf[--h]=v; inS[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
static inline void addB(int v){ buf[t++]=v; inS[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
static inline void remF(void){ int v=buf[h++]; inS[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }
static inline void remB(void){ int v=buf[--t]; inS[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }

static int mode_score = 0;
static double temp = 0.0;

static inline int score(int u){
    int s=0;
    for(int k=0;k<6;k++){ int w=adj[u][k]; if(!inS[w] && cnt[w]==0) s++; }
    return s;
}

/* direction from a to b: which coordinate changes */
static inline int dir_of(int a,int b){
    int xa=a/(NZ*NY), ya=(a/NZ)%NY, za=a%NZ;
    int xb=b/(NZ*NY), yb=(b/NZ)%NY, zb=b%NZ;
    if(xa!=xb) return 0;
    if(ya!=yb) return 1;
    return 2;
}

static void grow(void){
    for(;;){
        int c1[6], n1=0, c2[6], n2=0;
        int e;
        e=buf[h];
        for(int k=0;k<6;k++){ int u=adj[e][k]; if(!inS[u] && cnt[u]==1) c1[n1++]=u; }
        e=buf[t-1];
        for(int k=0;k<6;k++){ int u=adj[e][k]; if(!inS[u] && cnt[u]==1) c2[n2++]=u; }
        if(n1==0 && n2==0) return;
        int front;
        if(n1==0) front=0; else if(n2==0) front=1; else front=myr(2);
        int *c; int n; int lastdir=-1;
        if(front){ c=c1; n=n1; if(t-h>=2) lastdir=dir_of(buf[h+1],buf[h]); }
        else { c=c2; n=n2; if(t-h>=2) lastdir=dir_of(buf[t-2],buf[t-1]); }
        int bi=0;
        if(mode_score==0){
            int bs=-1;
            for(int i=0;i<n;i++){ int s=score(c[i]); if(s>bs || (s==bs && myr(2))){ bs=s; bi=i; } }
        } else if(mode_score==1){
            int bs=1000;
            for(int i=0;i<n;i++){ int s=score(c[i]); if(s<bs || (s==bs && myr(2))){ bs=s; bi=i; } }
        } else if(mode_score==2){
            /* prefer continuing in same direction, then max options */
            int bs=-1;
            for(int i=0;i<n;i++){
                int d=(lastdir>=0 && dir_of(front?buf[h]:buf[t-1],c[i])==lastdir)?100:0;
                int s=d*10+score(c[i]);
                if(s>bs || (s==bs && myr(2))){ bs=s; bi=i; }
            }
        } else {
            bi=myr(n);
        }
        int v=c[bi];
        if(front) addF(v); else addB(v);
        opv[opn]=v; opk[opn]= front?0:1; opn++;
    }
}

static void renormalise(void){
    int L=t-h;
    if(h<600 || t>3500){
        memmove(buf+2048, buf+h, L*sizeof(int));
        h=2048; t=2048+L;
    }
}

static int validate(const int *P,int L){
    int pos[N]; for(int i=0;i<N;i++) pos[i]=-1;
    for(int i=0;i<L;i++){ if(pos[P[i]]>=0) return 0; pos[P[i]]=i; }
    for(int i=0;i<L;i++){
        for(int k=0;k<6;k++){ int j=pos[adj[P[i]][k]]; if(j>=0 && abs(j-i)!=1) return 0; }
    }
    for(int i=0;i+1<L;i++){
        int ok=0; for(int k=0;k<6;k++) if(adj[P[i]][k]==P[i+1]) ok=1;
        if(!ok) return 0;
    }
    return 1;
}

static void savebest(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){
        int v=best[i];
        int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit = (argc>1)? atof(argv[1]) : 10.0;
    rs = (argc>2)? (uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345 : 12345;
    if(argc>3) mode_score = atoi(argv[3]);
    if(argc>4) temp = atof(argv[4]);
    const char *outfn = (argc>5)? argv[5] : "/work/solution.txt";
    for(int i=0;i<6;i++) rs = rnd();
    for(int x=0;x<NX;x++) for(int y=0;y<NY;y++) for(int z=0;z<NZ;z++){
        int v=vid(x,y,z), p=0;
        adj[v][p++]=vid((x+1)%NX,y,z);
        adj[v][p++]=vid((x+NX-1)%NX,y,z);
        adj[v][p++]=vid(x,(y+1)%NY,z);
        adj[v][p++]=vid(x,(y+NY-1)%NY,z);
        adj[v][p++]=vid(x,y,(z+1)%NZ);
        adj[v][p++]=vid(x,y,(z+NZ-1)%NZ);
    }
    h=2048; t=2048;
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC,&ts0);
    long iters=0, lastimp=0;
    for(;;){
        if((iters&255)==0){
            clock_gettime(CLOCK_MONOTONIC,&ts1);
            double el=(ts1.tv_sec-ts0.tv_sec)+1e-9*(ts1.tv_nsec-ts0.tv_nsec);
            if(el>tlimit) break;
        }
        iters++;
        if(t==h){
            int v=myr(N);
            opn=0; addF(v); grow();
        } else {
            opn=0;
            int rr=myr(100), r;
            if(rr<65) r=1+myr(6);
            else if(rr<92) r=1+myr(30);
            else if(rr<99) r=1+myr(100);
            else r=1+myr(400);
            for(int i=0;i<r && t-h>1;i++){
                if(myr(2)){ int v=buf[h]; remF(); opv[opn]=v; opk[opn]=2; opn++; }
                else { int v=buf[t-1]; remB(); opv[opn]=v; opk[opn]=3; opn++; }
            }
            grow();
        }
        renormalise();
        int L=t-h;
        int accept;
        if(L>curlen) accept=1;
        else if(L==curlen) accept = (myr(100)<70);
        else {
            if(temp>0.0){
                double pr = exp((L-curlen)/temp);
                accept = (urand()<pr);
            } else accept=0;
        }
        if(accept){
            opn=0; curlen=L;
            if(L>bestlen){
                bestlen=L;
                memcpy(best, buf+h, L*sizeof(int));
                if(!validate(best,L)){ fprintf(stderr,"INVALID STATE at iter %ld L=%d\n",iters,L); exit(1); }
                savebest(outfn);
                lastimp=iters;
            }
        } else {
            while(opn>0){
                opn--;
                switch(opk[opn]){
                    case 0: remF(); break;
                    case 1: remB(); break;
                    case 2: addF(opv[opn]); break;
                    case 3: addB(opv[opn]); break;
                }
            }
        }
        if(iters-lastimp > 400000){
            while(t>h) remB();
            curlen=0; opn=0; lastimp=iters;
        }
    }
    fprintf(stderr,"mode=%d temp=%.2f iters=%ld best=%d\n",mode_score,temp,iters,bestlen);
    return 0;
}
