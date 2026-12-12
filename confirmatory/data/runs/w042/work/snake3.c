#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nb[NV][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline unsigned rndn(unsigned n){ return (unsigned)(rnd()%(unsigned long long)n); }
static inline double rnd01(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

#define BUFSZ (2*NV)
static int buf[BUFSZ];
static int head,tail;
static unsigned char vis[NV];
static int pos[NV]; /* position of vertex in buf, -1 if not in path */

static int bestPath[NV];
static int bestLen=0;

static void saveBest(void){
    int len=tail-head+1;
    for(int i=0;i<len;i++) bestPath[i]=buf[head+i];
    bestLen=len;
    FILE*f=fopen("best_tmp.txt","w");
    for(int i=0;i<len;i++){ int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NY*NZ); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}

/* check whether u can be added adjacent to cur (u not in path) */
static inline int can_extend(int cur,int u){
    if(vis[u]) return 0;
    for(int j=0;j<6;j++){ int w=nb[u][j]; if(w!=cur && vis[w]) return 0; }
    return 1;
}

int main(int argc,char**argv){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z);
        nb[v][0]=vid((x+1)%NX,y,z);
        nb[v][1]=vid((x+NX-1)%NX,y,z);
        nb[v][2]=vid(x,(y+1)%NY,z);
        nb[v][3]=vid(x,(y+NY-1)%NY,z);
        nb[v][4]=vid(x,y,(z+1)%NZ);
        nb[v][5]=vid(x,y,(z+NZ-1)%NZ);
    }
    unsigned long long seed = (argc>1)? strtoull(argv[1],0,10) : 1;
    rs = seed*2654435761ULL+12345;
    long long iters = (argc>2)? atoll(argv[2]) : 1000000;
    double T0 = (argc>3)? atof(argv[3]) : 1.0;
    double ptrim = (argc>4)? atof(argv[4]) : 0.001;
    if(argc>5 && argv[5][0]) { /* resume from file */ }

    memset(pos,-1,sizeof(pos));
    memset(vis,0,NV);
    head=NV; tail=NV;
    int s=rndn(NV);
    buf[head]=s; vis[s]=1; pos[s]=0;

    long long acc=0;
    for(long long it=0; it<iters; it++){
        int len=tail-head+1;
        if(len>bestLen) saveBest();
        double T = T0;
        int side = rndn(2);
        int endv = side? buf[tail] : buf[head];
        if(rnd01()<ptrim){
            /* trim */
            if(len>1){
                /* remove endpoint */
                if(side){ pos[buf[tail]]=-1; vis[buf[tail]]=0; tail--; }
                else { pos[buf[head]]=-1; vis[buf[head]]=0; head++; }
            }
            continue;
        }
        int u = nb[endv][rndn(6)];
        if(!vis[u]){
            if(can_extend(endv,u)){
                if(side){ buf[++tail]=u; } else { buf[--head]=u; }
                vis[u]=1; pos[u]= (side? tail-head : 0);
                /* fix pos indices for other side */
                if(!side){ for(int i=head;i<=tail;i++) pos[buf[i]]=i-head; }
                else pos[u]=tail-head;
                continue;
            } else continue;
        }
        /* u in path: backbite */
        int j=pos[u]; /* 0-based index */
        if(side){
            /* tail backbite: reverse buf[head+j+1 .. tail] */
            if(j>=len-2) continue; /* identity or endpoint-adjacent */
            int a=head+j+1,b=tail;
            while(a<b){ int t=buf[a];buf[a]=buf[b];buf[b]=t; a++;b--; }
            for(int i=head+j+1;i<=tail;i++) pos[buf[i]]=i-head;
        } else {
            if(j<=1) continue;
            int a=head,b=head+j;
            while(a<b){ int t=buf[a];buf[a]=buf[b];buf[b]=t; a++;b--; }
            for(int i=head;i<=head+j;i++) pos[buf[i]]=i-head;
        }
        acc++;
    }
    int len=tail-head+1;
    if(len>bestLen) saveBest();
    printf("seed=%llu best=%d\n",seed,bestLen);
    return 0;
}
