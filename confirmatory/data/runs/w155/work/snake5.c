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
static void build(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int i=idx(x,y,z),k=0;
        adj[i][k++]=idx((x+1)%NX,y,z); adj[i][k++]=idx((x+NX-1)%NX,y,z);
        adj[i][k++]=idx(x,(y+1)%NY,z); adj[i][k++]=idx(x,(y+NY-1)%NY,z);
        adj[i][k++]=idx(x,y,(z+1)%NZ); adj[i][k++]=idx(x,y,(z+NZ-1)%NZ);
    }
}
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}

static int inS[N], dS[N];
static long long E;
static int SZ;
static int cnt0,cnt1;   /* vertices in S with degree 0 / 1 */

static int bestSZ=0;
static const char* outfile="best.txt";

static int stamp[N], stampv=0, q[N];

static void savebest(void){
    int start=-1;
    for(int v=0;v<N;v++) if(inS[v]&&dS[v]==1){start=v;break;}
    if(start<0) return;
    /* BFS along path */
    int n=0,cur=start,prev=-1;
    while(cur>=0){
        q[n++]=cur;
        int nxt=-1;
        for(int t=0;t<6;t++){int w=adj[cur][t]; if(inS[w]&&w!=prev){nxt=w;break;}}
        prev=cur;cur=nxt;
        if(n>=SZ) break;
    }
    if(n!=SZ) return;
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<n;i++){int x,y,z;dec(q[i],&x,&y,&z);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}
static int check_feasible(void){
    if(SZ<2) return 0;
    if(cnt0!=0||cnt1!=2) return 0;
    for(int v=0;v<N;v++) if(inS[v]&&dS[v]>2) return 0;
    int start=-1;
    for(int v=0;v<N;v++) if(inS[v]){start=v;break;}
    if(start<0) return 0;
    stampv++;
    int qs[N],sp=0,seen=0;
    qs[sp++]=start; stamp[start]=stampv;
    while(sp){
        int v=qs[--sp]; seen++;
        for(int t=0;t<6;t++){int w=adj[v][t]; if(inS[w]&&stamp[w]!=stampv){stamp[w]=stampv;qs[sp++]=w;}}
    }
    return seen==SZ;
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    long long iters=argc>2?atoll(argv[2]):10000000LL;
    double lam=argc>3?atof(argv[3]):2.0;
    int tt0=argc>4?atoi(argv[4]):8;
    if(argc>5)outfile=argv[5];
    int initmode=argc>6?atoi(argv[6]):0;
    rs=88172645463325252ULL^(unsigned long long)seed*2654435761ULL+12345;
    build();
    for(int v=0;v<N;v++){inS[v]=0;dS[v]=0;stamp[v]=0;}
    E=0;SZ=0;cnt0=0;cnt1=0;
    if(initmode==1){
        /* random initial set: every vertex with prob 0.45 */
        for(int v=0;v<N;v++) if(rndi(100)<45){
            inS[v]=1;SZ++;
            for(int t=0;t<6;t++){int u=adj[v][t]; dS[u]++; if(inS[u])E++;}
        }
        for(int v=0;v<N;v++) if(inS[v]){ if(dS[v]==0)cnt0++; else if(dS[v]==1)cnt1++; }
    }
    int tabu[N]; for(int v=0;v<N;v++)tabu[v]=0;
    long long bestobj=-1000000000;
    for(long long step=1;step<=iters;step++){
        long long kval=(long long)SZ-E;
        int bestdelta=-1000000,bestv=-1;
        for(int v=0;v<N;v++){
            int d=dS[v],base,Dk,cnt=0;
            if(!inS[v]){
                for(int t=0;t<6;t++){int u=adj[v][t]; if(inS[u]&&dS[u]>=2)cnt++;}
                base=1-(int)lround(lam*((d>2?d-2:0)+cnt));
                Dk=1-d;
            } else {
                for(int t=0;t<6;t++){int u=adj[v][t]; if(inS[u]&&dS[u]>=3)cnt++;}
                base=-1+(int)lround(lam*((d>2?d-2:0)+cnt));
                Dk=d-1;
            }
            long long nk=kval+Dk;
            long long p1=labs(kval-1),p2=labs(nk-1);
            int delta=base-(int)lround(lam*(double)(p2-p1));
            if(tabu[v]>=step) continue;
            if(delta>bestdelta||(delta==bestdelta&&rndi(4)==0)){bestdelta=delta;bestv=v;}
        }
        if(bestv<0) bestv=rndi(N);
        int v=bestv;
        /* update cnt0/cnt1 for v and neighbours */
        for(int t=-1;t<6;t++){
            int w = (t<0)?v:adj[v][t];
            if(inS[w]){ if(dS[w]==0)cnt0--; else if(dS[w]==1)cnt1--; }
        }
        if(!inS[v]){
            for(int t=0;t<6;t++){int u=adj[v][t]; dS[u]++; if(inS[u])E++;}
            inS[v]=1;SZ++;
        } else {
            for(int t=0;t<6;t++){int u=adj[v][t]; dS[u]--; if(inS[u])E--;}
            inS[v]=0;SZ--;
        }
        for(int t=-1;t<6;t++){
            int w = (t<0)?v:adj[v][t];
            if(inS[w]){ if(dS[w]==0)cnt0++; else if(dS[w]==1)cnt1++; }
        }
        tabu[v]=step+tt0+rndi(tt0+1);
        if(SZ>bestSZ && check_feasible()){
            bestSZ=SZ; savebest();
        }
        (void)bestobj;
    }
    fprintf(stderr,"best %d\n",bestSZ);
    return 0;
}
