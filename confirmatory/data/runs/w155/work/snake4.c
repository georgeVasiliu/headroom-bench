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

static int bestS[N], bestSZ=0;
static const char* outfile="best.txt";
static int outpath[N];

static void savebest(void){
    /* reconstruct path order from bestS by walking the induced path */
    int start=-1;
    for(int v=0;v<N;v++) if(bestS[v]){
        int d=0; for(int t=0;t<6;t++) if(bestS[adj[v][t]]) d++;
        if(d<=1){start=v;break;}
    }
    if(start<0) return;
    int prev=-1,cur=start,n=0;
    while(cur>=0){
        outpath[n++]=cur;
        int nxt=-1;
        for(int t=0;t<6;t++){int w=adj[cur][t]; if(bestS[w]&&w!=prev){nxt=w;break;}}
        prev=cur;cur=nxt;
        if(n==bestSZ) break;
    }
    if(n!=bestSZ) return;
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<n;i++){int x,y,z;dec(outpath[i],&x,&y,&z);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    long long iters=argc>2?atoll(argv[2]):10000000LL;
    double lam=argc>3?atof(argv[3]):2.0;
    int tt0=argc>4?atoi(argv[4]):8;
    if(argc>5)outfile=argv[5];
    rs=88172645463325252ULL^(unsigned long long)seed*2654435761ULL+12345;
    build();
    /* init: empty S, then greedily random */
    for(int v=0;v<N;v++){inS[v]=0;dS[v]=0;}
    E=0;SZ=0;
    long long bestobj=-1000000;
    int tabu[N]; for(int v=0;v<N;v++)tabu[v]=0;
    int kterm;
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
            int allowed = (tabu[v]<step);
            if(!allowed) continue;
            if(delta>bestdelta||(delta==bestdelta&&rndi(4)==0)){bestdelta=delta;bestv=v;}
        }
        if(bestv<0) bestv=rndi(N);
        /* apply flip */
        int v=bestv;
        if(!inS[v]){
            for(int t=0;t<6;t++){int u=adj[v][t]; dS[u]++; if(inS[u])E++;}
            inS[v]=1;SZ++;
        } else {
            for(int t=0;t<6;t++){int u=adj[v][t]; dS[u]--; if(inS[u])E--;}
            inS[v]=0;SZ--;
        }
        tabu[v]=step+tt0+rndi(tt0);
        /* feasibility check */
        int degpen=0;
        for(int w=0;w<N;w++) if(inS[w]&&dS[w]>2) degpen=1;
        if(!degpen && (long long)SZ-E==1 && SZ>bestSZ){
            bestSZ=SZ; memcpy(bestS,inS,sizeof(inS)); savebest();
        }
        if(step%1000==0){ /* occasional random kick when stuck */
        }
    }
    fprintf(stderr,"best %d\n",bestSZ);
    return 0;
}
