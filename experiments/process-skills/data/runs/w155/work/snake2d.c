#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NX 7
#define NY 8
#define N (NX*NY)
static int adj[N][4];
static int idx(int x,int y){return x*NY+y;}
static void dec(int i,int*x,int*y){*y=i%NY;*x=i/NY;}
static void build(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){
        int i=idx(x,y),k=0;
        adj[i][k++]=idx((x+1)%NX,y); adj[i][k++]=idx((x+NX-1)%NX,y);
        adj[i][k++]=idx(x,(y+1)%NY); adj[i][k++]=idx(x,(y+NY-1)%NY);
    }
}
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static int inS[N],dS[N];
static long long E; static int SZ,cnt0,cnt1,bestSZ=0;
static const char* outfile="pool.txt";
static int stamp[N],stampv=0;
static int pathbuf[N];
static int build_path(void){
    int start=-1;
    for(int v=0;v<N;v++) if(inS[v]&&dS[v]==1){start=v;break;}
    if(start<0) return 0;
    int n=0,cur=start,prev=-1;
    while(cur>=0){
        pathbuf[n++]=cur;
        int nxt=-1;
        for(int t=0;t<4;t++){int w=adj[cur][t]; if(inS[w]&&w!=prev){nxt=w;break;}}
        prev=cur;cur=nxt;
        if(n>=SZ) break;
    }
    return n==SZ?n:0;
}
static int check_feasible(void){
    if(SZ<2) return 0;
    if(cnt0!=0||cnt1!=2) return 0;
    for(int v=0;v<N;v++) if(inS[v]&&dS[v]>2) return 0;
    int start=-1;
    for(int v=0;v<N;v++) if(inS[v]){start=v;break;}
    stampv++; int qs[N],sp=0,seen=0;
    qs[sp++]=start; stamp[start]=stampv;
    while(sp){int v=qs[--sp];seen++;for(int t=0;t<4;t++){int w=adj[v][t];if(inS[w]&&stamp[w]!=stampv){stamp[w]=stampv;qs[sp++]=w;}}}
    return seen==SZ;
}
int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    long long iters=argc>2?atoll(argv[2]):2000000LL;
    int lam4=argc>3?(int)lround(atof(argv[3])*4):8;
    int tt0=argc>4?atoi(argv[4]):6;
    if(argc>5)outfile=argv[5];
    int restart=argc>6?atoi(argv[6]):100000;
    rs=88172645463325252ULL^(unsigned long long)seed*2654435761ULL+12345;
    build();
    int tabu[N]; for(int v=0;v<N;v++){inS[v]=0;dS[v]=0;stamp[v]=0;tabu[v]=0;}
    E=0;SZ=0;cnt0=0;cnt1=0;
    for(long long step=1;step<=iters;step++){
        long long kval=(long long)SZ-E;
        int bestdelta=-1000000,bestv=-1;
        for(int v=0;v<N;v++){
            int d=dS[v],base,Dk,cnt=0;
            if(!inS[v]){
                for(int t=0;t<4;t++){int u=adj[v][t]; if(inS[u]&&dS[u]>=2)cnt++;}
                base=1-((lam4*((d>2?d-2:0)+cnt))>>2); Dk=1-d;
            } else {
                for(int t=0;t<4;t++){int u=adj[v][t]; if(inS[u]&&dS[u]>=3)cnt++;}
                base=-1+((lam4*((d>2?d-2:0)+cnt))>>2); Dk=d-1;
            }
            long long nk=kval+Dk;
            int p1=(int)labs(kval-1),p2=(int)labs(nk-1);
            int delta=base-((lam4*(p2-p1))>>2);
            if(tabu[v]>=step) continue;
            if(delta>bestdelta||(delta==bestdelta&&rndi(4)==0)){bestdelta=delta;bestv=v;}
        }
        if(bestv<0)bestv=rndi(N);
        int v=bestv;
        for(int t=-1;t<4;t++){int w=(t<0)?v:adj[v][t]; if(inS[w]){if(dS[w]==0)cnt0--;else if(dS[w]==1)cnt1--;}}
        if(!inS[v]){for(int t=0;t<4;t++){int u=adj[v][t];dS[u]++;if(inS[u])E++;}inS[v]=1;SZ++;}
        else{for(int t=0;t<4;t++){int u=adj[v][t];dS[u]--;if(inS[u])E--;}inS[v]=0;SZ--;}
        for(int t=-1;t<4;t++){int w=(t<0)?v:adj[v][t]; if(inS[w]){if(dS[w]==0)cnt0++;else if(dS[w]==1)cnt1++;}}
        tabu[v]=step+tt0+rndi(tt0+1);
        if(SZ>=22 && SZ>=bestSZ-1 && check_feasible()){
            int n=build_path();
            if(n==SZ){
                if(SZ>bestSZ)bestSZ=SZ;
                FILE*f=fopen(outfile,"a");
                fprintf(f,"%d\n",n);
                for(int i=0;i<n;i++){int x,y;dec(pathbuf[i],&x,&y);fprintf(f,"%d %d\n",x,y);}
                fclose(f);
            }
        }
        if(restart>0&&step%restart==0){
            for(int v2=0;v2<N;v2++){inS[v2]=0;dS[v2]=0;tabu[v2]=0;}
            E=0;SZ=0;cnt0=0;cnt1=0;
        }
    }
    fprintf(stderr,"best %d\n",bestSZ);
    return 0;
}
