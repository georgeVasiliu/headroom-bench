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
static int SZ, cnt0, cnt1;
static int bestSZ=0;
static const char* outfile="best.txt";
static int stamp[N], stampv=0, q[N];

static void savebest(void){
    int start=-1;
    for(int v=0;v<N;v++) if(inS[v]&&dS[v]==1){start=v;break;}
    if(start<0) return;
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
static void clearS(void){
    for(int v=0;v<N;v++){inS[v]=0;dS[v]=0;}
    E=0;SZ=0;cnt0=0;cnt1=0;
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    long long iters=argc>2?atoll(argv[2]):10000000LL;
    int lam4=argc>3?(int)lround(atof(argv[3])*4):8;
    int tt0=argc>4?atoi(argv[4]):8;
    if(argc>5)outfile=argv[5];
    int restart=argc>6?atoi(argv[6]):150000;
    const char* loadf=(argc>8)?argv[8]:"";
    int kickp=argc>9?atoi(argv[9]):0;
    int kicksz=argc>10?atoi(argv[10]):4;
    int adaptive=argc>7?atoi(argv[7]):0;
    rs=88172645463325252ULL^(unsigned long long)seed*2654435761ULL+12345;
    build();
    clearS();

    clearS();
    if(loadf[0]){
        FILE*ff=fopen(loadf,"r");
        if(ff){
            int x,y,z;
            while(fscanf(ff,"%d %d %d",&x,&y,&z)==3){
                int v=idx(x,y,z);
                if(!inS[v]){inS[v]=1;SZ++;for(int t=0;t<6;t++){int u=adj[v][t];dS[u]++;if(inS[u])E++;}}
            }
            fclose(ff);
            for(int v=0;v<N;v++) if(inS[v]){ if(dS[v]==0)cnt0++; else if(dS[v]==1)cnt1++; }
            if(check_feasible()){bestSZ=SZ;savebest();}
            else fprintf(stderr,"loaded infeasible SZ=%d\n",SZ);
        }
    }
    int tabu[N]; for(int v=0;v<N;v++)tabu[v]=0;
    long long sincebest=0;
    for(long long step=1;step<=iters;step++){
        long long kval=(long long)SZ-E;
        int bestdelta=-1000000,bestv=-1;
        for(int v=0;v<N;v++){
            int d=dS[v],base,Dk,cnt=0;
            if(!inS[v]){
                for(int t=0;t<6;t++){int u=adj[v][t]; if(inS[u]&&dS[u]>=2)cnt++;}
                base=1-((lam4*((d>2?d-2:0)+cnt))>>2);
                Dk=1-d;
            } else {
                for(int t=0;t<6;t++){int u=adj[v][t]; if(inS[u]&&dS[u]>=3)cnt++;}
                base=-1+((lam4*((d>2?d-2:0)+cnt))>>2);
                Dk=d-1;
            }
            long long nk=kval+Dk;
            int p1=(int)(labs(kval-1)),p2=(int)(labs(nk-1));
            int delta=base-((lam4*(p2-p1))>>2);
            if(tabu[v]>=step) continue;
            if(delta>bestdelta||(delta==bestdelta&&rndi(4)==0)){bestdelta=delta;bestv=v;}
        }
        if(bestv<0) bestv=rndi(N);
        int v=bestv;
        for(int t=-1;t<6;t++){
            int w=(t<0)?v:adj[v][t];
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
            int w=(t<0)?v:adj[v][t];
            if(inS[w]){ if(dS[w]==0)cnt0++; else if(dS[w]==1)cnt1++; }
        }
        tabu[v]=step+tt0+rndi(tt0+1);
        if(SZ>bestSZ && check_feasible()){ bestSZ=SZ; savebest(); sincebest=0; }
        else sincebest++;
        if(adaptive && (step%100)==0){
            int infeas=(cnt0>0||cnt1!=2||(long long)SZ-E!=1);
            if(!infeas) for(int w=0;w<N;w++) if(inS[w]&&dS[w]>2){infeas=1;break;}
            if(infeas){ lam4+=1; if(lam4>40)lam4=40; }
            else { lam4-=1; if(lam4<5)lam4=5; }
        }
        if(kickp>0 && step%kickp==0){
            for(int kk=0;kk<kicksz;kk++){
                int v2=rndi(N);
                for(int t=-1;t<6;t++){int w=(t<0)?v2:adj[v2][t]; if(inS[w]){ if(dS[w]==0)cnt0--; else if(dS[w]==1)cnt1--; }}
                if(!inS[v2]){ for(int t=0;t<6;t++){int u=adj[v2][t]; dS[u]++; if(inS[u])E++;} inS[v2]=1;SZ++; }
                else { for(int t=0;t<6;t++){int u=adj[v2][t]; dS[u]--; if(inS[u])E--;} inS[v2]=0;SZ--; }
                for(int t=-1;t<6;t++){int w=(t<0)?v2:adj[v2][t]; if(inS[w]){ if(dS[w]==0)cnt0++; else if(dS[w]==1)cnt1++; }}
                tabu[v2]=step+tt0+rndi(tt0+1);
            }
        }
        if(restart>0 && step%restart==0){
            clearS();
            for(int w=0;w<N;w++)tabu[w]=0;
            if(loadf[0]){FILE*ff=fopen(loadf,"r");int x,y,z;while(ff&&fscanf(ff,"%d %d %d",&x,&y,&z)==3){int v=idx(x,y,z);if(!inS[v]){inS[v]=1;SZ++;for(int t=0;t<6;t++){int u=adj[v][t];dS[u]++;if(inS[u])E++;}}}if(ff)fclose(ff);for(int v=0;v<N;v++)if(inS[v]){if(dS[v]==0)cnt0++;else if(dS[v]==1)cnt1++;}}
        }
    }
    fprintf(stderr,"best %d lam4 %d\n",bestSZ,lam4);
    return 0;
}
