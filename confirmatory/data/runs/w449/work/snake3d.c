#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define NX 7
#define NY 8
#define NZ 9

static int adj[N][6];
static int cnt[N];
static char inP[N];
static int P[N+16];
static int bestP[N+16];
static int BT[N+16];
static int saved[N+16];
static int m;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd() % (unsigned long long)n); }

static int budget;
static int globbest;
static int globpath[N+16];
static double tlimit;
static clock_t t0;

static int iCut, jCut, bLen, mOrig;
static int besttotal, bestd;

static void save(void){
    FILE*f=fopen("solution.txt","w");
    for(int i=0;i<globbest;i++){
        int v=globpath[i];
        int z=v%NZ, t=v/NZ, y=t%NY, x=t/NY;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

static void rebuild(void){
    memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt);
    for(int i=0;i<m;i++){ int u=P[i]; inP[u]=1; }
    for(int i=0;i<m;i++){ int u=P[i]; for(int q=0;q<6;q++){ int w=adj[u][q]; if(!inP[w]) cnt[w]++; } }
    for(int i=0;i<N;i++) if(!inP[i]){ int c=0; for(int q=0;q<6;q++) if(inP[adj[i][q]]) c++; cnt[i]=c; }
}

void dfs(int d){
    if(d==0) return;
    if(d > iCut){
        int tot;
        if(bLen==0) tot=d;
        else {
            int e=P[d-1], t=BT[0], adjac=0;
            for(int k=0;k<6;k++) if(adj[e][k]==t){adjac=1;break;}
            tot = adjac ? d + bLen : -1;
        }
        if(tot > besttotal){ besttotal=tot; bestd=d; memcpy(bestP,P,d*sizeof(int)); }
    }
    if(d >= N || budget <= 0) return;
    int e = P[d-1];
    int cand[6], nc=0;
    for(int k=0;k<6;k++){ int u=adj[e][k]; if(!inP[u] && cnt[u]==1) cand[nc++]=u; }
    for(int k=nc-1;k>0;k--){ int j=rndint(k+1); int t=cand[k];cand[k]=cand[j];cand[j]=t; }
    for(int k=0;k<nc;k++){
        int u=cand[k];
        if(budget<=0) return;
        budget--;
        P[d]=u; inP[u]=1;
        for(int q=0;q<6;q++){ int w=adj[u][q]; if(!inP[w]) cnt[w]++; }
        dfs(d+1);
        for(int q=0;q<6;q++){ int w=adj[u][q]; if(!inP[w]) cnt[w]--; }
        inP[u]=0;
        int c=0; for(int q=0;q<6;q++) if(inP[adj[u][q]]) c++;
        cnt[u]=c;
    }
}

int validate(int *Q,int len){
    static char seen[N];
    memset(seen,0,sizeof seen);
    for(int i=0;i<len;i++){ if(seen[Q[i]]) {fprintf(stderr,"dup at %d\n",i); return 0;} seen[Q[i]]=1; }
    for(int i=0;i+1<len;i++){
        int ok=0; for(int q=0;q<6;q++) if(adj[Q[i]][q]==Q[i+1]) ok=1;
        if(!ok){fprintf(stderr,"nonadj at %d\n",i); return 0;}
    }
    for(int i=0;i<len;i++) for(int q=0;q<6;q++){ int w=adj[Q[i]][q]; if(seen[w]){ int d=0; for(int t=0;t<len;t++) if(Q[t]==w) d=t; if(d-i!=1 && i-d!=1){fprintf(stderr,"chord %d %d\n",i,d); return 0;} } }
    return 1;
}
int main(int argc,char**argv){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=(x*NY+y)*NZ+z; int k=0;
        int xs[2]={(x+1)%NX,(x+NX-1)%NX};
        int ys[2]={(y+1)%NY,(y+NY-1)%NY};
        int zs[2]={(z+1)%NZ,(z+NZ-1)%NZ};
        for(int d=0;d<2;d++) adj[v][k++]= (xs[d]*NY+y)*NZ+z;
        for(int d=0;d<2;d++) adj[v][k++]= (x*NY+ys[d])*NZ+z;
        for(int d=0;d<2;d++) adj[v][k++]= (x*NY+y)*NZ+zs[d];
    }
    tlimit = (argc>1)? atof(argv[1]) : 60.0;
    if(argc>2) rngstate ^= (unsigned long long)atoll(argv[2])*1000003ULL;
    t0 = clock();
    globbest = 0;

    /* initial: randomized greedy, best of several */
    for(int trial=0; trial<40; trial++){
        memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt); m=0;
        int start = rndint(N);
        P[m]=start; inP[start]=1; for(int q=0;q<6;q++){int w=adj[start][q]; cnt[w]++;} m=1;
        while(1){
            int e=P[m-1]; int cand[6],nc=0;
            for(int k=0;k<6;k++){ int u=adj[e][k]; if(!inP[u]&&cnt[u]==1) cand[nc++]=u; }
            if(!nc) break;
            int u=cand[rndint(nc)];
            P[m]=u; inP[u]=1; for(int q=0;q<6;q++){int w=adj[u][q]; if(!inP[w]) cnt[w]++;} m++;
        }
        if(m>globbest){ globbest=m; memcpy(globpath,P,m*sizeof(int)); save(); }
    }
    fprintf(stderr,"init %d\n",globbest);
    /* load best into state */
    memcpy(P,globpath,globbest*sizeof(int)); m=globbest; rebuild();

    long long iters=0;
    while(1){
        double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el > tlimit) break;
        iters++;
        if((iters & 255)==0 && m>globbest){globbest=m;memcpy(globpath,P,m*sizeof(int));save();}
        if(rnd()&1){ for(int i=0;i<m/2;i++){int t=P[i];P[i]=P[m-1-i];P[m-1-i]=t;} }
        mOrig=m;
        memcpy(saved,P,m*sizeof(int));
        int w;
        unsigned long long r=rnd()%10;
        if(r<5) w=rndint(6);
        else if(r<8) w=rndint(30);
        else w=rndint(m+1);
        if(m - w < 1) continue;
        iCut = 1 + rndint(m - w);
        jCut = iCut + w;
        bLen = m - jCut;
        if(bLen>0) memcpy(BT, P+jCut, bLen*sizeof(int));
        /* remove window positions iCut..jCut-1 (shifting B down) */
        for(int k=jCut-1;k>=iCut;k--){
            int u=P[k];
            inP[u]=0;
            for(int q=0;q<6;q++){ int x2=adj[u][q]; if(!inP[x2]) cnt[x2]--; }
            int c=0; for(int q=0;q<6;q++) if(inP[adj[u][q]]) c++;
            cnt[u]=c;
            for(int t=k;t<m-1;t++) P[t]=P[t+1];
            m--;
        }
        besttotal=0; bestd=iCut; budget=4000;
        dfs(iCut);
        int apply = (besttotal>mOrig) || (besttotal==mOrig && (rnd()&1));
        if(apply && besttotal>0){
            memcpy(P,bestP,bestd*sizeof(int));
            for(int k=0;k<bLen;k++) P[bestd+k]=BT[k];
            m = bestd+bLen;
            if(!validate(P,m)){ fprintf(stderr,"APPLY BAD iters=%lld iCut=%d jCut=%d bLen=%d bestd=%d besttotal=%d mOrig=%d\n",iters,iCut,jCut,bLen,bestd,besttotal,mOrig); return 1; }
            rebuild();
        } else {
            memcpy(P,saved,iCut*sizeof(int));
            for(int k=0;k<bLen;k++) P[iCut+k]=BT[k];
            m = iCut+bLen;
            if(!validate(P,m)){ fprintf(stderr,"RESTORE BAD iters=%lld\n",iters); return 1; }
        }
    }
    if(m>globbest){globbest=m;memcpy(globpath,P,m*sizeof(int));save();}
    fprintf(stderr,"final %d iters %lld\n",globbest,iters);
    return 0;
}
