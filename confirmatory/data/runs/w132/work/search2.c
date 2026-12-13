#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 650
static int A[N][N],diag_[N],x[N],y[N],bestx[N];
static long long Ecur,bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }
static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){int n=N/d;
        for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){int mx=i>j?i:j;A[i*d-1][j*d-1]+=n-mx+1;}}
    for(int k=0;k<N;k++)diag_[k]=A[k][k];
}
static void init_state(void){
    for(int k=0;k<N;k++)y[k]=0;
    for(int i=0;i<N;i++){int s=x[i];for(int j=0;j<N;j++)y[j]+=A[j][i]*s;}
    Ecur=0;for(int k=0;k<N;k++)Ecur+=(long long)x[k]*y[k];
}
static inline void flip(int k){
    Ecur += -4LL*x[k]*y[k]+4LL*diag_[k];
    int s=-2*x[k];
    for(int i=0;i<N;i++)y[i]+=s*A[i][k];
    x[k]=-x[k];
}
static void descend(void){
    for(;;){
        long long bd=0;int bk=-1;
        for(int k=0;k<N;k++){long long d=-4LL*x[k]*y[k]+4LL*diag_[k];if(d<bd){bd=d;bk=k;}}
        if(bk<0)break; flip(bk);
    }
}
/* best single or best pair among top-K singles; returns 1 if improved */
static int pairdescend(int K){
    int cand[N]; int nc=0; int improved=0;
    for(;;){
        nc=0;
        /* collect top-K by delta */
        long long bestD[64]; int bestI[64]; int nk=0;
        for(int k=0;k<N;k++){
            long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
            if(nk<K){bestD[nk]=d;bestI[nk]=k;nk++;}
            else{
                int w=0;for(int t=1;t<K;t++)if(bestD[t]>bestD[w])w=t;
                if(d<bestD[w]){bestD[w]=d;bestI[w]=k;}
            }
        }
        long long bd=0;int bi=-1,bj=-1;
        for(int t=0;t<nk;t++) if(bestD[t]<bd){bd=bestD[t];bi=bestI[t];bj=-1;}
        for(int t=0;t<nk;t++)for(int u=t+1;u<nk;u++){
            int i=bestI[t],j=bestI[u];
            long long d=bestD[t]+bestD[u]+8LL*x[i]*x[j]*A[i][j];
            if(d<bd){bd=d;bi=i;bj=j;}
        }
        if(bi<0)break;
        flip(bi); if(bj>=0)flip(bj); improved=1;
    }
    (void)cand;(void)nc;
    return improved;
}
static void savebest(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):30.0;
    if(argc>2)rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
    const char*out=argc>3?argv[3]:"/work/best.txt";
    buildA();
    clock_t t0=clock();
    bestE=LLONG_MAX;
    int tabu[N]; long long totalIter=0; int run=0;
    double el;
    while(1){
        el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs)break;
        if(run==0 || (rnd64()&3)==0){ for(int k=0;k<N;k++)x[k]=(rnd64()&1)?1:-1; }
        else{ memcpy(x,bestx,sizeof(x)); int kk=2+rndi(20); for(int t=0;t<kk;t++){x[rndi(N)]*=-1;} }
        init_state(); descend(); pairdescend(24);
        if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);}
        for(int k=0;k<N;k++)tabu[k]=0;
        long long iter=0,lastImp=0;
        long long stagLimit=25000+rndi(25000);
        int K=24;
        while(1){
            if((iter&511)==0){ el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs)break; }
            iter++;
            long long bestD[64]; int bestI[64]; int nk=0;
            for(int k=0;k<N;k++){
                long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
                if(tabu[k]>iter && !(Ecur+d<bestE)) continue;
                if(nk<K){bestD[nk]=d;bestI[nk]=k;nk++;}
                else{int w=0;for(int t=1;t<K;t++)if(bestD[t]>bestD[w])w=t;
                     if(d<bestD[w]){bestD[w]=d;bestI[w]=k;}}
            }
            if(nk==0){for(int k=0;k<N;k++)tabu[k]=0;continue;}
            long long bd=LLONG_MAX;int bi=-1,bj=-1;
            for(int t=0;t<nk;t++) if(bestD[t]<bd){bd=bestD[t];bi=bestI[t];bj=-1;}
            for(int t=0;t<nk;t++)for(int u=t+1;u<nk;u++){
                int i=bestI[t],j=bestI[u];
                long long d=bestD[t]+bestD[u]+8LL*x[i]*x[j]*A[i][j];
                if(d<bd){bd=d;bi=i;bj=j;}
            }
            flip(bi); tabu[bi]=iter+8+rndi(10);
            if(bj>=0){flip(bj);tabu[bj]=iter+8+rndi(10);}
            if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);lastImp=iter;
                fprintf(stderr,"[%.1fs] best %lld score %lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE,1000000000LL/bestE);}
            if(iter-lastImp>stagLimit)break;
            if((iter&4095)==0){ if(pairdescend(24)){ if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);lastImp=iter;
                fprintf(stderr,"[%.1fs] best %lld score %lld (pair)\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE,1000000000LL/bestE);} } }
        }
        totalIter+=iter; run++;
    }
    memcpy(x,bestx,sizeof(x)); init_state(); descend(); pairdescend(40); descend(); pairdescend(60);
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);}
    fprintf(stderr,"FINAL best=%lld score=%lld runs=%d iters=%lld\n",bestE,1000000000LL/bestE,run,totalIter);
    printf("%lld\n",bestE);
    return 0;
}
