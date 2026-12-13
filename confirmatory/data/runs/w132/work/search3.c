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
static int pairdescend(int K){
    int improved=0;
    for(;;){
        long long bestD[128]; int bestI[128]; int nk=0;
        for(int k=0;k<N;k++){
            long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
            if(nk<K){bestD[nk]=d;bestI[nk]=k;nk++;}
            else{int w=0;for(int t=1;t<K;t++)if(bestD[t]>bestD[w])w=t;
                 if(d<bestD[w]){bestD[w]=d;bestI[w]=k;}}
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
    return improved;
}
static void savebest(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}
static double elapsed(clock_t t0){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):30.0;
    if(argc>2)rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
    const char*out=argc>3?argv[3]:"/work/best.txt";
    buildA();
    clock_t t0=clock();
    bestE=LLONG_MAX;
    int tabu[N]; long long totalIter=0; int run=0;
    while(1){
        if(elapsed(t0)>secs)break;
        if(run==0){ for(int k=0;k<N;k++)x[k]=(rnd64()&1)?1:-1; }
        else if((rnd64()&3)==0){ for(int k=0;k<N;k++)x[k]=(rnd64()&1)?1:-1; }
        else{ memcpy(x,bestx,sizeof(x)); int kk=2+rndi(24); for(int t=0;t<kk;t++){x[rndi(N)]*=-1;} }
        init_state(); descend();
        if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);}
        for(int k=0;k<N;k++)tabu[k]=0;
        long long iter=0,lastImp=0;
        long long stagLimit=8000+rndi(15000);
        while(1){
            if((iter&1023)==0){ if(elapsed(t0)>secs)break; }
            iter++;
            long long bd=LLONG_MAX;int bk=-1;
            for(int k=0;k<N;k++){
                long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
                if(tabu[k]>iter && !(Ecur+d<bestE)) continue;
                if(d<bd){bd=d;bk=k;}
            }
            if(bk<0){for(int k=0;k<N;k++)tabu[k]=0;continue;}
            flip(bk); tabu[bk]=iter+7+rndi(12);
            if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);lastImp=iter;
                fprintf(stderr,"[%.1fs] best %lld score %lld\n",elapsed(t0),bestE,1000000000LL/bestE);}
            if(iter-lastImp>stagLimit)break;
        }
        totalIter+=iter; run++;
        /* intensify best */
        memcpy(x,bestx,sizeof(x)); init_state(); descend(); pairdescend(24); descend(); pairdescend(40);
        if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);
            fprintf(stderr,"[%.1fs] best %lld score %lld (polish)\n",elapsed(t0),bestE,1000000000LL/bestE);}
    }
    fprintf(stderr,"FINAL best=%lld score=%lld runs=%d iters=%lld\n",bestE,1000000000LL/bestE,run,totalIter);
    printf("%lld\n",bestE);
    return 0;
}
