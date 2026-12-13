#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 650
#define POOL 32
static int A[N][N],diag_[N],x[N],y[N],bestx[N];
static long long Ecur,bestE;
static int poolx[POOL][N]; static long long poolE[POOL];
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
static int fullpair(void){
    int imp=0;
    for(;;){
        long long bd=0;int bi=-1,bj=-1;
        for(int i=0;i<N;i++){
            long long di=-4LL*x[i]*y[i]+4LL*diag_[i]; int xi=x[i];
            for(int j=i+1;j<N;j++){
                long long d=di-4LL*x[j]*y[j]+4LL*diag_[j]+8LL*xi*x[j]*A[i][j];
                if(d<bd){bd=d;bi=i;bj=j;}
            }
        }
        if(bi<0)break; flip(bi); flip(bj); imp=1;
    }
    return imp;
}
/* best pair or triple among top-K singles */
static int multi(int K){
    int imp=0;
    for(;;){
        long long bD[64]; int bI[64]; int nk=0;
        for(int k=0;k<N;k++){
            long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
            if(nk<K){bD[nk]=d;bI[nk]=k;nk++;}
            else{int w=0;for(int t=1;t<K;t++)if(bD[t]>bD[w])w=t;
                 if(d<bD[w]){bD[w]=d;bI[w]=k;}}
        }
        long long bd=0;int bi=-1,bj=-1,bk2=-1;
        for(int t=0;t<nk;t++)for(int u=t+1;u<nk;u++){
            int i=bI[t],j=bI[u];
            long long d2=bD[t]+bD[u]+8LL*x[i]*x[j]*A[i][j];
            if(d2<bd){bd=d2;bi=i;bj=j;bk2=-1;}
            for(int v=u+1;v<nk;v++){
                int k=bI[v];
                long long d3=d2+bD[v]+8LL*(x[i]*x[k]*A[i][k]+x[j]*x[k]*A[j][k]);
                if(d3<bd){bd=d3;bi=i;bj=j;bk2=k;}
            }
        }
        if(bi<0)break;
        flip(bi); if(bj>=0)flip(bj); if(bk2>=0)flip(bk2); imp=1;
    }
    return imp;
}
static void polish(void){
    for(int t=0;t<40;t++){
        descend();
        int a=fullpair();
        int b=multi(16);
        if(!a&&!b)break;
    }
    descend();
}
static void savebest(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}
static void offer(const char*out){
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);
        fprintf(stderr,"[%.1f best %lld score %lld]\n",0.0,bestE,1000000000LL/bestE);}
    int worst=0; for(int t=1;t<POOL;t++) if(poolE[t]>poolE[worst]) worst=t;
    if(poolE[worst]==LLONG_MAX || Ecur<poolE[worst]){ poolE[worst]=Ecur; memcpy(poolx[worst],x,sizeof(x)); }
}
static double elapsed(clock_t t0){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):30.0;
    if(argc>2)rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
    const char*out=argc>3?argv[3]:"/work/best.txt";
    const char*in=argc>4?argv[4]:NULL;
    buildA(); clock_t t0=clock(); bestE=LLONG_MAX;
    for(int t=0;t<POOL;t++)poolE[t]=LLONG_MAX;
    int tabu[N]; long long run=0,totalIter=0;
    if(in){
        FILE*f=fopen(in,"r");int c,i=0; while((c=fgetc(f))!=EOF&&i<N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;} fclose(f);
        for(;i<N;i++)x[i]=1; init_state(); polish(); offer(out);
        fprintf(stderr,"seed E=%lld\n",Ecur);
    }
    while(elapsed(t0)<=secs){
        if(run<4 || (rnd64()%10)==0){ for(int k=0;k<N;k++)x[k]=(rnd64()&1)?1:-1; }
        else {
            int a=rndi(POOL),b=rndi(POOL);
            while(poolE[a]==LLONG_MAX)a=rndi(POOL);
            while(poolE[b]==LLONG_MAX||b==a)b=rndi(POOL);
            int bias=rndi(N);
            for(int k=0;k<N;k++){ x[k]=((rnd64()&1)||k<bias)?poolx[a][k]:poolx[b][k]; }
            int mv=rnd64()%3;
            if(mv==0){ int kk=1+rndi(6); for(int t=0;t<kk;t++) x[rndi(N)]*=-1; }
            else if(mv==1){ int st=rndi(N),len=4+rndi(24); for(int t=0;t<len;t++) x[(st+t)%N]*=-1; }
        }
        init_state(); descend();
        for(int k=0;k<N;k++)tabu[k]=0;
        long long iter=0,lastImp=0; long long stagLimit=5000+rndi(10000);
        long long runStartE=Ecur;
        while(1){
            if((iter&1023)==0 && elapsed(t0)>secs) break;
            iter++;
            long long bd=LLONG_MAX;int bk=-1;
            for(int k=0;k<N;k++){
                long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
                if(tabu[k]>iter && !(Ecur+d<bestE)) continue;
                if(d<bd){bd=d;bk=k;}
            }
            if(bk<0){for(int k=0;k<N;k++)tabu[k]=0;continue;}
            flip(bk); tabu[bk]=iter+6+rndi(14);
            if(Ecur<lastImp) lastImp=iter;
            if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);
                fprintf(stderr,"[%.1fs] best %lld score %lld\n",elapsed(t0),bestE,1000000000LL/bestE);}
            if(iter-lastImp>stagLimit)break;
        }
        totalIter+=iter;
        if(Ecur<runStartE+150){ polish(); offer(out); }
        run++;
    }
    memcpy(x,bestx,sizeof(x)); init_state(); polish(); polish();
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);}
    fprintf(stderr,"FINAL best=%lld score=%lld runs=%lld iters=%lld\n",bestE,1000000000LL/bestE,run,totalIter);
    printf("%lld\n",bestE);
    return 0;
}
