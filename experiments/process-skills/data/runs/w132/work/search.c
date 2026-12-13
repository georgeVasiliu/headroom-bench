#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 650
static int A[N][N];
static int diag_[N];
static int x[N];
static int y[N];              /* y = A x */
static long long Ecur;
static int bestx[N];
static long long bestE;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }

static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){
        int n=N/d;
        for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){
            int mx = i>j?i:j;
            A[i*d-1][j*d-1] += n-mx+1;
        }
    }
    for(int k=0;k<N;k++) diag_[k]=A[k][k];
}
static void init_state(void){
    for(int k=0;k<N;k++) y[k]=0;
    for(int i=0;i<N;i++) if(x[i]) for(int j=0;j<N;j++) y[j]+=A[j][i]*x[i];
    Ecur=0; for(int k=0;k<N;k++) Ecur+=(long long)x[k]*y[k];
}
static inline void flip(int k){
    Ecur += -4LL*x[k]*y[k]+4LL*diag_[k];
    int s=-2*x[k];
    for(int i=0;i<N;i++) y[i]+=s*A[i][k];
    x[k]=-x[k];
}
static void descend(void){
    for(;;){
        long long bd=0; int bk=-1;
        for(int k=0;k<N;k++){
            long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
            if(d<bd){bd=d;bk=k;}
        }
        if(bk<0)break;
        flip(bk);
    }
}
/* pair-flip descent polish */
static void pairpolish(void){
    for(;;){
        long long bd=0; int bi=-1,bj=-1;
        for(int i=0;i<N;i++){
            long long di=-4LL*x[i]*y[i]+4LL*diag_[i];
            int xi=x[i];
            for(int j=i+1;j<N;j++){
                long long d=di-4LL*x[j]*y[j]+4LL*diag_[j]+8LL*xi*x[j]*A[i][j];
                if(d<bd){bd=d;bi=i;bj=j;}
            }
        }
        if(bi<0)break;
        flip(bi); flip(bj);
    }
}
static void savebest(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    double secs = argc>1?atof(argv[1]):30.0;
    if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
    const char*out = argc>3?argv[3]:"/work/best.txt";
    const char*in  = argc>4?argv[4]:NULL;
    buildA();
    clock_t t0=clock();
    bestE=LLONG_MAX;
    long long totalIter=0;
    int run=0;
    int tabu[N];
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>secs) break;
        /* start state */
        if(in && run==0){
            FILE*f=fopen(in,"r"); int c,i=0;
            while((c=fgetc(f))!=EOF && i<N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
            fclose(f);
            for(;i<N;i++) x[i]=1;
        } else if(run==0 || (rnd64()&1)){
            for(int k=0;k<N;k++) x[k]=(rnd64()&1)?1:-1;
        } else {
            /* perturb global best */
            memcpy(x,bestx,sizeof(x));
            int kk=2+rndi(12);
            for(int t=0;t<kk;t++){int k=rndi(N); x[k]=-x[k];}
        }
        init_state();
        descend();
        if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);}
        for(int k=0;k<N;k++) tabu[k]=0;
        long long iter=0, lastImp=0;
        long long stagLimit = 20000 + rndi(20000);
        while(1){
            if((iter&1023)==0){
                el=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el>secs){break;}
            }
            iter++;
            long long bd=LLONG_MAX; int bk=-1;
            for(int k=0;k<N;k++){
                long long d=-4LL*x[k]*y[k]+4LL*diag_[k];
                if(tabu[k]>iter){
                    if(!(Ecur+d<bestE)) continue;
                }
                if(d<bd){bd=d;bk=k;}
            }
            if(bk<0){ /* all tabu: clear */ for(int k=0;k<N;k++) tabu[k]=0; continue; }
            flip(bk);
            tabu[bk]=iter+8+rndi(10);
            if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);lastImp=iter;
                fprintf(stderr,"[%.1fs] new best %lld (score %lld)\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE,1000000000LL/bestE);}
            if(iter-lastImp>stagLimit) break;
        }
        totalIter+=iter;
        run++;
    }
    /* final polish on best */
    memcpy(x,bestx,sizeof(x)); init_state(); descend(); pairpolish(); descend();
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);}
    fprintf(stderr,"FINAL best=%lld score=%lld runs=%d iters=%lld\n",bestE,1000000000LL/bestE,run,totalIter);
    printf("%lld\n",bestE);
    return 0;
}
