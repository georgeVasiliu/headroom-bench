#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
using namespace std;
static const int N=650;
static long long C[N][N];
static int x[N];
static long long h[N];
static long long E;
static int bx[N]; static long long bE;

static inline void flipk(int k){
    long long xk=x[k];
    long long delta = -4LL*xk*h[k];
    for(int j=0;j<N;j++) if(j!=k) h[j] -= 2LL*C[k][j]*xk;
    x[k]=-xk; E+=delta;
}
static void initState(mt19937_64 &rng){
    for(int i=0;i<N;i++) x[i]= (rng()&1)?1:-1;
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; h[i]=s; }
    E=0; for(int i=0;i<N;i++) E+= (long long)x[i]*h[i];
}
// steepest descent to local minimum
static void descend(){
    while(true){
        int best=-1; long long bd=0;
        for(int k=0;k<N;k++){ long long d=-4LL*x[k]*h[k]; if(d<bd){bd=d;best=k;} }
        if(best<0) return;
        flipk(best);
    }
}
static void saveBest(const char* path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++) fputc(bx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):1;
    double TL = argc>2?atof(argv[2]):10.0;
    const char* out = argc>3?argv[3]:"best.txt";
    for(int d=1;d<=N;d++){int Nd=N/d;
      for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[i*d-1][j*d-1]+= Nd-max(i,j)+1;
    }
    mt19937_64 rng(seed);
    auto t0=chrono::steady_clock::now();
    auto el=[&](){ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
    bE=1LL<<62;
    // ---- phase 1: SA with reheating ----
    int restarts=0;
    while(el()<TL*0.5){
        initState(rng);
        double T=30.0;
        long long iters=0;
        int sweeps=300;
        for(int sw=0; sw<sweeps; sw++){
            double Tcur = T*pow(0.02/T,(double)sw/sweeps);
            for(int it=0;it<N*3;it++){
                int k=rng()%N;
                long long d=-4LL*x[k]*h[k];
                if(d<=0 || (double)(rng()>>11)*(1.0/9007199254740992.0) < exp(-(double)d/Tcur)) flipk(k);
                iters++;
            }
            if(el()>=TL*0.5) break;
        }
        descend();
        if(E<bE){ bE=E; memcpy(bx,x,sizeof(x)); saveBest(out); fprintf(stderr,"SA rest %d E=%lld t=%.1f\n",restarts,E,el()); }
        restarts++;
    }
    // ---- phase 2: ILS from best ----
    memcpy(x,bx,sizeof(x));
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; h[i]=s; }
    E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*h[i];
    long long curE=E; int cx[N]; memcpy(cx,x,sizeof(x)); long long ch[N]; memcpy(ch,h,sizeof(h));
    long long iter=0;
    while(el()<TL){
        // perturb: flip k random spins
        int k = 2 + (int)(rng()%12);
        for(int t=0;t<k;t++){ int p=rng()%N; flipk(p); }
        descend();
        iter++;
        if(E<=curE){
            if(E<bE){ bE=E; memcpy(bx,x,sizeof(x)); saveBest(out); fprintf(stderr,"ILS E=%lld t=%.1f iter=%lld\n",E,el(),iter); }
            curE=E; memcpy(cx,x,sizeof(x)); memcpy(ch,h,sizeof(h));
        } else {
            // restore
            memcpy(x,cx,sizeof(x)); memcpy(h,ch,sizeof(h)); E=curE;
        }
    }
    fprintf(stderr,"final best E=%lld restarts=%d ils=%lld\n",bE,restarts,iter);
    saveBest(out);
    printf("%lld\n",bE);
    return 0;
}
