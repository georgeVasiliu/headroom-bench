#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define N 178
static int a[N];
static int C[N];
static int D[N];
static long long E;
static long long bestE;
static int besta[N];
static int delta[N];
static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t xr(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(xr()%(uint64_t)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static double cpu_now(void){return (double)clock()/CLOCKS_PER_SEC;}
static inline int kmax_of(int p){int r=N-1-p;return p>r?p:r;}
static void compute_all(void){
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
    E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
static inline int delta_into(int p,int*D){
    int ap=a[p];int m1=p,m2=N-1-p;int m=m1<m2?m1:m2;int de=0;
    for(int k=1;k<=m;k++){int s=a[p+k]+a[p-k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}
    if(m1<m2){for(int k=m1+1;k<=m2;k++){int s=a[p+k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}}
    else{for(int k=m2+1;k<=m1;k++){int s=a[p-k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}}
    return de;
}
static inline void apply_flip(int p,int de){int km=kmax_of(p);for(int k=1;k<=km;k++)C[k]+=D[k];a[p]=-a[p];E+=de;}
static void save_best(const char* fn){FILE*f=fopen(fn,"w");if(!f)return;for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void read_seed(const char* fn){
    FILE*f=fopen(fn,"rb"); if(!f) return;
    int i=0; int ch;
    while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+') a[i++]=1; else if(ch=='-') a[i++]=-1; }
    fclose(f);
}

static void steepest(void){
    for(;;){
        int bestp=-1,bestde=0;
        for(int p=0;p<N;p++){int de=delta_into(p,D); if(de<bestde){bestde=de;bestp=p;}}
        if(bestp<0) break;
        int de=delta_into(bestp,D); apply_flip(bestp,de);
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best("best_tabu.txt");}
    }
}

int main(int argc,char**argv){
    double limit=argc>1?atof(argv[1]):60.0;
    unsigned seed=argc>2?(unsigned)strtoul(argv[2],0,10):1u;
    const char* seedfile=argc>3?argv[3]:NULL;
    rngstate=88172645463325252ULL ^ ((uint64_t)seed*0x9E3779B97F4A7C15ULL+1);
    if(!rngstate)rngstate=1;
    bestE=1000000000000LL;
    double t0=cpu_now(); long long iters=0, restarts=0;
    while(cpu_now()-t0<limit){
        if(seedfile && restarts==0){ read_seed(seedfile); }
        else { for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; }
        compute_all();
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best("best_tabu.txt");}
        int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
        int stall=0, maxstall= 300 + rndint(500);
        int tenure_base = 5 + rndint(15);
        long long iter=0;
        while(stall<maxstall && cpu_now()-t0<limit){
            /* evaluate all */
            int bp=-1, bde=1000000000;
            for(int p=0;p<N;p++){
                int de=delta_into(p,D);
                delta[p]=de;
                if(tabu[p]>iter && !(E+de<bestE)) continue;
                if(de<bde){bde=de;bp=p;}
            }
            if(bp<0){ /* all tabu: pick best anyway */
                for(int p=0;p<N;p++){int de=delta[p]; if(de<bde){bde=de;bp=p;}}
            }
            int de=delta_into(bp,D);
            apply_flip(bp,de);
            int tenure=tenure_base + rndint(tenure_base+1);
            tabu[bp]=iter+tenure;
            iter++; iters++;
            if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best("best_tabu.txt");stall=0;}
            else stall++;
        }
        restarts++;
    }
    printf("BEST %lld iters %lld restarts %lld\n",bestE,iters,restarts);
    return 0;
}
