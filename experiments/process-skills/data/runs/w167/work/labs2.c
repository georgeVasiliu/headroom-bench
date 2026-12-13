#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define MAXEXT (4*N+10)
static int a[N], C[N], bestA[N];
static int aext[MAXEXT];
static long long bestE;
static uint64_t rngstate;
static clock_t tstart;
static double timelimit;

static inline uint64_t rnd64(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(rnd64()%(uint64_t)n);}
static void save_best(void){
    FILE *f=fopen("/work/best.txt","w"); if(!f)return;
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    FILE *g=fopen("/work/bestE.txt","w"); if(g){fprintf(g,"%lld\n",bestE);fclose(g);}
}
static long long energy(int *arr){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=arr[i]*arr[i+k];E+=(long long)c*c;}return E;}
static void setup_ext(void){for(int i=0;i<MAXEXT;i++)aext[i]=0;for(int i=0;i<N;i++)aext[i+2*N]=a[i];}
static void compute_C(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}

static inline long long deltaE(int j){
    int aj=a[j]; int base=j+2*N; long long dE=0;
    for(int k=1;k<N;k++){
        int t=aext[base+k]+aext[base-k];
        int dC=-2*aj*t;
        dE += 2LL*C[k]*dC + (long long)dC*dC;
    }
    return dE;
}
static inline void apply_flip(int j,long long dE){
    int aj=a[j]; int base=j+2*N;
    for(int k=1;k<N;k++){
        int t=aext[base+k]+aext[base-k];
        C[k]+=-2*aj*t;
    }
    a[j]=-aj;
}

int main(int argc,char**argv){
    timelimit=argc>1?atof(argv[1]):30.0;
    int K=argc>2?atoi(argv[2]):20;
    int tenure_base=argc>3?atoi(argv[3]):10;
    int stall=argc>4?atoi(argv[4]):20000;
    rngstate=argc>5?strtoull(argv[5],0,10):123456789ULL;
    if(!rngstate)rngstate=88172645463325252ULL;
    tstart=clock(); bestE=1000000000000LL;
    for(int i=0;i<N;i++)a[i]=(rnd64()&1)?1:-1;
    compute_C(); long long E=energy(a); memcpy(bestA,a,sizeof(a)); bestE=E; save_best();
    int restarts=0; long long total_iters=0;
    while((double)(clock()-tstart)/CLOCKS_PER_SEC<timelimit){
        restarts++;
        if(restarts==1 || (rnd64()%5)!=0){
            for(int i=0;i<N;i++)a[i]=(rnd64()&1)?1:-1;
        } else {
            memcpy(a,bestA,sizeof(a));
            int np=2+rndint(12);
            for(int p=0;p<np;p++){int j=rndint(N);a[j]=-a[j];}
        }
        compute_C(); E=energy(a);
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
        int tabu[N]; for(int i=0;i<N;i++)tabu[i]=0;
        int tenure=tenure_base+rndint(5);
        long long last_improve=0; long long runbest=E;
        for(long long iter=1;;iter++){
            if((iter&511)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC>=timelimit) break;
            setup_ext();
            int bestj=-1; long long bestval=0;
            if(K>=N){
                for(int j=0;j<N;j++){
                    long long dE=deltaE(j); long long val=E+dE;
                    if(tabu[j]>iter && val>=bestE) continue;
                    if(bestj<0||val<bestval){bestval=val;bestj=j;}
                }
            } else {
                // sample K distinct via random candidates with duplicates tolerated
                for(int c=0;c<K;c++){
                    int j=rndint(N);
                    long long dE=deltaE(j); long long val=E+dE;
                    if(tabu[j]>iter && val>=bestE) continue;
                    if(bestj<0||val<bestval){bestval=val;bestj=j;}
                }
            }
            if(bestj<0){bestj=rndint(N); bestval=E+deltaE(bestj);}
            apply_flip(bestj,bestval-E);
            E=bestval;
            tabu[bestj]=iter+tenure+rndint(5);
            total_iters++;
            if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
            if(E<runbest){runbest=E;last_improve=iter;}
            if(iter-last_improve>stall) break;
        }
    }
    printf("FINAL E=%lld F=%.4f time=%.2f restarts=%d iters=%lld\n",bestE,31684.0/(2.0*bestE),(double)(clock()-tstart)/CLOCKS_PER_SEC,restarts,total_iters);
    for(int i=0;i<N;i++)putchar(bestA[i]>0?'+':'-');putchar('\n');
    return 0;
}
