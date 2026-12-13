#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define PAD (3*N+8)

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }

int a[N], C[N];
int B[PAD];
long long E;
static int bestA[N]; static long long bestE;
static long long gbestE; static int gbestA[N];

static void syncpad(void){ memset(B,0,sizeof(B)); for(int i=0;i<N;i++) B[N+1+i]=a[i]; }

static long long computeE(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e;
}

static inline long long flip(int j){
    long long d=0; int aj=a[j];
    for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=0) s+=a[j-k];
        if(j+k<N) s+=a[j+k];
        int dc=-2*aj*s;
        d += 2LL*C[k]*dc + (long long)dc*dc;
        C[k]+=dc;
    }
    a[j]=-aj; B[N+1+j]=a[j];
    return d;
}

static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(gbestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    rs = 88172645463325252ULL;
    if(argc>1) rs ^= (unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim = argc>2? atof(argv[2]) : 10.0;
    int ten0 = argc>3? atoi(argv[3]) : 10;
    long stag = argc>4? atol(argv[4]) : 20000;
    gbestE = 1LL<<60;
    clock_t t0=clock();
    long long delta[N];
    long steps=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        /* random restart */
        for(int i=0;i<N;i++) a[i]=(nx()&1)?1:-1;
        syncpad();
        E=computeE();
        bestE=E; memcpy(bestA,a,sizeof(a));
        if(E<gbestE){gbestE=E;memcpy(gbestA,a,sizeof(a));}
        int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
        long since=0;
        for(long it=1; since<stag; it++){
            /* compute all deltas */
            for(int j=0;j<N;j++){
                int aj=a[j]; long long d=0;
                int *p = &B[N+1+j];
                for(int k=1;k<N;k++){
                    int s = p[-k]+p[k];
                    int dc = -2*aj*s;
                    d += 2LL*C[k]*dc + (long long)dc*dc;
                }
                delta[j]=d;
            }
            int bj=-1; long long bd=0;
            for(int j=0;j<N;j++){
                if(tabu[j]>it && !(E+delta[j]<bestE)) continue;
                if(bj<0 || delta[j]<bd){ bj=j; bd=delta[j]; }
            }
            if(bj<0) bj=(int)(r32()%N);
            flip(bj);
            E+=delta[bj];
            tabu[bj] = it + ten0 + (int)(r32()%(unsigned)(ten0+1));
            steps++;
            if(E<bestE){
                bestE=E; memcpy(bestA,a,sizeof(a)); since=0;
                if(E<gbestE){gbestE=E;memcpy(gbestA,a,sizeof(a));
                    printf("step %ld gbest=%lld score=%lld\n",steps,gbestE,15842000000LL/gbestE); fflush(stdout);}
            } else since++;
            /* verify occasionally */
            if((it&1023)==0){ long long chk=computeE(); if(chk!=E){ printf("MISMATCH %lld %lld\n",chk,E); E=chk; } }
        }
    }
    save("tabu_best.txt");
    printf("FINAL gbestE=%lld score=%lld steps=%ld\n",gbestE,15842000000LL/gbestE,steps);
    return 0;
}
