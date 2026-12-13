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
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void load(const char*fn){
    FILE*f=fopen(fn,"rb"); if(!f){printf("no seed\n");exit(1);} 
    int i=0; int ch;
    while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+') bestA[i++]=1; else if(ch=='-') bestA[i++]=-1; }
    fclose(f);
    if(i!=N){printf("bad seed %d\n",i);exit(1);}
    memcpy(a,bestA,sizeof(a)); bestE=computeE();
    printf("seed E=%lld\n",bestE); fflush(stdout);
}

static long long delta[N];

/* run tabu from current state (a,C,E) for at most 'steps' steps or until
   'improveTarget' reached. returns best E seen (and sets bestA/bestE if better). */
static void tabuRun(long steps, int ten0, int ten1, long stag){
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long since=0;
    for(long it=1; it<=steps && since<stag; it++){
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
        tabu[bj] = it + ten0 + (int)(r32()%(unsigned)(ten1-ten0+1));
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); since=0; }
        else since++;
    }
}

int main(int argc,char**argv){
    rs = 88172645463325252ULL;
    if(argc>1) rs ^= (unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim = argc>2? atof(argv[2]) : 10.0;
    int ten0 = argc>3? atoi(argv[3]) : 8;
    int ten1 = argc>4? atoi(argv[4]) : 20;
    long stag = argc>5? atol(argv[5]) : 3000;
    int kickmax = argc>6? atoi(argv[6]) : 10;
    load("constr_best.txt");
    clock_t t0=clock();
    long cyc=0; long long reported=bestE;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        memcpy(a,bestA,sizeof(a)); syncpad(); E=computeE();
        int nk = 1 + (int)(r32()%(unsigned)kickmax);
        for(int q=0;q<nk;q++){ int j=(int)(r32()%N); E+=flip(j); }
        tabuRun(200000, ten0, ten1, stag);
        cyc++;
        if(bestE<reported){ reported=bestE;
            printf("cyc %ld bestE=%lld score=%lld\n",cyc,bestE,15842000000LL/bestE); fflush(stdout);
            save("tabu2_best.txt");
        }
    }
    save("tabu2_best.txt");
    printf("FINAL bestE=%lld score=%lld\n",bestE,15842000000LL/bestE);
    return 0;
}
