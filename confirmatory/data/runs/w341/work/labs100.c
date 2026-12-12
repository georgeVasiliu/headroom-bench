#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 100
static short a[N];
static short C[N];
static int b2[3*N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint_(int m){ return (int)((rnd()>>11)%(unsigned)m); }

static long long energy(){
    long long e=0; int k,i;
    for(k=1;k<N;k++){ int c=0; for(i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
    return e;
}
static inline int deltaE(int j){
    const int *pp = b2 + N + j; const int aj=a[j]; int d=0; int k;
    for(k=1;k<N;k++){ int s = pp[k]+pp[-k]; d += s*(4*s - 4*aj*C[k]); }
    return d;
}
static inline void applyFlip(int j){
    int k; int aj=a[j]; const int *pp=b2+N+j;
    for(k=1;k<N;k++){ int s=pp[k]+pp[-k]; C[k] -= 2*aj*s; }
    a[j]=-aj; b2[N+j]=-aj;
}
int main(int argc,char**argv){
    double tl = argc>1? atof(argv[1]) : 20.0;
    rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if(!rs) rs=12345;
    clock_t t0=clock();
    int bestE=1<<30; short bestA[N];
    long long iters=0, runs=0;
    while(1){
        if(((iters&255)==0) && ((double)(clock()-t0)/CLOCKS_PER_SEC > tl)) break;
        int i; for(i=0;i<N;i++){ a[i] = (rnd()&1)?1:-1; }
        memset(b2,0,sizeof(b2)); for(i=0;i<N;i++) b2[N+i]=a[i];
        E = energy();
        int tabu[N]; for(i=0;i<N;i++) tabu[i]=0;
        long long it=0; int stall=0;
        while(stall<3000){
            int bd=1<<30; int bj=-1;
            for(i=0;i<N;i++){
                int d=deltaE(i);
                if(tabu[i]>it && E+d>=bestE) continue;
                if(d<bd){bd=d;bj=i;}
                else if(d==bd && bj>=0 && (rnd()&1)){ bj=i; }
            }
            if(bj<0){ bj=rint_(N); bd=deltaE(bj); }
            applyFlip(bj); E+=bd;
            tabu[bj] = it + 8 + rint_(12);
            it++; iters++;
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); stall=0;
                printf("E=%d iter=%lld run=%lld\n",bestE,iters,runs); fflush(stdout);
                FILE*f=fopen("best.txt","w"); for(i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
            } else stall++;
        }
        runs++;
    }
    printf("final best E=%d iters=%lld runs=%lld\n",bestE,iters,runs);
    return 0;
}
