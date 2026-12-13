#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }

static int a[N], C[N]; static long long E;
static int dc[N][N];
static long long A[N], B[N][N];
static int bestA[N]; static long long bestE;

static long long evalE(int*arr){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=arr[i]*arr[i+k]; e+=(long long)c*c; }
    return e;
}
static void recalc(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;} E=evalE(a); }
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

static void setup(void){
    for(int p=0;p<N;p++){
        int ap=a[p];
        for(int k=1;k<N;k++){
            int s=0; if(p-k>=0)s+=a[p-k]; if(p+k<N)s+=a[p+k];
            dc[p][k]=-2*ap*s;
        }
    }
    for(int p=0;p<N;p++){
        long long Aa=0;
        for(int k=1;k<N;k++) Aa += 2LL*C[k]*dc[p][k] + (long long)dc[p][k]*dc[p][k];
        A[p]=Aa;
    }
    for(int p=0;p<N;p++){
        for(int q=p+1;q<N;q++){
            long long b=0;
            const int*up=dc[p]; const int*uq=dc[q];
            for(int k=1;k<N;k++) b += (long long)up[k]*uq[k];
            B[p][q]=b;
        }
    }
}
static void applyMove(int bp,int bq){
    for(int k=1;k<N;k++){ int t=dc[bp][k]; if(bq>=0) t+=dc[bq][k]; C[k]+=t; }
    a[bp]=-a[bp]; if(bq>=0) a[bq]=-a[bq];
}
/* best 1- or 2-flip move; returns 0 if none improving */
static int best12(int*pp,int*qq){
    setup();
    long long bd=0; int bp=-1,bq=-1;
    for(int p=0;p<N;p++) if(A[p]<bd){ bd=A[p]; bp=p; }
    for(int p=0;p<N;p++){
        long long Ap=A[p];
        for(int q=p+1;q<N;q++){
            long long d=Ap+A[q]+2*B[p][q];
            if(d<bd){ bd=d; bp=p; bq=q; }
        }
    }
    if(bp<0) return 0;
    *pp=bp; *qq=bq; return 1;
}

int main(int argc,char**argv){
    rs=88172645463325252ULL;
    if(argc>1) rs^=(unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim=argc>2?atof(argv[2]):10.0;
    int kickmax=argc>3?atoi(argv[3]):8;
    const char*seedf=argc>4?argv[4]:"constr_best.txt";
    const char*out=argc>5?argv[5]:"deep_best.txt";
    FILE*f=fopen(seedf,"rb"); int i=0,ch;
    while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+')bestA[i++]=1; else if(ch=='-')bestA[i++]=-1;} fclose(f);
    memcpy(a,bestA,sizeof(a)); recalc(); bestE=E;
    printf("seed E=%lld\n",bestE); fflush(stdout);
    clock_t t0=clock();
    long iters=0; int prev[N];
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        memcpy(a,bestA,sizeof(a)); recalc();
        int kick=1+(int)(r32()%(unsigned)kickmax);
        for(int q=0;q<kick;q++){ int j=(int)(r32()%N); a[j]=-a[j]; }
        recalc();
        int guard=0;
        while(guard++<400){
            long long Eprev=E; memcpy(prev,a,sizeof(prev));
            int bp,bq;
            if(!best12(&bp,&bq)) break;
            applyMove(bp,bq);
            recalc();
            if(E>=Eprev){ memcpy(a,prev,sizeof(prev)); recalc(); break; }
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(bestA));
                printf("ILS bestE=%lld score=%lld it=%ld\n",bestE,15842000000LL/bestE,iters); fflush(stdout); save(out);}
        }
        iters++;
    }
    printf("FINAL bestE=%lld score=%lld ils=%ld true=%lld\n",bestE,15842000000LL/bestE,iters,evalE(bestA));
    save(out);
    return 0;
}
