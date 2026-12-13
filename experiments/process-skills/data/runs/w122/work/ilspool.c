#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef N
#define N 178
#endif
#define NN (3*N)
#define PMAX 400

static int A[NN];
static int a[N];
static int C[N];
static int B[N], R[N], D[N];
static long long E;
static int besta[N];
static long long bestE = 1LL<<60;
static unsigned long long rs;
static const char *OUT = "best.txt";

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }

static void compute_all(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
    E=e;
}
static void compute_BR(void){
    for(int i=0;i<N;i++){ B[i]=0; R[i]=0; }
    for(int d=1;d<N;d++){
        int c=C[d];
        const int *P1=A+N-d, *P2=A+N+d;
        for(int i=0;i<N;i++) B[i]+=c*(P1[i]+P2[i]);
        for(int i=0;i<N;i++) R[i]+=P1[i]*P2[i];
    }
    const int t4=4*(N-1);
    for(int i=0;i<N;i++) D[i]=-4*a[i]*B[i]+8*R[i]+t4;
}
static inline void flip(int i){
    int ai=a[i]; const int *P1=A+N+i;
    for(int k=1;k<N;k++){ int s=P1[k]+P1[-k]; C[k]+=-2*ai*s; }
    a[i]=-ai; A[N+i]=-ai;
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
    E=e;
}
static void save_best(void){
    FILE*f=fopen(OUT,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void record(void){
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) besta[i]=a[i]; save_best();
        printf("E=%lld score=%lld\n",E,15842000000LL/E); fflush(stdout); }
}
static void descent(void){
    for(;;){
        compute_BR();
        int bi=-1,bd=0;
        for(int i=0;i<N;i++) if(D[i]<bd){bd=D[i];bi=i;}
        if(bi<0) return;
        flip(bi);
    }
}
static int tabu[N];
static void tabu_run(long long budget,int tmin,int tmax){
    for(int i=0;i<N;i++) tabu[i]=0;
    long long localBest=E;
    for(long long it=1;it<=budget;it++){
        compute_BR();
        int bi=-1,bd=0,ties=0;
        for(int i=0;i<N;i++){
            int d=D[i];
            if(tabu[i]>it && (E+d>=localBest)) continue;
            if(bi<0||d<bd){bi=i;bd=d;ties=1;}
            else if(d==bd){ties++; if(rndi(ties)==0) bi=i;}
        }
        if(bi<0) break;
        flip(bi);
        tabu[bi]=it+tmin+rndi(tmax-tmin+1);
        if(E<localBest) localBest=E;
        if(E<bestE) record();
    }
}
static void load_best(void){
    FILE*f=fopen(OUT,"r"); if(!f) return;
    int i=0,ch;
    while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+'){a[i++]=1;} else if(ch=='-'){a[i++]=-1;} }
    fclose(f);
    if(i==N){ for(int j=0;j<N;j++){A[N+j]=a[j];besta[j]=a[j];} compute_all(); bestE=E; }
}
static signed char poolS[PMAX][N];
static long long poolE[PMAX];
static unsigned long long poolH[PMAX];
static int P=0, Pmax=200;
static unsigned long long hashseq(void){
    unsigned long long h=1469598103934665603ULL;
    for(int i=0;i<N;i++){ h^=(unsigned long long)(a[i]>0?1:2); h*=1099511628211ULL; }
    return h;
}
static int try_insert(void){
    if(P>=Pmax && E>=poolE[P-1]) return 0;
    unsigned long long h=hashseq();
    for(int i=0;i<P;i++) if(poolH[i]==h && poolE[i]==E){ int same=1; for(int j=0;j<N;j++) if(poolS[i][j]!=a[j]){same=0;break;} if(same) return 0; }
    int pos=P;
    if(P<Pmax) P++;
    else pos=Pmax-1;
    while(pos>0 && poolE[pos-1]>E){ poolE[pos]=poolE[pos-1]; poolH[pos]=poolH[pos-1]; memcpy(poolS[pos],poolS[pos-1],N); pos--; }
    poolE[pos]=E; poolH[pos]=h; for(int j=0;j<N;j++) poolS[pos][j]=(signed char)a[j];
    return 1;
}
int main(int argc,char**argv){
    const char *sf = argc>1?argv[1]:"seeds3.txt";
    double tlimit = argc>2?atof(argv[2]):30.0;
    Pmax = argc>3?atoi(argv[3]):200;
    rs = (argc>4?strtoull(argv[4],0,10):999)*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
    load_best();
    FILE*f=fopen(sf,"r"); if(!f){printf("no seeds\n");return 1;}
    fseek(f,0,SEEK_END); long long sz=ftell(f); fseek(f,0,SEEK_SET);
    char *all=malloc(sz+2); if(fread(all,1,sz,f)!=(size_t)sz){} fclose(f); all[sz]=0;
    long long i=0;
    while(i<sz){ long long j=i; while(j<sz&&all[j]!='\n')j++;
        if(j-i>=N){ for(int t=0;t<N;t++){ a[t]=all[i+t]=='+'?1:-1; A[N+t]=a[t]; }
            compute_all(); descent(); try_insert(); }
        i=j+1; }
    printf("pool=%d best=%lld\n",P,bestE); fflush(stdout);
    clock_t t0=clock();
    long long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iters++;
        int pi=rndi(P);
        for(int t=0;t<N;t++){ a[t]=poolS[pi][t]; A[N+t]=a[t]; }
        compute_all();
        int k=3+rndi(10);
        for(int t=0;t<k;t++){ int j=rndi(N); a[j]=-a[j]; A[N+j]=a[j]; }
        compute_all();
        descent();
        if((iters%37)==0) tabu_run(300,10,20);
        if(E<bestE) record();
        try_insert();
        if((double)(clock()-t0)/CLOCKS_PER_SEC >= tlimit) break;
    }
    printf("done iters=%lld bestE=%lld score=%lld\n",iters,bestE,15842000000LL/bestE);
    return 0;
}
