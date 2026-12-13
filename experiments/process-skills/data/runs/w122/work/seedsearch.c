#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef N
#define N 178
#endif
#define NN (3*N)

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
        flip(bi); record();
    }
}
static void load_best(void){
    FILE*f=fopen(OUT,"r"); if(!f) return;
    int i=0,ch;
    while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+'){a[i++]=1;} else if(ch=='-'){a[i++]=-1;} }
    fclose(f);
    if(i==N){ for(int j=0;j<N;j++){A[N+j]=a[j];besta[j]=a[j];} compute_all(); bestE=E; }
}
static int tabu[N];

int main(int argc,char**argv){
    const char *sf = argc>1?argv[1]:"seeds.txt";
    double tlimit = argc>2?atof(argv[2]):20.0;
    long long budget = argc>3?atoll(argv[3]):2000;   /* tabu steps per seed */
    int tmin = argc>4?atoi(argv[4]):10;
    int tmax = argc>5?atoi(argv[5]):20;
    rs = (argc>6?strtoull(argv[6],0,10):999)*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
    load_best();
    /* read seeds */
    FILE*f=fopen(sf,"r"); if(!f){printf("no seeds\n");return 1;}
    static char buf[200];
    long long cap=0, cnt=0;
    fseek(f,0,SEEK_END); long long sz=ftell(f); fseek(f,0,SEEK_SET);
    char *all=malloc(sz+2); if(fread(all,1,sz,f)!=(size_t)sz){} fclose(f); all[sz]=0;
    /* count lines */
    for(long long i=0;i<sz;i++) if(all[i]=='\n') cap++;
    signed char *S=malloc(cap*N);
    long long nseed=0;
    { long long i=0; while(i<sz && nseed<cap){ long long j=i; while(j<sz&&all[j]!='\n')j++; if(j-i>=N){ for(int t=0;t<N;t++){ S[nseed*N+t]= all[i+t]=='+'?1:-1; } nseed++; } i=j+1; } }
    printf("loaded %lld seeds\n",nseed); fflush(stdout);
    clock_t t0=clock();
    long long passes=0, steps=0;
    FILE*dump = (budget==0)?fopen("localE.txt","w"):NULL;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        passes++;
        for(long long s=0;s<nseed;s++){
            for(int i=0;i<N;i++){ a[i]=S[s*N+i]; A[N+i]=a[i]; }
            compute_all();
            record();
            descent();
            if(budget>0){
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
                    steps++;
                    if(E<localBest) localBest=E;
                    record();
                }
                descent();
            }
            if(dump){ fprintf(dump,"%lld ",E); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',dump); fputc('\n',dump); }
            if((double)(clock()-t0)/CLOCKS_PER_SEC >= tlimit) break;
        }
        if(dump) break;
    }
    if(dump) fclose(dump);
    printf("done passes=%lld steps=%lld bestE=%lld score=%lld\n",passes,steps,bestE,15842000000LL/bestE);
    return 0;
}
