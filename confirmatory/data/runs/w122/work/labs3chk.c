#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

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
    /* C[k] += -2*ai*(a[i-k]+a[i+k]) */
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
static void load_best(void){
    FILE*f=fopen(OUT,"r"); if(!f) return;
    int i=0,ch;
    while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+'){a[i++]=1;} else if(ch=='-'){a[i++]=-1;} }
    fclose(f);
    if(i==N){ for(int j=0;j<N;j++){A[N+j]=a[j];besta[j]=a[j];} compute_all(); bestE=E; }
    else { for(int j=0;j<N;j++){a[j]=(rnd()&1)?1:-1;A[N+j]=a[j];} compute_all(); }
}
static void random_init(void){
    for(int i=0;i<N;i++){ a[i]=(rnd()&1)?1:-1; A[N+i]=a[i]; }
    compute_all();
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
static int key[N];
static int qsel(int *arr,int lo,int hi,int k){
    while(lo<hi){
        int pivot=arr[(lo+hi)>>1], i=lo, j=hi;
        while(i<=j){ while(arr[i]<pivot)i++; while(arr[j]>pivot)j--;
            if(i<=j){int t=arr[i];arr[i]=arr[j];arr[j]=t;i++;j++;} }
        if(k<=j) hi=j; else if(k>=i) lo=i; else return arr[k];
    }
    return arr[lo];
}
static double Hcum[N+1];

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):0;
    unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
    double tlimit = argc>3?atof(argv[3]):20.0;
    double p1 = argc>4?atof(argv[4]):10;
    double p2 = argc>5?atof(argv[5]):20;
    long long p3 = argc>6?atoll(argv[6]):20000;
    rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
    load_best();
    if(mode==9){ random_init(); for(int t=0;t<3;t++){ compute_BR(); for(int i=0;i<N;i++){ long long e0=E; flip(i); long long e1=E; flip(i); if(e1-e0!=(long long)D[i]) printf("MISMATCH i=%d D=%d true=%lld\n",i,D[i],e1-e0);} } printf("check done\n"); return 0;}
    clock_t t0=clock();
    long long steps=0, restarts=0;
    int tabu[N];
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        restarts++;
        if(mode==0){
            random_init();
            for(int i=0;i<N;i++) tabu[i]=0;
            long long localBest=E; long long noimp=0;
            for(long long it=1;;it++){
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
                tabu[bi]=it+(int)p1+rndi((int)(p2-p1+1));
                steps++;
                if(E<localBest){localBest=E;noimp=0;} else noimp++;
                record();
                if(noimp>p3) break;
                if((double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
            }
            descent();
        } else {
            double tau=p1;
            double s=0; for(int r=1;r<=N;r++){ s+=pow((double)r,-tau); Hcum[r]=s; }
            random_init();
            long long noimp=0;
            for(;;){
                compute_BR();
                for(int i=0;i<N;i++) key[i]=(D[i]+131072)*256+i;
                double u=rndd()*Hcum[N];
                int lo=1,hi=N;
                while(lo<hi){int mid=(lo+hi)>>1; if(Hcum[mid]<u) lo=mid+1; else hi=mid;}
                int pk=qsel(key,0,N-1,lo-1);
                flip(pk&255);
                steps++;
                if(E<bestE){record();noimp=0;} else noimp++;
                if(noimp>p3) break;
                if((double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
            }
            descent();
        }
    }
    printf("done steps=%lld restarts=%lld bestE=%lld score=%lld\n",steps,restarts,bestE,15842000000LL/bestE);
    return 0;
}
