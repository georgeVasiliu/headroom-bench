#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }
static inline double rnd01(void){ return (double)(nx()>>11)*(1.0/9007199254740992.0); }

static int a[N], C[N]; static long long E;
static int bestA[N]; static long long bestE;

static long long evalE(int*arr){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=arr[i]*arr[i+k]; e+=(long long)c*c; }
    return e;
}
static void recalc(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;} E=evalE(a); }

static int dc[N];
static inline long long trymove(int*pos,int kk){
    for(int k=1;k<N;k++) dc[k]=0;
    for(int i=0;i<kk;i++){
        int j=pos[i], aj=a[j];
        for(int k=1;k<N;k++){
            int s=0;
            if(j-k>=0) s+=a[j-k];
            if(j+k<N) s+=a[j+k];
            dc[k] += -2*aj*s;
        }
    }
    long long d=0;
    for(int k=1;k<N;k++) d += 2LL*C[k]*dc[k] + (long long)dc[k]*dc[k];
    return d;
}
static inline void apply(int*pos,int kk){
    for(int k=1;k<N;k++) C[k]+=dc[k];
    for(int i=0;i<kk;i++) a[pos[i]]=-a[pos[i]];
    /* E updated by caller */
}

static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

int main(int argc,char**argv){
    rs=88172645463325252ULL;
    if(argc>1) rs^=(unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim=argc>2?atof(argv[2]):10.0;
    double T0=argc>3?atof(argv[3]):15.0;
    double Tf=argc>4?atof(argv[4]):0.1;
    int kmax=argc>5?atoi(argv[5]):2;
    long iters=argc>6?atol(argv[6]):3000000;
    const char*out=argc>7?argv[7]:"pair_best.txt";
    /* seed */
    FILE*f=fopen("constr_best.txt","rb"); int i=0,ch;
    while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+')bestA[i++]=1; else if(ch=='-')bestA[i++]=-1;} fclose(f);
    memcpy(a,bestA,sizeof(a)); recalc(); bestE=E;
    printf("seed E=%lld\n",bestE);
    clock_t t0=clock(); int cyc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        memcpy(a,bestA,sizeof(a)); recalc();
        int kick=1+(int)(r32()%6);
        {int pos[8]; for(int q=0;q<kick;q++){pos[q]=(int)(r32()%N);} 
         long long d=trymove(pos,kick); apply(pos,kick); E+=d;}
        double lr=log(Tf/T0);
        for(long it=0;it<iters;it++){
            double T=T0*exp(lr*(double)it/(double)iters);
            int kk=1+(int)(r32()%(unsigned)kmax);
            int pos[8];
            for(int q=0;q<kk;q++){ int v; int dup; do{ v=(int)(r32()%N); dup=0; for(int z=0;z<q;z++) if(pos[z]==v) dup=1; }while(dup); pos[q]=v; }
            long long d=trymove(pos,kk);
            int keep;
            if(d<=0) keep=1; else keep=(rnd01()<exp(-(double)d/T));
            if(keep){ apply(pos,kk); E+=d; if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(bestA));} }
        }
        cyc++;
        printf("cyc %d bestE=%lld score=%lld\n",cyc,bestE,15842000000LL/bestE); fflush(stdout);
        save(out);
    }
    printf("FINAL bestE=%lld score=%lld\n",bestE,15842000000LL/bestE);
    save(out);
    return 0;
}
