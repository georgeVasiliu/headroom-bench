#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NP 179

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }

static int n;              /* window length: 178 or 179 */
static int a[NP], C[NP];
static long long E;
static int bestA[N]; static long long bestE;

static long long evalE(int*arr,int m){
    long long e=0;
    for(int k=1;k<m;k++){ int c=0; for(int i=0;i<m-k;i++) c+=arr[i]*arr[i+k]; e+=(long long)c*c; }
    return e;
}
static void recalc(void){
    for(int k=1;k<n;k++){ int c=0; for(int i=0;i<n-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
    E=evalE(a,n);
}
/* apply simultaneous flip of positions p and q (q=-1 means none) */
static inline long long flip2(int p,int q){
    long long d=0;
    int ap=a[p], aq = (q>=0)? a[q]:0;
    for(int k=1;k<n;k++){
        int dc=0;
        if(p-k>=0) dc += -2*ap*a[p-k];
        if(p+k<n)  dc += -2*ap*a[p+k];
        if(q>=0){
            if(q-k>=0) dc += -2*aq*a[q-k];
            if(q+k<n)  dc += -2*aq*a[q+k];
        }
        d += 2LL*C[k]*dc + (long long)dc*dc;
        C[k]+=dc;
    }
    a[p]=-ap; if(q>=0) a[q]=-aq;
    return d;
}
static inline long long probe2(int p,int q){
    long long d=0;
    int ap=a[p], aq=(q>=0)?a[q]:0;
    for(int k=1;k<n;k++){
        int dc=0;
        if(p-k>=0) dc += -2*ap*a[p-k];
        if(p+k<n)  dc += -2*ap*a[p+k];
        if(q>=0){
            if(q-k>=0) dc += -2*aq*a[q-k];
            if(q+k<n)  dc += -2*aq*a[q+k];
        }
        d += 2LL*C[k]*dc + (long long)dc*dc;
    }
    return d;
}
static void setfree(int*f){ /* f[0..89] */
    for(int p=0;p<=89;p++){
        a[p]=f[p];
        if(p>=1&&p<=88) a[178-p] = ((p+1)&1)? -f[p] : f[p];
        if(p==0) a[178] = -f[0];
    }
    recalc();
}
static void getfree(int*f){ for(int p=0;p<=89;p++) f[p]=a[p]; }

int main(int argc,char**argv){
    rs=88172645463325252ULL;
    if(argc>1) rs^=(unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim=argc>2?atof(argv[2]):10.0;
    int ten0=argc>3?atoi(argv[3]):6, ten1=argc>4?atoi(argv[4]):16;
    long stag=argc>5?atol(argv[5]):1500;
    n = argc>6?atoi(argv[6]):178;
    const char*out=argc>7?argv[7]:"skewtabu_best.txt";
    int f[90], bf[90];
    bestE=1LL<<60;
    clock_t t0=clock();
    long long delta[90]; int pp[90],qq[90];
    for(int p=0;p<=89;p++){
        pp[p]=p;
        qq[p] = (p>=1&&p<=88)? 178-p : ((p==0 && n==179)? 178 : -1);
        if(p==89) qq[p]=-1;
    }
    int cyc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        for(int p=0;p<=89;p++) f[p]=(nx()&1)?1:-1;
        setfree(f);
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(bestA)); }
        int tabu[90]; for(int p=0;p<90;p++) tabu[p]=0;
        long since=0;
        for(long it=1; since<stag; it++){
            for(int p=0;p<90;p++) delta[p]=probe2(pp[p],qq[p]);
            int bp=-1; long long bd=0;
            for(int p=0;p<90;p++){
                if(tabu[p]>it && !(E+delta[p]<bestE)) continue;
                if(bp<0||delta[p]<bd){bp=p;bd=delta[p];}
            }
            if(bp<0) bp=(int)(r32()%90);
            flip2(pp[bp],qq[bp]);
            E+=delta[bp];
            tabu[bp]=it+ten0+(int)(r32()%(unsigned)(ten1-ten0+1));
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(bestA)); since=0;
                printf("  it=%ld bestE=%lld score=%lld\n",it,bestE,15842000000LL/bestE); fflush(stdout);
                FILE*g=fopen(out,"w"); for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
            } else since++;
        }
        cyc++;
    }
    printf("FINAL bestE=%lld score=%lld n=%d cyc=%d\n",bestE,15842000000LL/bestE,n,cyc);
    FILE*g=fopen(out,"w"); for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
    return 0;
}
