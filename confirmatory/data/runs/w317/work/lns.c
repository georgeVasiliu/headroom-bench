#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <emmintrin.h>

#define N 178
#define N1 (N-1)
#define PADN 400
static int n=N;
static int a[N],c[N];
static long long E;
static int bestA[N]; static long long bestE;
static int16_t af[PADN], rvp[PADN], cv[256];
static const char*out="/work/best_lns.txt";

static inline double rnd01(void){return (double)rand()/((double)RAND_MAX+1.0);}
static inline int rndi(int m){return (int)(rnd01()*m);}
static double cpu_now(void){return (double)clock()/CLOCKS_PER_SEC;}
static void save_best(void){ FILE*f=fopen(out,"w"); for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void rebuild(void){
    for(int i=0;i<PADN;i++){af[i]=0;rvp[i]=0;}
    for(int i=0;i<n;i++){af[i]=(int16_t)a[i];rvp[n-1-i]=(int16_t)a[i];}
    for(int k=1;k<n;k++) cv[k-1]=(int16_t)c[k];
    for(int k=n-1;k<256;k++) cv[k]=0;
}
static void recompute(void){ E=0; for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];c[k]=s;E+=(long long)s*s;} rebuild(); }
static inline int hsum(__m128i v){int32_t t[4];_mm_storeu_si128((__m128i*)t,v);return t[0]+t[1]+t[2]+t[3];}
static inline long long delta_of(int j){
    const int16_t*p1=af+j+1; const int16_t*p2=rvp+(n-j);
    __m128i s1a=_mm_setzero_si128(),s1b=_mm_setzero_si128(),sc=_mm_setzero_si128();
    for(int k=0;k<N1;k+=8){
        __m128i cc=_mm_loadu_si128((const __m128i*)(cv+k));
        __m128i x=_mm_loadu_si128((const __m128i*)(p1+k));
        __m128i y=_mm_loadu_si128((const __m128i*)(p2+k));
        s1a=_mm_add_epi32(s1a,_mm_madd_epi16(cc,x));
        s1b=_mm_add_epi32(s1b,_mm_madd_epi16(cc,y));
        sc=_mm_add_epi32(sc,_mm_madd_epi16(x,y));
    }
    int s1=hsum(s1a)+hsum(s1b); int corr=hsum(sc);
    return -4LL*a[j]*s1+4LL*N1+8LL*corr;
}
static inline long long flip_update(int j){
    int aj=a[j]; long long d=0;
    for(int k=1;k<n;k++){
        int x=0; if(j+k<n)x+=a[j+k]; if(j-k>=0)x+=a[j-k];
        int dk=-2*aj*x;
        d += 2LL*c[k]*dk + (long long)dk*dk;
        c[k]+=dk;
    }
    a[j]=-a[j]; E+=d; return d;
}
static long long descent(long long maxSteps){
    static long long d[N];
    long long st=0;
    rebuild();
    while(st<maxSteps){
        for(int j=0;j<n;j++) d[j]=delta_of(j);
        long long bd=0; int bj=-1,nt=0;
        for(int j=0;j<n;j++){
            if(d[j]<bd){bd=d[j];bj=j;nt=1;}
            else if(d[j]==bd&&bj>=0){nt++; if(rndi(nt)==0)bj=j;}
        }
        if(bj<0) break;
        flip_update(bj); rebuild(); st++;
    }
    rebuild();
    return st;
}
int main(int argc,char**argv){
    double tlimit=argc>1?atof(argv[1]):10.0;
    unsigned seed=argc>2?(unsigned)atoi(argv[2]):1u;
    int S=argc>3?atoi(argv[3]):14;
    int kick=argc>4?atoi(argv[4]):6;
    if(argc>5) out=argv[5];
    srand(seed);
    double t0=cpu_now();
    for(int i=0;i<n;i++) a[i]=(rand()&1)?1:-1;
    if(argc>6){ FILE*f=fopen(argv[6],"r"); int ch,idx=0; while((ch=fgetc(f))!=EOF&&idx<n){if(ch=='+')a[idx++]=1;else if(ch=='-')a[idx++]=-1;} fclose(f); }
    recompute();
    descent(1000000);
    bestE=E; memcpy(bestA,a,sizeof(int)*n);
    fprintf(stderr,"init E=%lld\n",bestE);
    long long tours=0; int pos[N];
    int lim=1<<S;
    while(cpu_now()<t0+tlimit){
        /* choose random subset */
        for(int i=0;i<n;i++) pos[i]=i;
        for(int i=0;i<S;i++){ int j=i+rndi(n-i); int t=pos[i];pos[i]=pos[j];pos[j]=t; }
        unsigned int mask=0, bestMask=0;
        long long tourBest=E;
        for(int i=1;i<lim;i++){
            int b=__builtin_ctz(i);
            flip_update(pos[b]);
            mask ^= (1u<<b);
            if(E<tourBest){tourBest=E;bestMask=mask;}
        }
        /* restore start */
        for(int b=0;b<S;b++) if(mask>>b&1) flip_update(pos[b]);
        for(int b=0;b<S;b++) if(bestMask>>b&1) flip_update(pos[b]);
        tours++;
        if(E<bestE){
            bestE=E; memcpy(bestA,a,sizeof(int)*n); save_best();
            fprintf(stderr,"[%.1fs] E=%lld tours=%lld\n",cpu_now()-t0,bestE,tours);
        } else {
            /* kick to escape */
            for(int q=0;q<kick;q++){ flip_update(rndi(n)); }
            descent(1000000);
            if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);save_best();
                fprintf(stderr,"[%.1fs] E=%lld (kick) tours=%lld\n",cpu_now()-t0,bestE,tours);}
        }
    }
    printf("bestE=%lld score=%lld tours=%lld\n",bestE,15842000000LL/bestE,tours);
    memcpy(a,bestA,sizeof(int)*n); recompute(); save_best();
    return 0;
}
