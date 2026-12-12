#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <immintrin.h>

#define SZ 600
static int N=178;
static int8_t a[256];
static int8_t ap[SZ];        /* ap[t]=a[t] for 0<=t<N else 0 */
static int8_t ra[SZ];        /* ra[t]=a[N-1-t] for 0<=t<N else 0 */
static int16_t C[SZ];        /* C[k], C[0]=0, C[k]=0 for k>=N */
static long long E;

static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static void setup_pad(void){
    memset(ap,0,sizeof ap); memset(ra,0,sizeof ra);
    for(int t=0;t<N;t++){ap[t]=a[t];ra[t]=a[N-1-t];}
    C[0]=0; for(int k=N;k<SZ;k++) C[k]=0;
}
static void recompute(void){
    memset(C,0,sizeof C);
    E=0;
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=(int16_t)c;E+=(long long)c*c;}
    setup_pad();
}
static inline void doflip(int i){
    int ai=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        if(i+k<N)s+=a[i+k];
        if(i-k>=0)s+=a[i-k];
        int nc=C[k]-2*ai*s;
        E+=(long long)nc*nc-(long long)C[k]*C[k];
        C[k]=(int16_t)nc;
    }
    a[i]=-ai;
    ap[i]=a[i]; ra[N-1-i]=a[i];
}

static inline long long evald(int i){
    const int8_t *P = ap + i + 1;
    const int8_t *Q = ra + (N-1-i) + 1;
    __m512i ai16 = _mm512_set1_epi16(a[i]);
    __m512i acc = _mm512_setzero_si512();
    __m512i ones = _mm512_set1_epi16(1);
    for(int b=0;b<192;b+=32){
        __m512i p = _mm512_cvtepi8_epi16(_mm256_loadu_si256((const __m256i*)(P+b)));
        __m512i q = _mm512_cvtepi8_epi16(_mm256_loadu_si256((const __m256i*)(Q+b)));
        __m512i u = _mm512_add_epi16(p,q);
        __m512i t = _mm512_mullo_epi16(u,ai16);
        __m512i t2 = _mm512_mullo_epi16(t,t);
        __m512i cv = _mm512_loadu_si512((const void*)(C+1+b));
        __m512i tc = _mm512_mullo_epi16(t,cv);
        __m512i diff = _mm512_sub_epi16(t2,tc);
        acc = _mm512_add_epi32(acc,_mm512_madd_epi16(diff,ones));
    }
    long long s=0; int32_t tmp[16]; _mm512_storeu_si512(tmp,acc);
    for(int j=0;j<16;j++) s+=tmp[j];
    return 4*s;
}

static long long bestE; static int8_t besta[256]; static const char*outfile;
static void savebest(void){FILE*f=fopen(outfile,"w");if(!f)return;for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static uint64_t rs; static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}

int main(int argc,char**argv){
    double tlimit=atof(argv[1]);
    rs=(uint64_t)atoll(argv[2]);
    outfile=argv[3];
    int tmin=atoi(argv[4]),tspan=atoi(argv[5]);
    int stagmul=argc>6?atoi(argv[6]):300;
    double t0=now();
    bestE=1LL<<60;
    static int8_t el[8][256]; static long long elE[8]; int nel=0;
    static int tabu[256];
    if(argc>7){
        FILE*f=fopen(argv[7],"r");
        if(f){char buf[8192];int n=0;while(fgets(buf,sizeof buf,f)){for(char*q=buf;*q;q++){if(*q=='+'||*q=='-'){a[n++]=(*q=='+')?1:-1;if(n>=N)break;}}if(n>=N)break;}
            fclose(f); if(n>=N){recompute();bestE=E;memcpy(besta,a,N);savebest();memcpy(el[nel],a,N);elE[nel]=E;nel++;fprintf(stderr,"seed E=%lld\n",E);}}
    }
    int restart=0;
    while(now()-t0<tlimit){
        if(restart>0&&nel>0&&(rnd()%100)>14){
            memcpy(a,el[rnd()%nel],N);
            int kbits=2+rnd()%14;
            for(int t=0;t<kbits;t++){int i=rnd()%N;a[i]=-a[i];}
            recompute();
        } else {
            for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
            recompute();
        }
        memset(tabu,0,sizeof(tabu));
        long long localbest=E; static int8_t locala[256]; memcpy(locala,a,N);
        long long lastimp=0;
        long long staglim=(long long)stagmul*N;
        for(long long iter=1;;iter++){
            if((iter&63)==0&&now()-t0>=tlimit)break;
            long long bd=1LL<<62;int bi=-1;
            for(int i=0;i<N;i++){
                long long d=evald(i);
                if(tabu[i]>iter&&!(E+d<localbest))continue;
                if(d<bd||(d==bd&&(rnd()&1))){bd=d;bi=i;}
            }
            if(bi<0)bi=rnd()%N;
            doflip(bi);
            tabu[bi]=(int)(iter+tmin+(int)(rnd()%tspan));
            if(E<localbest){localbest=E;memcpy(locala,a,N);lastimp=iter;
                if(E<bestE){bestE=E;memcpy(besta,a,N);savebest(); {int dup=0;for(int q=0;q<nel;q++)if(elE[q]==E&&!memcmp(el[q],a,N))dup=1; if(!dup){if(nel<8){memcpy(el[nel],a,N);elE[nel]=E;nel++;}else{int w=0;for(int q=1;q<8;q++)if(elE[q]>elE[w])w=q; if(E<elE[w]){memcpy(el[w],a,N);elE[w]=E;}}} }
                    fprintf(stderr,"[%.1fs] E=%lld F=%.4f score=%lld\n",now()-t0,E,(double)N*N/(2.0*E),15842000000LL/E);}
            }
            if(iter-lastimp>staglim){
                {int dup=0;for(int q=0;q<nel;q++)if(elE[q]==localbest&&!memcmp(el[q],locala,N))dup=1;
                 if(!dup){if(nel<8){memcpy(el[nel],locala,N);elE[nel]=localbest;nel++;}
                 else{int w=0;for(int q=1;q<8;q++)if(elE[q]>elE[w])w=q;if(localbest<elE[w]){memcpy(el[w],locala,N);elE[w]=localbest;}}}}
                memcpy(a,locala,N);recompute();break;}
        }
        restart++;
    }
    fprintf(stderr,"DONE bestE=%lld F=%.5f score=%lld restarts=%d\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,restart);
    return 0;
}
