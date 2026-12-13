#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define N 178
#define PN (3*N)

static int8_t A[PN];
static int32_t C[N];
static int32_t gain[N];
static int32_t W[N];      /* weights */
static int32_t WC[N];     /* W[k]*C[k] */
static long long Ecur;    /* true energy */
static long long Fcur;    /* weighted objective */
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd64()%(unsigned)n); }

static void init_C(void){
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=0;i+k<N;i++) s += (int)A[N+i]*A[N+i+k];
        C[k]=s;
    }
    Ecur=0; Fcur=0;
    for(int k=1;k<N;k++){ Ecur += (long long)C[k]*C[k]; WC[k]=W[k]*C[k]; Fcur += (long long)W[k]*C[k]*C[k]; }
}
static void all_gains(void){
    for(int p=0;p<N;p++) gain[p]=0;
    const int8_t *ap=A+N;
    for(int k=1;k<N;k++){
        int wk=W[k], wck=WC[k];
        const int8_t *up=A+N+k, *dn=A+N-k;
        for(int p=0;p<N;p++){
            int s=(int)up[p]+(int)dn[p];
            gain[p] += 4*s*(wk*s - wck*(int)ap[p]);
        }
    }
}
static inline void apply_flip(int p){
    int av=A[N+p];
    for(int k=1;k<N;k++){
        int s=(int)A[N+p+k]+(int)A[N+p-k];
        int dd=-2*av*s;
        C[k]+=dd;
        int old=C[k]-dd;
        Fcur += (long long)W[k]*( (long long)C[k]*C[k] - (long long)old*old );
        WC[k]=W[k]*C[k];
    }
    A[N+p]=(int8_t)(-av);
}
static long long bestE; static int8_t besta[N];
static void save_best(const char*path){
    FILE*f=fopen(path,"w"); if(!f)return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void load_seq(const char*path){
    FILE*f=fopen(path,"r"); if(!f)return;
    int c,i=0; while((c=fgetc(f))!=EOF&&i<N){ if(c=='+'){A[N+i]=1;i++;} else if(c=='-'){A[N+i]=-1;i++;} }
    fclose(f);
    if(i<N) for(int j=0;j<N;j++) A[N+j]=(rnd64()&1)?1:-1;
}
static void random_seq(void){ for(int i=0;i<N;i++) A[N+i]=(rnd64()&1)?1:-1; }

int main(int argc,char**argv){
    int algo=atoi(argv[1]);
    rs = 0x9E3779B97F4A7C15ULL ^ (strtoull(argv[2],0,10)+1)*0x2545F4914F6CDD1DULL;
    if(!rs) rs=88172645463325252ULL;
    long long total=atoll(argv[3]);
    const char*initf=argv[4]; const char*out=argv[5];
    int tenure=argc>6?atoi(argv[6]):10;
    long long period=argc>7?atoll(argv[7]):2000;
    double wmax=argc>8?atof(argv[8]):20.0;
    if(strcmp(initf,"-")==0) random_seq(); else load_seq(initf);
    for(int k=0;k<N;k++) W[k]=1;
    init_C(); bestE=Ecur; for(int i=0;i<N;i++) besta[i]=A[N+i]; save_best(out);

    static long long tabu[N];
    for(int i=0;i<N;i++) tabu[i]=0;
    long long lastF=Fcur, lastimp=0;
    for(long long it=0;it<total;it++){
        all_gains();
        int bp=-1,bg=0;
        for(int p=0;p<N;p++){
            if(tabu[p]>it && !(Fcur+gain[p]<lastF)) continue;
            if(bp<0||gain[p]<bg){bg=gain[p];bp=p;}
        }
        if(bp<0){ bp=0; bg=gain[0]; for(int p=1;p<N;p++) if(gain[p]<bg){bg=gain[p];bp=p;} }
        apply_flip(bp); Fcur+=bg;
        tabu[bp]=it+tenure+rndint(3);
        if(Ecur<bestE){ bestE=Ecur; for(int i=0;i<N;i++) besta[i]=A[N+i]; save_best(out); }
        if(Fcur<lastF){ lastF=Fcur; lastimp=it; }
        else if(it-lastimp>period){
            /* GLS: penalise shift with largest |C_k| (relative to weight) */
            int ks=-1; double bestu=-1;
            for(int k=1;k<N;k++){
                double u = fabs((double)C[k])/(double)W[k];
                if(u>bestu){ bestu=u; ks=k; }
            }
            if(ks>0 && W[ks]<(int)wmax){
                W[ks]++;
                WC[ks]=W[ks]*C[ks];
                Fcur += (long long)C[ks]*C[ks];
            } else {
                /* reset weights, restart from best */
                for(int k=0;k<N;k++) W[k]=1;
                for(int i=0;i<N;i++) A[N+i]=besta[i];
                init_C();
                for(int i=0;i<N;i++) tabu[i]=0;
            }
            lastF=Fcur; lastimp=it;
        }
    }
    init_C();
    fprintf(stderr,"bestE=%lld\n",bestE);
    save_best(out);
    printf("%lld\n",bestE);
    return 0;
}
