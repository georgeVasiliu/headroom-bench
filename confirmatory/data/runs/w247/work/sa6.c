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
static long long Ecur;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd64()%(unsigned)n); }

static void init_C(void){
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=0;i+k<N;i++) s += (int)A[N+i]*A[N+i+k];
        C[k]=s;
    }
    Ecur=0; for(int k=1;k<N;k++) Ecur += (long long)C[k]*C[k];
}
static void all_gains(void){
    for(int p=0;p<N;p++) gain[p]=0;
    const int8_t *ap=A+N;
    for(int k=1;k<N;k++){
        int Ck=C[k];
        const int8_t *up=A+N+k, *dn=A+N-k;
        for(int p=0;p<N;p++){
            int s=(int)up[p]+(int)dn[p];
            gain[p] += 4*s*(s - Ck*(int)ap[p]);
        }
    }
}
static inline void apply_flip(int p){
    int av=A[N+p];
    for(int k=1;k<N;k++){
        int s=(int)A[N+p+k]+(int)A[N+p-k];
        C[k] += -2*av*s;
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
    rs = 0x9E3779B97F4A7C15ULL ^ (strtoull(argv[1],0,10)+1)*0x2545F4914F6CDD1DULL;
    if(!rs) rs=88172645463325252ULL;
    long long total=atoll(argv[2]);
    const char*initf=argv[3]; const char*out=argv[4];
    if(strcmp(initf,"-")==0) random_seq(); else load_seq(initf);
    init_C(); bestE=Ecur; for(int i=0;i<N;i++) besta[i]=A[N+i]; save_best(out);

    static long long tabu[N];
    long long done=0;
    int phase=0;
    while(done<total){
        phase++;
        int tenure = 8 + rndint(9);
        long long plen = 150000 + rndint(150000);
        if(plen > total-done) plen = total-done;
        for(int i=0;i<N;i++) tabu[i]=0;
        long long base = done;
        long long phasebestE=Ecur; int8_t phasebest[N]; for(int i=0;i<N;i++) phasebest[i]=A[N+i];
        int improved=0;
        for(long long t=0;t<plen;t++){
            all_gains();
            long long it=base+t;
            int bp=-1,bg=0;
            for(int p=0;p<N;p++){
                if(tabu[p]>it && !(Ecur+gain[p]<bestE)) continue;
                if(bp<0||gain[p]<bg){bg=gain[p];bp=p;}
            }
            if(bp<0){ bp=0; bg=gain[0]; for(int p=1;p<N;p++) if(gain[p]<bg){bg=gain[p];bp=p;} }
            apply_flip(bp); Ecur+=bg;
            tabu[bp]=it+tenure+rndint(3);
            if(Ecur<phasebestE){ phasebestE=Ecur; for(int i=0;i<N;i++) phasebest[i]=A[N+i]; }
            if(Ecur<bestE){ bestE=Ecur; for(int i=0;i<N;i++) besta[i]=A[N+i]; save_best(out); improved=1; }
        }
        done+=plen;
        /* next phase: start from global best with a random kick */
        for(int i=0;i<N;i++) A[N+i]=besta[i];
        int kick = 2 + rndint(11);
        if(!improved) kick = 4 + rndint(16);
        for(int t=0;t<kick;t++) apply_flip(rndint(N));
        init_C();
        fprintf(stderr,"phase %d done=%lld bestE=%lld tenure=%d kick=%d\n",phase,done,bestE,tenure,kick);
    }
    init_C();
    fprintf(stderr,"FINAL bestE=%lld\n",bestE);
    save_best(out);
    printf("%lld\n",bestE);
    return 0;
}
