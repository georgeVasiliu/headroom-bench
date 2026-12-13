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
static inline double urand(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static void init_C(void){
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=0;i+k<N;i++) s += (int)A[N+i]*A[N+i+k];
        C[k]=s;
    }
    Ecur=0; for(int k=1;k<N;k++) Ecur += (long long)C[k]*C[k];
}
/* vectorized full-neighbourhood gains */
static void all_gains(void){
    for(int p=0;p<N;p++) gain[p]=0;
    const int8_t *ap = A+N;
    for(int k=1;k<N;k++){
        int Ck=C[k];
        const int8_t *up = A+N+k, *dn = A+N-k;
        for(int p=0;p<N;p++){
            int s = (int)up[p] + (int)dn[p];
            gain[p] += 4*s*(s - Ck*(int)ap[p]);
        }
    }
}
static inline int dE_flip(int p){
    const int8_t *ap = A+N+p;
    int s=0;
    for(int k=1;k<N;k++){
        int dd = -2*(int)ap[0]*((int)ap[k]+(int)ap[-k]);
        s += 2*C[k]*dd + dd*dd;
    }
    return s;
}
static inline void apply_flip(int p){
    int av=A[N+p];
    for(int k=1;k<N;k++){
        int s = (int)A[N+p+k]+(int)A[N+p-k];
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
static void snapshot(void){ for(int i=0;i<N;i++) besta[i]=A[N+i]; }

static int descend(void){
    int steps=0;
    for(;;){
        all_gains();
        int bp=-1, bg=0;
        for(int p=0;p<N;p++) if(gain[p]<bg){ bg=gain[p]; bp=p; }
        if(bp<0) break;
        apply_flip(bp); Ecur+=bg; steps++;
    }
    return steps;
}

int main(int argc,char**argv){
    int algo=atoi(argv[1]);
    rs = 0x9E3779B97F4A7C15ULL ^ (strtoull(argv[2],0,10)+1)*0x2545F4914F6CDD1DULL;
    if(!rs) rs=88172645463325252ULL;
    long long total=atoll(argv[3]);
    const char*initf=argv[4]; const char*out=argv[5];
    double p1 = argc>6? atof(argv[6]) : 0.0;   /* tenure / kick / T */
    double p2 = argc>7? atof(argv[7]) : 0.0;   /* restart threshold */
    double p3 = argc>8? atof(argv[8]) : 0.0;

    if(strcmp(initf,"-")==0) random_seq(); else load_seq(initf);
    init_C();
    bestE=Ecur; snapshot(); save_best(out);

    /* sanity: compare all_gains with dE_flip */
    if(getenv("CHK")){
        all_gains();
        for(int p=0;p<N;p++){ int d=dE_flip(p); if(d!=gain[p]){ fprintf(stderr,"GAIN MISMATCH p=%d %d %d\n",p,d,gain[p]); return 1; } }
        fprintf(stderr,"gains ok E=%lld\n",Ecur);
    }

    if(algo==2){ /* multistart descent */
        for(long long r=0;r<total;r++){
            if(r>0){ random_seq(); init_C(); }
            descend();
            if(Ecur<bestE){ bestE=Ecur; snapshot(); save_best(out); }
        }
    } else if(algo==3){ /* ILS: kick k flips, descend, accept if <= current, restart if stuck */
        int k=(int)p1; if(k<1)k=1;
        long long stuck=0, stuckmax=(long long)(p2>0?p2:1e18);
        descend(); if(Ecur<bestE){bestE=Ecur;snapshot();save_best(out);}
        for(long long it=0;it<total;it++){
            int8_t saved[N]; long long sE=Ecur;
            for(int i=0;i<N;i++) saved[i]=A[N+i];
            for(int t=0;t<k;t++){ int p=rndint(N); apply_flip(p); }
            init_C();
            descend();
            if(Ecur<=sE){
                if(Ecur<bestE){ bestE=Ecur; snapshot(); save_best(out); stuck=0; }
                else stuck++;
            } else { stuck++;
                for(int i=0;i<N;i++) A[N+i]=saved[i];
                init_C();
            }
            if(stuck>stuckmax){ /* restart from random */
                random_seq(); init_C(); descend();
                if(Ecur<bestE){bestE=Ecur;snapshot();save_best(out);}
                stuck=0;
            }
        }
    } else if(algo==4){ /* tabu search with restarts */
        int tenure=(int)p1; if(tenure<1) tenure=10;
        long long restart_after=(long long)(p2>0?p2:1e18);
        int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
        long long lastimp=0;
        for(long long it=0;it<total;it++){
            all_gains();
            int bp=-1, bg=0;
            for(int p=0;p<N;p++){
                int g=gain[p];
                if(tabu[p]>it && !(Ecur+g<bestE)) continue;
                if(g<bg){ bg=g; bp=p; }
            }
            if(bp<0){
                /* pick min over all */
                int b2=gain[0]; bp=0;
                for(int p=1;p<N;p++) if(gain[p]<b2){b2=gain[p];bp=p;}
                bg=b2;
            }
            apply_flip(bp); Ecur+=bg;
            int ten = tenure + rndint(3);
            tabu[bp]=it+ten;
            if(Ecur<bestE){ bestE=Ecur; snapshot(); save_best(out); lastimp=it; }
            else if(it-lastimp>restart_after){
                /* perturb best and continue */
                for(int i=0;i<N;i++) A[N+i]=besta[i];
                int kk=2+rndint(4);
                for(int t=0;t<kk;t++) apply_flip(rndint(N));
                init_C();
                for(int i=0;i<N;i++) tabu[i]=0;
                lastimp=it;
            }
        }
    }
    init_C();
    fprintf(stderr,"algo=%d seed=%s bestE=%lld\n",algo,argv[2],bestE);
    save_best(out);
    printf("%lld\n",bestE);
    return 0;
}
