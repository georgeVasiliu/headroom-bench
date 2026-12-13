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
static int descend(void){
    int steps=0;
    for(;;){
        all_gains();
        int bp=-1,bg=0;
        for(int p=0;p<N;p++) if(gain[p]<bg){bg=gain[p];bp=p;}
        if(bp<0) break;
        apply_flip(bp); Ecur+=bg; steps++;
    }
    return steps;
}
static void setseq(const int8_t*s){ for(int i=0;i<N;i++) A[N+i]=s[i]; }
static void getseq(int8_t*s){ for(int i=0;i<N;i++) s[i]=A[N+i]; }
static void random_seq(void){ for(int i=0;i<N;i++) A[N+i]=(rnd64()&1)?1:-1; }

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
    if(i<N) random_seq();
}
static void note(void){ if(Ecur<bestE){ bestE=Ecur; getseq(besta); } }

int main(int argc,char**argv){
    int algo=atoi(argv[1]);
    rs = 0x9E3779B97F4A7C15ULL ^ (strtoull(argv[2],0,10)+1)*0x2545F4914F6CDD1DULL;
    if(!rs) rs=88172645463325252ULL;
    long long total=atoll(argv[3]);
    const char*initf=argv[4]; const char*out=argv[5];
    double p1=argc>6?atof(argv[6]):0;
    double p2=argc>7?atof(argv[7]):0;
    double p3=argc>8?atof(argv[8]):0;
    if(strcmp(initf,"-")==0) random_seq(); else load_seq(initf);
    init_C(); bestE=Ecur; getseq(besta); save_best(out);

    if(algo==6){ /* tabu, correct */
        int tenure=(int)p1; if(tenure<1)tenure=10;
        long long restart_after=(long long)(p2>0?p2:1e18);
        static long long tabu[N];
        for(int i=0;i<N;i++) tabu[i]=0;
        long long lastimp=0;
        for(long long it=0;it<total;it++){
            all_gains();
            int bp=-1,bg=0;
            for(int p=0;p<N;p++){
                if(tabu[p]>it && !(Ecur+gain[p]<bestE)) continue;
                if(bp<0||gain[p]<bg){bg=gain[p];bp=p;}
            }
            if(bp<0){ bp=0; bg=gain[0]; for(int p=1;p<N;p++) if(gain[p]<bg){bg=gain[p];bp=p;} }
            apply_flip(bp); Ecur+=bg;
            tabu[bp]=it+tenure+rndint(3);
            if(Ecur<bestE){ bestE=Ecur; getseq(besta); lastimp=it; }
            else if(it-lastimp>restart_after){
                setseq(besta); int kk=2+rndint(4);
                for(int t=0;t<kk;t++) apply_flip(rndint(N));
                init_C(); for(int i=0;i<N;i++) tabu[i]=0; lastimp=it;
            }
            if((it&65535)==0) save_best(out);
        }
    } else if(algo==5){ /* memetic: uniform crossover + descent, steady state */
        int mu=(int)p1; if(mu<4) mu=20;
        double mrate = p2>0? p2 : 1.0/N;
        long long stallmax=(long long)(p3>0?p3:2000);
        int8_t *pop = malloc((size_t)mu*N);
        long long *pe = malloc(sizeof(long long)*mu);
        for(int i=0;i<mu;i++){
            random_seq(); init_C(); descend();
            getseq(pop+(size_t)i*N); pe[i]=Ecur; note();
        }
        long long stall=0;
        for(long long it=0; it<total; it++){
            /* tournament select two distinct parents */
            int a1=rndint(mu), a2=rndint(mu);
            int i1 = pe[a1]<pe[a2]? a1:a2;
            int b1=rndint(mu), b2=rndint(mu);
            int i2 = pe[b1]<pe[b2]? b1:b2;
            if(i2==i1) i2=(i1+1+rndint(mu-1))%mu;
            int8_t child[N];
            if(rnd64()&1){ /* uniform crossover */
                for(int i=0;i<N;i++) child[i] = (rnd64()&1)? pop[(size_t)i1*N+i] : pop[(size_t)i2*N+i];
            } else { /* two-point */
                int x=rndint(N), y=rndint(N); if(x>y){int t=x;x=y;y=t;}
                for(int i=0;i<N;i++) child[i] = (i>=x&&i<y)? pop[(size_t)i2*N+i] : pop[(size_t)i1*N+i];
            }
            for(int i=0;i<N;i++) if(urand()<mrate) child[i]=(int8_t)(-child[i]);
            setseq(child); init_C(); descend();
            long long ce=Ecur;
            if(ce<bestE){ bestE=ce; getseq(besta); save_best(out); stall=0; } else stall++;
            /* replace worst if better */
            int worst=0; for(int i=1;i<mu;i++) if(pe[i]>pe[worst]) worst=i;
            if(ce<pe[worst]){
                int dup=0;
                for(int i=0;i<mu;i++){ if(pe[i]==ce && memcmp(pop+(size_t)i*N,child,N)==0){dup=1;break;} }
                if(!dup){ getseq(pop+(size_t)worst*N); pe[worst]=ce; }
            }
            if(stall>stallmax){
                int worst2=0; for(int i=1;i<mu;i++) if(pe[i]>pe[worst2]) worst2=i;
                random_seq(); init_C(); descend();
                getseq(pop+(size_t)worst2*N); pe[worst2]=Ecur; note();
                stall=0;
            }
        }
        free(pop); free(pe);
    } else if(algo==3){ /* ILS adaptive */
        int k=(int)p1; if(k<1)k=1;
        long long stuckmax=(long long)(p2>0?p2:1000);
        descend(); note();
        long long stuck=0;
        for(long long it=0;it<total;it++){
            int8_t saved[N]; long long sE=Ecur; getseq(saved);
            int kk=1+rndint(k);
            for(int t=0;t<kk;t++) apply_flip(rndint(N));
            init_C(); descend();
            if(Ecur<=sE){ if(Ecur<bestE){bestE=Ecur;getseq(besta);save_best(out);} stuck=0; }
            else { stuck++; setseq(saved); init_C(); }
            if(stuck>stuckmax){ random_seq(); init_C(); descend(); note(); stuck=0; }
        }
    }
    init_C();
    fprintf(stderr,"algo=%d seed=%s bestE=%lld\n",algo,argv[2],bestE);
    save_best(out);
    printf("%lld\n",bestE);
    return 0;
}
