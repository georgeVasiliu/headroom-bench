#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 178
#define M 89
#define PN (3*N)

static signed char a[N];
static signed char P[PN];
static int C[N];      /* C[k], k=1..N-1 */
static int C2[N];
static long long Ecur;
static unsigned long long rs;
static inline unsigned long long rnd64(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs;
}
static inline int rndint(int n){ return (int)(rnd64() % (unsigned)n); }

static void setp(int i,int v){ a[i]=(signed char)v; P[N+i]=(signed char)v; }

static void init_C(void){
    for(int i=0;i<N;i++) P[N+i]=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=0;i+k<N;i++) s += (int)a[i]*a[i+k];
        C[k]=s; C2[k]=s*s;
    }
    Ecur=0; for(int k=1;k<N;k++) Ecur += (long long)C[k]*C[k];
}
static inline int dE_flip(int p){
    int ap=a[p];
    const signed char *b = P+N+p;
    int s=0;
    for(int k=1;k<N;k++){
        int dd = -2*ap*(int)(b[k]+b[-k]);
        s += 2*C[k]*dd + dd*dd;
    }
    return s;
}
static inline void apply_flip(int p){
    int ap=a[p];
    const signed char *b = P+N+p;
    for(int k=1;k<N;k++){
        int dd = -2*ap*(int)(b[k]+b[-k]);
        C[k]+=dd; C2[k]=C[k]*C[k];
    }
    setp(p,-ap);
}
static void recompute_E(void){ Ecur=0; for(int k=1;k<N;k++) Ecur+=(long long)C[k]*C[k]; }

static long long bestE; static signed char besta[N];
static void save_best(const char*path){
    FILE*f=fopen(path,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void load_seq(const char*path){
    FILE*f=fopen(path,"r"); int c,i=0;
    if(!f) return;
    while((c=fgetc(f))!=EOF && i<N){ if(c=='+'){a[i]=1;i++;} else if(c=='-'){a[i]=-1;i++;} }
    fclose(f);
    if(i<N) for(int j=0;j<N;j++) a[j]=(rnd64()&1)?1:-1;
}
static void random_seq(void){ for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1; }
static void skew_random(void){
    for(int i=0;i<M;i++){ int v=(rnd64()&1)?1:-1; a[M-1-i]=v; a[M+i]=((i&1)?v:-v); }
}
static void make_skew(void){ for(int i=0;i<M;i++){ int v=a[M-1-i]; a[M+i]=((i&1)?v:-v);} }

/* check skew property: odd correlations zero */
static void check_skew(void){
    int bad=0;
    for(int k=1;k<N;k+=2){ int s=0; for(int i=0;i+k<N;i++) s+=(int)a[i]*a[i+k]; if(s) bad++; }
    fprintf(stderr,"skew check: odd nonzero count=%d\n",bad);
}

static double exptab[2048];
static void setT(double T){
    for(int i=0;i<2048;i++) exptab[i]=exp(-(double)i/T);
}
static inline double urand(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

/* steepest descent: returns steps */
static int descend(void){
    int steps=0;
    int gain[N];
    for(;;){
        int bp=-1, bg=0;
        for(int p=0;p<N;p++){ int g=dE_flip(p); gain[p]=g; if(g<bg){bg=g;bp=p;} }
        if(bp<0) break;
        apply_flip(bp); Ecur+=bg; steps++;
    }
    return steps;
}

int main(int argc,char**argv){
    /* argv: algo seed total T0 T1 init out [param] */
    int algo=atoi(argv[1]);
    rs = 0x9E3779B97F4A7C15ULL ^ (strtoull(argv[2],0,10)+1)*0x2545F4914F6CDD1DULL;
    if(!rs) rs=88172645463325252ULL;
    long long total=atoll(argv[3]);
    double T0=atof(argv[4]), T1=atof(argv[5]);
    const char*initf=argv[6]; const char*out=argv[7];
    double param = argc>8? atof(argv[8]) : 0.0;
    int skewmode = (algo==10||algo==11);

    if(strcmp(initf,"-")==0){ if(skewmode) skew_random(); else random_seq(); }
    else { load_seq(initf); if(skewmode) make_skew(); }
    init_C();
    if(skewmode) check_skew();
    bestE=Ecur; memcpy(besta,a,N);
    save_best(out);

    if(algo==0||algo==1||algo==10||algo==11){
        /* SA: algo 0 free geom, 1 free const, 10 skew geom, 11 skew const */
        double T = (algo==1||algo==11)? T0 : T0;
        setT(T);
        long long lastT=0;
        int cyc = (int)param;
        long long cycstart=0;
        for(long long it=0; it<total; it++){
            if((it-lastT)>=200000){
                lastT=it;
                if(algo==0||algo==10){
                    double frac=(double)it/(double)total;
                    T=T0*pow(T1/T0,frac);
                    setT(T);
                } else if(cyc>0 && (it-cycstart)>=cyc){
                    /* reheat cycle: restart from best, T back to T0 */
                    cycstart=it;
                    memcpy(a,besta,N); init_C();
                    T=T0; setT(T);
                }
            }
            int p, d;
            if(skewmode){
                int j=rndint(M); int p1=j, p2=N-1-j;
                int d1=dE_flip(p1); apply_flip(p1);
                int d2=dE_flip(p2); apply_flip(p2);
                d=d1+d2;
                if(d>0 && (d>=2048 || urand()>exptab[d])){ apply_flip(p1); apply_flip(p2); continue; }
            } else {
                p=rndint(N); d=dE_flip(p);
                if(d>0 && (d>=2048 || urand()>exptab[d])) continue;
                apply_flip(p);
            }
            Ecur+=d;
            if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); }
        }
    } else if(algo==2){
        /* multi-start steepest descent */
        int run=0;
        while(1){
            if(run>0){ random_seq(); init_C(); }
            int st=descend();
            if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); save_best(out); }
            run++;
            if(run>=total) break;
        }
    } else if(algo==3){
        /* ILS: descent, kick k random flips, descent, accept if better or with prob */
        descend();
        if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); save_best(out);}
        int k=(int)param; if(k<1) k=2;
        int iters=(int)total;
        for(int it=0;it<iters;it++){
            signed char saved[N]; long long sE=Ecur;
            memcpy(saved,a,N);
            for(int t=0;t<k;t++){ int p=rndint(N); int d=dE_flip(p); apply_flip(p); Ecur+=d; }
            descend();
            if(Ecur<=sE){
                if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); save_best(out); }
            } else {
                memcpy(a,saved,N); init_C();
            }
        }
    } else if(algo==4){
        /* tabu search: full neighbourhood, tenure = param */
        int tenure = (int)param; if(tenure<1) tenure=10;
        int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
        long long iters=total;
        int gain[N];
        for(long long it=0; it<iters; it++){
            int bp=-1,bg=0;
            for(int p=0;p<N;p++){
                int g=dE_flip(p);
                if(tabu[p]>it && !(Ecur+g<bestE)) continue;
                if(g<bg){ bg=g; bp=p; }
            }
            if(bp<0){ /* all tabu: pick least bad */
                int best2=0; bp=0;
                for(int p=0;p<N;p++){ int g=dE_flip(p); if(best2==0||g<best2){best2=g;bp=p;} }
                bg=best2;
            }
            apply_flip(bp); Ecur+=bg;
            tabu[bp]=it+tenure;
            if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); save_best(out); }
        }
    }
    recompute_E();
    fprintf(stderr,"algo=%d seed=%s bestE=%lld\n",algo,argv[2],bestE);
    save_best(out);
    printf("%lld\n",bestE);
    return 0;
}
