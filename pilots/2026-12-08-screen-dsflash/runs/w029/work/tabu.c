#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define NN 178
static int8_t a[NN];
static int32_t C[NN];
static int32_t E;
static int32_t D[NN];
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline uint32_t rnd(uint32_t n){ return (uint32_t)((xr()>>33)%n); }
static double tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static int32_t bestE=1<<30; static int8_t bestA[NN];

static void fullE(void){
    int k,i; int32_t e=0;
    for(k=1;k<NN;k++){ int32_t c=0; for(i=0;i+k<NN;i++) c+=(int32_t)a[i]*a[i+k]; C[k]=c; e+=c*c;}
    E=e;
}
static inline int32_t delta(int i){
    int x2=-2*(int)a[i];
    int lo = i<NN-1-i ? i : NN-1-i;
    int32_t dE=0; int k;
    const int8_t*ap=a;
    for(k=1;k<=lo;k++){
        int d = x2*(ap[i-k]+ap[i+k]);
        dE += 2*C[k]*d + d*d;
        D[k]=d;
    }
    for(k=lo+1;k<=i;k++){
        int d = x2*(int)ap[i-k];
        dE += 2*C[k]*d + d*d;
        D[k]=d;
    }
    for(k=lo+1;k<NN-i;k++){
        int d = x2*(int)ap[i+k];
        dE += 2*C[k]*d + d*d;
        D[k]=d;
    }
    return dE;
}
static inline void applyD(int i){
    int k; for(k=1;k<=i;k++) C[k]+=D[k];
    for(k=i+1;k<NN-i;k++) C[k]+=D[k];
    a[i]=-a[i];
}
static void save(void){
    FILE*f=fopen("/work/best_seq.txt","w");
    if(!f) return;
    for(int i=0;i<NN;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    FILE*g=fopen("/work/best_E.txt","w");
    if(g){fprintf(g,"%d\n",E); fclose(g);}
    printf("[%.1f] BEST E=%d  score=%lld\n", now()-tstart, E, (long long)(15842000000LL/E)); fflush(stdout);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    if(argc>2) rngs = strtoull(argv[2],0,10)*2654435761ULL+1234567ULL;
    int tenlo = argc>3? atoi(argv[3]):8;
    int tenhi = argc>4? atoi(argv[4]):20;
    tstart=now();
    static int32_t tabu[NN];
    static int32_t dEs[NN];
    /* seed */
    FILE*sf=fopen("/work/best_seq.txt","r");
    if(sf){
        int ch,cnt=0; int8_t tmp[NN];
        while((ch=fgetc(sf))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<NN) tmp[cnt++]=(ch=='+'?1:-1);} }
        fclose(sf);
        if(cnt==NN){ memcpy(a,tmp,NN); fullE(); if(E<bestE) bestE=E; printf("seed E=%d\n",E);}
    }
    if(bestE>1<<29){ for(int i=0;i<NN;i++) a[i]=(xr()&1)?1:-1; fullE(); bestE=E; }
    long it=0, steps=0;
    int noimp=0;
    for(int i=0;i<NN;i++) tabu[i]=0;
    while(now()-tstart<tlimit){
        /* one tabu step */
        int32_t bd=1<<30; int bi=-1;
        for(int i=0;i<NN;i++){
            int32_t d=delta(i);
            dEs[i]=d;
            int allowed = (tabu[i]<=it) || (E+d<bestE);
            if(allowed && d<bd){ bd=d; bi=i; }
        }
        it++; steps++;
        if(bi<0){ /* all tabu: clear */
            for(int i=0;i<NN;i++) tabu[i]=0; continue;
        }
        delta(bi); applyD(bi); E+=bd;
        tabu[bi] = it + tenlo + (int)rnd(tenhi-tenlo+1);
        if(E<bestE){ bestE=E; memcpy(bestA,a,NN); save(); noimp=0; }
        else noimp++;
        if(noimp > 3000 + (int)rnd(3000)){
            /* diversify: restart from random, or from best perturbed */
            noimp=0;
            if(rnd(3)==0){ for(int i=0;i<NN;i++) a[i]=(xr()&1)?1:-1; }
            else { memcpy(a,bestA,NN); int k=2+rnd(8); for(int t=0;t<k;t++){ int p=rnd(NN); delta(p); applyD(p); } }
            fullE();
            for(int i=0;i<NN;i++) tabu[i]=0;
            it+=50;
        }
    }
    printf("DONE bestE=%d steps=%ld\n",bestE,steps);
    return 0;
}
