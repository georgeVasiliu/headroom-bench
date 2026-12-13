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
static double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0);}
static double tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static int32_t bestE=1<<30; static int8_t bestA[NN];
static long totalflips=0;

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
    printf("[%.1f] newbest E=%d  score=%lld\n", now()-tstart, E, (long long)(15842000000LL/E));
}
static void noteE(void){
    if(E<bestE){ bestE=E; memcpy(bestA,a,NN); save(); }
}
/* steepest descent polish: returns when no improvement */
static void descend(void){
    for(;;){
        int bi=-1; int32_t bd=0; int i;
        for(i=0;i<NN;i++){
            int32_t d=delta(i);
            if(d<bd){ bd=d; bi=i; }
        }
        totalflips+=NN;
        if(bi<0) break;
        delta(bi); applyD(bi); E+=bd;
    }
}

static void perturb(int k){
    while(k>0){
        int i=rnd(NN);
        delta(i); applyD(i); E+=D[0]*0; /* E updated below */
        k--;
    }
}
/* need E correct: use doflip */
static void doflip(int i){ int32_t d=delta(i); applyD(i); E+=d; totalflips++; }

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    if(argc>2) rngs = strtoull(argv[2],0,10)*2654435761ULL+1234567ULL;
    int L = argc>3? atoi(argv[3]) : 200000;
    tstart=now();
    int32_t *hist = malloc(sizeof(int32_t)*L);
    long round=0;
    /* seed seed-sequence if provided */
    int seeded=0;
    FILE*sf=fopen("/work/best_seq.txt","r");
    if(sf){
        int ch,cnt=0; int8_t tmp[NN];
        while((ch=fgetc(sf))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<NN) tmp[cnt++]=(ch=='+'?1:-1); } }
        fclose(sf);
        if(cnt==NN){ memcpy(a,tmp,NN); fullE(); seeded=1;
            if(E<bestE){bestE=E; memcpy(bestA,a,NN);}
            printf("loaded seed E=%d\n",E);
        }
    }
    while(now()-tstart < tlimit){
        round++;
        /* start: random or perturbed best */
        int mode = (seeded && (rnd(4)!=0)) ? 1 : 0;
        if(mode==1 && bestE< (1<<29)){
            memcpy(a,bestA,NN); fullE();
            int k = 3 + rnd(20);
            for(int t=0;t<k;t++) doflip(rnd(NN));
        } else {
            for(int i=0;i<NN;i++) a[i]=(xr()&1)?1:-1;
            fullE();
        }
        for(int v=0;v<L;v++) hist[v]=E;
        long v=0;
        long runlen = 2000000 + rnd(8000000);
        for(long it=0; it<runlen && now()-tstart<tlimit; it++){
            int i=rnd(NN);
            int32_t d=delta(i);
            int32_t nE=E+d;
            totalflips++;
            if(nE<=E || nE<=hist[v]){
                applyD(i); E=nE;
                if(E<bestE){ bestE=E; memcpy(bestA,a,NN); save(); }
            }
            hist[v]=E; v++; if(v>=L) v=0;
        }
        /* polish */
        descend();
        if(E<bestE){ bestE=E; memcpy(bestA,a,NN); save(); }
    }
    printf("DONE best E=%d flips=%ld (%.2fM/s)\n",bestE,totalflips, totalflips/1e6/(now()-tstart));
    return 0;
}
