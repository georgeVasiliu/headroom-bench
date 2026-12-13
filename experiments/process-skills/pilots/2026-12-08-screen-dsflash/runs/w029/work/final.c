#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define NN 178
#define N1 (NN-1)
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
    int lo = i<N1-i ? i : N1-i;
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
/* fast all-neighborhood scan: dEs[i] = delta for flipping i */
static int32_t S[NN], Md[NN], LOv[NN], N1v[NN];
static void scan(int32_t *dEs){
    int i,k,lim;
    for(i=0;i<NN;i++){ S[i]=0; Md[i]=0; }
    const int8_t*ap=a;
    for(k=1;k<NN;k+=2){
        int32_t ck=C[k];
        lim=NN-k;
        for(i=0;i<lim;i++){
            S[i]  +=(int32_t)ap[i+k]*ck;
            S[i+k]+=(int32_t)ap[i]*ck;
        }
    }
    for(k=2;k<NN;k+=2){
        int32_t ck=C[k];
        int half=k>>1;
        lim=NN-k;
        for(i=0;i<lim;i++){
            S[i]  +=(int32_t)ap[i+k]*ck;
            S[i+k]+=(int32_t)ap[i]*ck;
            Md[i+half]+=(int32_t)ap[i]*(int32_t)ap[i+k];
        }
    }
    for(i=0;i<NN;i++){
        dEs[i] = -4*(int32_t)ap[i]*S[i] + 4*N1v[i] + 8*LOv[i] + 8*Md[i];
    }
}
static void save(void){
    FILE*f=fopen("/work/best_seq.txt","w");
    if(!f) return;
    for(int i=0;i<NN;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    FILE*g=fopen("/work/best_E.txt","w");
    if(g){fprintf(g,"%d\n",E); fclose(g);}
    printf("[%.1f] BEST E=%d score=%lld\n", now()-tstart, E, (long long)(15842000000LL/E)); fflush(stdout);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    if(argc>2) rngs = strtoull(argv[2],0,10)*2654435761ULL+1234567ULL;
    int VERB = getenv("VERB")?1:0;
    int tenlo = argc>3? atoi(argv[3]):6;
    int tenhi = argc>4? atoi(argv[4]):20;
    if(tenhi<tenlo) tenhi=tenlo;
    long staglim = argc>5? atol(argv[5]):20000;
    tstart=now();
    static int32_t tabu[NN];
    static int32_t dEs[NN];
    /* seed from file */
    if(argc>6){ for(int i=0;i<NN;i++) a[i]=(xr()&1)?1:-1; fullE(); bestE=E; memcpy(bestA,a,NN); }
    else {
        FILE*sf=fopen("/work/best_seq.txt","r");
        if(sf){
            int ch,cnt=0; int8_t tmp[NN];
            while((ch=fgetc(sf))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<NN) tmp[cnt++]=(ch=='+'?1:-1);} }
            fclose(sf);
            if(cnt==NN){ memcpy(a,tmp,NN); fullE();
                printf("seed E=%d\n",E);
                if(E<bestE){bestE=E; memcpy(bestA,a,NN);} }
        }
        if(bestE>=1<<29){ for(int i=0;i<NN;i++) a[i]=(xr()&1)?1:-1; fullE(); bestE=E; memcpy(bestA,a,NN); }
    }
    /* validate scan */
    {
        fullE();
        for(int i=0;i<NN;i++){ LOv[i]= i<N1-i? i : N1-i; N1v[i]= 2*i-N1; if(N1v[i]<0) N1v[i]=-N1v[i]; }
        int32_t sc[NN];
        scan(sc);
        for(int i=0;i<NN;i++){
            int32_t d1=delta(i);
            if(d1!=sc[i]){ printf("SCAN MISMATCH i=%d %d %d\n",i,d1,sc[i]); return 1; }
        }
        /* also validate E->delta consistency */
        printf("scan ok, seed E=%d\n",E); fflush(stdout);
    }
    long it=0, steps=0, noimp=0; int32_t roundbest=E;
    unsigned long rounds=0;
    for(int i=0;i<NN;i++) tabu[i]=0;
    while(1){
        if((steps&63)==0 && now()-tstart>=tlimit) break;
        scan(dEs);
        int32_t bd=1<<30; int bi=-1;
        for(int i=0;i<NN;i++){
            int allowed = (tabu[i]<=it) || (E+dEs[i]<bestE);
            if(allowed && dEs[i]<bd){ bd=dEs[i]; bi=i; }
        }
        it++; steps++;
        if(bi<0){ for(int i=0;i<NN;i++) tabu[i]=0; continue; }
        delta(bi); applyD(bi); E+=bd;
        {
            int ten = 1 + (int)rnd(2 + (int)rnd(12));
            tabu[bi] = it + ten;
        }
        if(E<bestE){
            /* polish with greedy descent */
            int pl=0;
            while(pl<400){
                scan(dEs);
                int32_t md=0; int mi=-1;
                for(int i=0;i<NN;i++) if(dEs[i]<md){ md=dEs[i]; mi=i; }
                if(mi<0) break;
                delta(mi); applyD(mi); E+=md; pl++;
            }
            bestE=E; memcpy(bestA,a,NN); save(); noimp=0; rounds++;
        } else {
          noimp++;
          if(noimp>40000+(int)rnd(40000)){
            noimp=0;
            if(rnd(5)==0){ for(int i=0;i<NN;i++) a[i]=(xr()&1)?1:-1; }
            else { memcpy(a,bestA,NN); int k=1+rnd(8); for(int t=0;t<k;t++){ int p=rnd(NN); delta(p); applyD(p);} }
            fullE();
            for(int i=0;i<NN;i++) tabu[i]=0;
            it+=200;
          }
        }
    }
    printf("DONE bestE=%d steps=%ld rate=%.0f/s\n",bestE,steps,steps/(now()-tstart));
    return 0;
}
