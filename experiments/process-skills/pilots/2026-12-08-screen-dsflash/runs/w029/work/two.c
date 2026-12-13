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
static int32_t S[NN], Md[NN], LOv[NN], N1v[NN];
static double tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static uint64_t rngs=12345;
static inline uint64_t xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}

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
static void scan(int32_t *dEs){
    int i,k,lim;
    for(i=0;i<NN;i++){ S[i]=0; Md[i]=0; }
    const int8_t*ap=a;
    for(k=1;k<NN;k+=2){
        int32_t ck=C[k];
        lim=NN-k;
        for(i=0;i<lim;i++){ S[i]+=(int32_t)ap[i+k]*ck; S[i+k]+=(int32_t)ap[i]*ck; }
    }
    for(k=2;k<NN;k+=2){
        int32_t ck=C[k]; int half=k>>1; lim=NN-k;
        for(i=0;i<lim;i++){ S[i]+=(int32_t)ap[i+k]*ck; S[i+k]+=(int32_t)ap[i]*ck; Md[i+half]+=(int32_t)ap[i]*(int32_t)ap[i+k]; }
    }
    for(i=0;i<NN;i++) dEs[i] = -4*(int32_t)ap[i]*S[i] + 4*N1v[i] + 8*LOv[i] + 8*Md[i];
}
static int32_t bestE;
static void save(void){
    FILE*f=fopen("/work/best_seq.txt","w");
    if(!f) return;
    for(int i=0;i<NN;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    printf("[%.1f] TWOOPT BEST E=%d score=%lld\n", now()-tstart, E, (long long)(15842000000LL/E)); fflush(stdout);
}
int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    if(argc>2) rngs=strtoull(argv[2],0,10)*2654435761ULL+7;
    tstart=now();
    {
        FILE*sf=fopen("/work/best_seq.txt","r");
        int ch,cnt=0; int8_t tmp[NN];
        if(sf){ while((ch=fgetc(sf))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<NN) tmp[cnt++]=(ch=='+'?1:-1);} } fclose(sf);}
        if(cnt!=NN){ printf("bad seed\n"); return 1; }
        memcpy(a,tmp,NN);
    }
    for(int i=0;i<NN;i++){ LOv[i]= i<N1-i? i : N1-i; N1v[i]= 2*i-N1; if(N1v[i]<0) N1v[i]=-N1v[i]; }
    fullE(); bestE=E;
    printf("start E=%d\n",E);
    static int32_t dEs[NN];
    /* 1-flip descent */
    for(;;){
        scan(dEs);
        int32_t md=0; int mi=-1;
        for(int i=0;i<NN;i++) if(dEs[i]<md){ md=dEs[i]; mi=i; }
        if(mi<0) break;
        delta(mi); applyD(mi); E+=md;
    }
    printf("after 1-flip descent E=%d\n",E);
    if(E<bestE){ bestE=E; save(); }
    long passes=0;
    for(;;){
        if(now()-tstart>=tlimit) break;
        int32_t gbest=0; int bi=-1,bj=-1;
        for(int i=0;i<NN;i++){
            delta(i); applyD(i);
            scan(dEs);
            for(int j=0;j<NN;j++){ if(j==i) continue; if(dEs[j]<gbest){ gbest=dEs[j]; bi=i; bj=j; } }
            delta(i); applyD(i); /* undo */
            passes++;
        }
        if(bi<0){ printf("2-flip local optimum E=%d\n",E); break; }
        delta(bi); applyD(bi); fullE();
        printf("2-flip move (%d,%d) -> E=%d\n",bi,bj,E); fflush(stdout);
        if(E<bestE){ bestE=E; save(); }
        /* then 1-flip descent */
        for(;;){
            scan(dEs);
            int32_t md=0; int mi=-1;
            for(int i=0;i<NN;i++) if(dEs[i]<md){ md=dEs[i]; mi=i; }
            if(mi<0) break;
            delta(mi); applyD(mi); E+=md;
            if(E<bestE){ bestE=E; save(); }
        }
        if(now()-tstart>=tlimit) break;
    }
    printf("DONE E=%d passes=%ld\n",E,passes);
    return 0;
}
