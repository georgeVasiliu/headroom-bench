#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NK (N-1)
#define OFF N
#define APL (3*N)

static int a[N];
static int ap[APL];
static int C[NK+1];
static int dE[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static int Ecur,bestE;
static int besta[N];
static char fname[256];

static void computeC(void){
    for(int i=0;i<N;i++) ap[OFF+i]=a[i];
    for(int k=1;k<=NK;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s;}
    Ecur=0; for(int k=1;k<=NK;k++) Ecur+=C[k]*C[k];
}
static void save(void){
    FILE*f=fopen(fname,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void allDelta(void){
    for(int i=0;i<N;i++){
        int ai=a[i],P=0,R=0;
        const int *lo=ap+OFF+i;
        for(int k=1;k<=NK;k++){
            int s=lo[-k]+lo[k];
            P+=C[k]*s; R+=s*s;
        }
        dE[i]=-4*ai*P+4*R;
    }
}
static inline void flip(int i){
    Ecur+=dE[i];
    a[i]=-a[i]; ap[OFF+i]=a[i];
    int ai=a[i];
    for(int k=1;k<=NK;k++){
        int s=ap[OFF+i-k]+ap[OFF+i+k];
        C[k]+= 2*ai*s;
    }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 7;
    strcpy(fname, argc>3? argv[3] : "best.txt");
    clock_t t0=clock();
    bestE=1<<30;
    FILE *f=fopen(fname,"r");
    if(f){
        char buf[512]; int n=0;
        while(fgets(buf,sizeof buf,f)){
            for(char*p=buf;*p;p++){ if(*p=='+'){ if(n<N)a[n++]=1; } else if(*p=='-'){ if(n<N)a[n++]=-1; } }
        }
        fclose(f);
        if(n==N){ computeC(); if(Ecur<bestE){bestE=Ecur; memcpy(besta,a,sizeof a);} }
    }
    int tabu[N];
    long long totalMoves=0;
    int runs=0;
    double lastPrint=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        if(el-lastPrint>5.0){ lastPrint=el; fprintf(stderr,"t=%.0f bestE=%d runs=%d moves=%lld\n",el,bestE,runs,totalMoves); }
        runs++;
        /* base choice */
        int mode = rnd(100);
        if(mode<55 && bestE<(1<<30)){
            memcpy(a,besta,sizeof a);
            int m = 1 + rnd(45);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else if(mode<85 && bestE<(1<<30)){
            memcpy(a,besta,sizeof a);
            int m = 2 + rnd(8);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else {
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
        }
        computeC();
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
        memset(tabu,0,sizeof tabu);
        int ten1 = 4 + rnd(20);
        int ten2 = ten1 + 4 + rnd(20);
        int K = 4000 + rnd(20000);
        int lastImp = 0;
        for(int it=0; it<K; it++){
            totalMoves++;
            if((totalMoves&255)==0){
                el=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el>tlimit) goto done;
            }
            allDelta();
            int bi=-1,bv=1<<30;
            for(int i=0;i<N;i++){
                if(tabu[i]>it && !(Ecur+dE[i]<bestE)) continue;
                if(dE[i]<bv){bv=dE[i];bi=i;}
            }
            if(bi<0) bi=rnd(N);
            flip(bi);
            tabu[bi]=it+ten1+rnd(ten2-ten1+1);
            if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();lastImp=it;}
            else if(it-lastImp>2000 && it>3000) break;
        }
    }
done:
    fprintf(stderr,"FINAL bestE=%d score=%lld runs=%d moves=%lld\n",bestE,(long long)(15842000000LL/bestE),runs,totalMoves);
    return 0;
}
