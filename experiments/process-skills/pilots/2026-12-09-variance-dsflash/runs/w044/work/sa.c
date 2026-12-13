#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 100
#define MAXCAP 4000

static int cap, smb;
static int pool[MAXCAP]; static int npool;
static unsigned int sstamp[2*MAXCAP+10];
static unsigned int pstamp[ (long)MAXCAP*MAXCAP+10 ];
static unsigned int gen=0;
static int a[N];

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static int evalscore(int *v){
    gen++;
    int cnt=0;
    for(int i=0;i<N;i++){
        long ai=v[i];
        for(int j=i;j<N;j++){
            int s=(int)(ai+v[j]);
            if(sstamp[s]!=gen){sstamp[s]=gen;cnt++;}
            long p=ai*v[j];
            if(pstamp[p]!=gen){pstamp[p]=gen;cnt++;}
        }
    }
    return cnt;
}

static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}

static int buildpool(void){
    int primes[]={2,3,5,7,11,13,17,19,23,29,31};
    npool=0;
    for(int n=1;n<=cap;n++){
        int m=n,ok=1;
        for(unsigned k=0;k<sizeof(primes)/sizeof(int);k++){
            int p=primes[k]; if(p>smb) break;
            while(m%p==0) m/=p;
        }
        if(m==1) ok=1; else ok=0;
        if(ok) pool[npool++]=n;
    }
    return npool;
}

int main(int argc,char**argv){
    cap=atoi(argv[1]); smb=atoi(argv[2]);
    double tlimit=atof(argv[3]); unsigned seed=atoi(argv[4]); const char*out=argv[5];
    srand(seed);
    buildpool();
    fprintf(stderr,"cap=%d smb=%d pool=%d\n",cap,smb,npool);
    if(npool<N){fprintf(stderr,"pool too small\n");return 1;}
    int best[N]; int bestsc=1<<30;
    int cur[N];
    // init: take first N pool entries
    for(int i=0;i<N;i++) cur[i]=pool[i];
    int cursc=evalscore(cur);
    memcpy(best,cur,sizeof(cur)); bestsc=cursc;
    double t0=now();
    long iters=0;
    // greedy descent phase then SA
    double T=8.0;
    while(now()-t0<tlimit){
        // random swap
        int i=rand()%N;
        int j=rand()%npool;
        int old=cur[i];
        int nv=pool[j];
        // ensure distinct
        int dup=0; for(int k=0;k<N;k++) if(cur[k]==nv){dup=1;break;}
        if(dup) continue;
        cur[i]=nv;
        int sc=evalscore(cur);
        iters++;
        double d=sc-cursc;
        if(d<=0 || (rand()/(double)RAND_MAX) < exp(-d/T)){
            cursc=sc;
            if(sc<bestsc){bestsc=sc; memcpy(best,cur,sizeof(cur));
                if(bestsc<=0) break;}
        } else {
            cur[i]=old;
        }
        // cooling / reheating
        double el=now()-t0;
        T = 6.0*(1.0-el/tlimit) + 0.4;
        if(((iters&0xFFFF)==0) && cursc>bestsc+40){ memcpy(cur,best,sizeof(best)); cursc=bestsc; }
    }
    fprintf(stderr,"iters=%ld best=%d\n",iters,bestsc);
    qsort(best,N,sizeof(int),cmpint);
    FILE*f=fopen(out,"w");
    for(int i=0;i<N;i++) fprintf(f,"%d\n",best[i]);
    fclose(f);
    return 0;
}
