#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 100
#define MAXCAP 4000
static int cap,smb;
static int pool[MAXCAP],npool;
static int poolidx[MAXCAP+1];
static int primes[16],npr;
static unsigned int sstamp[2*MAXCAP+10];
static unsigned int *pstamp;
static unsigned int gen=0;
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int evalscore(int*v){
    gen++; int cnt=0;
    for(int i=0;i<N;i++){long ai=v[i];
        for(int j=i;j<N;j++){
            int s=(int)(ai+v[j]); if(sstamp[s]!=gen){sstamp[s]=gen;cnt++;}
            long p=ai*v[j]; if(pstamp[p]!=gen){pstamp[p]=gen;cnt++;}
        }}
    return cnt;
}
static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static void buildpool(void){
    int pr[]={2,3,5,7,11,13,17,19,23,29,31};npr=0;
    for(int i=0;i<11&&pr[i]<=smb;i++)primes[npr++]=pr[i];
    npool=0;
    for(int n=1;n<=cap;n++){
        int m=n;
        for(int k=0;k<npr;k++){int p=primes[k];while(m%p==0)m/=p;}
        if(m==1)pool[npool++]=n;
    }
    for(int i=0;i<=cap;i++)poolidx[i]=-1;
    for(int i=0;i<npool;i++)poolidx[pool[i]]=i;
}
int main(int argc,char**argv){
    cap=atoi(argv[1]);smb=atoi(argv[2]);double tlimit=atof(argv[3]);unsigned seed=atoi(argv[4]);
    const char*out=argv[5]; const char*init=(argc>6)?argv[6]:NULL;
    srand(seed);
    pstamp=malloc(sizeof(unsigned int)*((long)cap*cap+10));
    buildpool();
    fprintf(stderr,"cap=%d smb=%d pool=%d\n",cap,smb,npool);
    if(npool<N)return 1;
    int best[N],cur[N],cand[N];
    if(init){
        FILE*f=fopen(init,"r");for(int i=0;i<N;i++)if(fscanf(f,"%d",&cur[i])!=1)return 1;fclose(f);
        int ok=1;for(int i=0;i<N;i++)if(cur[i]<1||cur[i]>cap||poolidx[cur[i]]<0)ok=0;
        if(!ok){for(int i=0;i<N;i++)cur[i]=pool[i];}
    } else for(int i=0;i<N;i++)cur[i]=pool[i];
    int cursc=evalscore(cur);
    memcpy(best,cur,sizeof(cur));int bestsc=cursc;
    double t0=now();long iters=0;
    while(now()-t0<tlimit){
        double el=now()-t0; double T=3.0*(1.0-el/tlimit)+0.25;
        memcpy(cand,cur,sizeof(cur));
        int i=rand()%N, ok=1, nv;
        if(rand()%2){
            nv=pool[rand()%npool];
        } else {
            int x=cur[i];
            int p=primes[rand()%npr], q=primes[rand()%npr];
            long y=(long)x*p;
            if(y%q) continue;
            y/=q;
            if(y<1||y>cap||poolidx[y]<0) continue;
            nv=(int)y;
        }
        for(int k=0;k<N;k++) if(cand[k]==nv){ok=0;break;}
        if(!ok) continue;
        cand[i]=nv;
        if((rand()&7)==0){
            int i2=rand()%N; int nv2;
            if(rand()%2) nv2=pool[rand()%npool];
            else { int x=cand[i2],p=primes[rand()%npr],q=primes[rand()%npr]; long y=(long)x*p; if(y%q) nv2=-1; else {y/=q; nv2=(y<1||y>cap)?-1:(int)y;} if(nv2>0&&poolidx[nv2]<0) nv2=-1; }
            if(nv2>0&&i2!=i){ ok=1; for(int k=0;k<N;k++) if(cand[k]==nv2){ok=0;break;} if(ok) cand[i2]=nv2; }
        }
        int sc=evalscore(cand);iters++;
        double d=sc-cursc;
        if(d<=0||(rand()/(double)RAND_MAX)<exp(-d/T)){
            memcpy(cur,cand,sizeof(cur));cursc=sc;
            if(sc<bestsc){bestsc=sc;memcpy(best,cur,sizeof(cur));}
        }
        if((iters&0x3FFFF)==0&&cursc>bestsc+25){memcpy(cur,best,sizeof(best));cursc=bestsc;}
    }
    fprintf(stderr,"iters=%ld best=%d\n",iters,bestsc);
    qsort(best,N,sizeof(int),cmpint);
    FILE*f=fopen(out,"w");for(int i=0;i<N;i++)fprintf(f,"%d\n",best[i]);fclose(f);
    return 0;
}
