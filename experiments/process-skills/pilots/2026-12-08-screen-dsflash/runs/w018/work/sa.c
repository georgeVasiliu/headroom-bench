#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 33
#define M 65          /* dy index: dy+32, dy in [-32,32] */
static int p[N];
static unsigned char cnt[32*65];
static int cost;     /* sum max(0,c-1) = 528 - distinct */

static inline void addp(int dx,int dy){
    unsigned char *c=&cnt[(dx-1)*65 + dy+32];
    if(*c) cost++;
    (*c)++;
}
static inline void remp(int dx,int dy){
    unsigned char *c=&cnt[(dx-1)*65 + dy+32];
    (*c)--;
    if(*c) cost--;
}

static void recompute(void){
    memset(cnt,0,sizeof cnt);
    cost=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++) addp(j-i,p[j]-p[i]);
}

static void savebest(int *bp,int c){
    char path[256];
    sprintf(path,"/work/best_%d.txt", c);
    FILE*f=fopen(path,"wb");
    if(!f) return;
    for(int i=0;i<N;i++) fprintf(f,"%d ",bp[i]+1);
    fprintf(f,"\n");
    fclose(f);
}

static inline void pair1(int i,int j,int add){
    int i1 = i<j?i:j, j1 = i<j?j:i;
    if(add) addp(j1-i1,p[j1]-p[i1]); else remp(j1-i1,p[j1]-p[i1]);
}
static inline void pairs(int a,int b,int add){
    for(int j=0;j<N;j++) if(j!=a) pair1(a,j,add);
    for(int j=0;j<N;j++) if(j!=a&&j!=b) pair1(b,j,add);
}

int main(int argc,char**argv){
    unsigned seed = argc>1?(unsigned)atoi(argv[1]):1;
    double Tstart = argc>2?atof(argv[2]):1.5;
    double Tend   = argc>3?atof(argv[3]):0.05;
    long iters    = argc>4?atol(argv[4]):20000000L;
    srand(seed);
    for(int i=0;i<N;i++) p[i]=i;
    for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=p[i];p[i]=p[j];p[j]=t;}
    recompute();
    int best=cost; int bestp[N]; memcpy(bestp,p,sizeof p);
    if(best<=60) savebest(bestp,best);
    for(long it=0; it<iters; it++){
        double frac=(double)it/(double)iters;
        double T=Tstart*pow(Tend/Tstart,frac);
        int a=rand()%N,b=rand()%N;
        if(a==b) continue;
        if(a>b){int t=a;a=b;b=t;}
        int c0=cost;
        pairs(a,b,0);
        int t=p[a]; p[a]=p[b]; p[b]=t;
        pairs(a,b,1);
        int delta=cost-c0;
        int acc = (delta<=0) || ((double)rand()/(double)RAND_MAX < exp(-(double)delta/T));
        if(!acc){
            pairs(a,b,0);
            t=p[a]; p[a]=p[b]; p[b]=t;
            pairs(a,b,1);
        }
        if(cost<best){
            best=cost; memcpy(bestp,p,sizeof p);
            savebest(bestp,best);
            if(best==0){ fprintf(stderr,"FOUND cost 0 seed %u it %ld\n",seed,it); break; }
        }
    }
    fprintf(stderr,"seed %u final best %d\n",seed,best);
    return 0;
}
