#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static int E;
static unsigned long long rngstate;
static inline unsigned long long xrand(){unsigned long long x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rnd(int n){return (int)(xrand()%(unsigned)n);}

static void recompute(){
    E=0;
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
        C[k]=c; E+=c*c;
    }
}
static int energy(){int e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=c*c;}return e;}
static inline int delta(int j){
    int aj=a[j];
    long long d=0;
    for(int k=1;k<N;k++){
        int s=0;
        if(j+k<N) s+=a[j+k];
        if(j-k>=0) s+=a[j-k];
        int dc=-2*aj*s;
        d += 2*(long long)C[k]*dc + (long long)dc*dc;
    }
    return (int)d;
}
static inline void flip(int j){
    int aj=a[j];
    for(int k=1;k<N;k++){
        int s=0;
        if(j+k<N) s+=a[j+k];
        if(j-k>=0) s+=a[j-k];
        int dc=-2*aj*s;
        E += 2*C[k]*dc + dc*dc;
        C[k]+=dc;
    }
    a[j]=-aj;
}
static void savebest(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    double limit = argc>1?atof(argv[1]):10.0;
    const char*out = argc>2?argv[2]:"best.txt";
    rngstate = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
    clock_t start=clock();
    int bestE=1<<30; int besta[N];
    long long restarts=0;
    while((double)(clock()-start)/CLOCKS_PER_SEC < limit){
        for(int i=0;i<N;i++) a[i]= (rnd(2)?1:-1);
        a[0]=1;
        recompute();
        // steepest descent
        for(;;){
            int bj=-1,bd=0;
            for(int j=0;j<N;j++){
                int d=delta(j);
                if(d<bd){bd=d;bj=j;}
            }
            if(bj<0) break;
            flip(bj);
        }
        restarts++;
        if(E<bestE){
            bestE=E; memcpy(besta,a,sizeof(a));
            savebest(out);
            fprintf(stderr,"restart %lld best E=%d\n",restarts,bestE);
            fflush(stderr);
        }
    }
    fprintf(stderr,"done restarts=%lld bestE=%d\n",restarts,bestE);
    memcpy(a,besta,sizeof(a)); savebest(out);
    printf("%d\n",bestE);
    return 0;
}
