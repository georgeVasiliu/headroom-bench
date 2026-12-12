#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 178
static int bestE;
static int bestSeq[N];
static char bestName[256];

static int g_[30000];

static void scan(int *g,int m,const char*name){
    if(m<N) return;
    static long long *E=NULL; static int *b=NULL,*pre=NULL; static int cap=0;
    if(m+1>cap){ cap=m+1; E=realloc(E,sizeof(long long)*cap); b=realloc(b,sizeof(int)*cap); pre=realloc(pre,sizeof(int)*(2*cap+2)); }
    for(int r=0;r<m;r++) E[r]=0;
    for(int k=1;k<N;k++){
        int len=N-k;
        for(int i=0;i<m;i++) b[i]=g[i]*g[(i+k)%m];
        pre[0]=0;
        for(int i=0;i<2*m;i++) pre[i+1]=pre[i]+b[i%m];
        for(int r=0;r<m;r++){ int c=pre[r+len]-pre[r]; E[r]+=(long long)c*c; }
    }
    for(int r=0;r<m;r++) if(E[r]<bestE){
        bestE=(int)E[r];
        for(int i=0;i<N;i++) bestSeq[i]=g[(r+i)%m];
        snprintf(bestName,sizeof(bestName),"%s r=%d",name,r);
        printf("new best E=%d  %s\n",bestE,bestName);
    }
}

int main(int argc,char**argv){
    int PMAX = argc>1?atoi(argv[1]):5000;
    bestE=1<<30;
    char *comp=malloc(PMAX+1); memset(comp,0,PMAX+1);
    int *primes=malloc(sizeof(int)*PMAX); int np=0;
    for(int i=2;i<=PMAX;i++) if(!comp[i]){ primes[np++]=i; for(long long j=(long long)i*i;j<=PMAX;j+=i) comp[j]=1; }
    for(int pi=0;pi<np;pi++){
        int p=primes[pi]; if(p<N+1) continue;
        /* Legendre symbol */
        char *q=malloc(p); memset(q,0,p);
        for(long long i=1;i<p;i++) q[(i*i)%p]=1;
        char name[128];
        for(int z=0;z<2;z++){
            for(int i=0;i<p;i++) g_[i]= (i==0)? (z?1:-1) : (q[i]?1:-1);
            snprintf(name,sizeof(name),"Leg(p=%d,z=%d)",p,z);
            scan(g_,p,name);
        }
        /* zero-dropped: length p-1 cyclic */
        for(int i=0;i<p-1;i++) g_[i]= q[i+1]?1:-1;
        snprintf(name,sizeof(name),"LegDrop(p=%d)",p);
        scan(g_,p-1,name);
        free(q);
    }
    printf("BEST E=%d score=%lld name=%s\n",bestE,15842000000LL/bestE,bestName);
    FILE*f=fopen("/work/best_alg.txt","w");
    for(int i=0;i<N;i++) fputc(bestSeq[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    return 0;
}
