#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 178
static int bestE;
static int bestSeq[N];
static char bestName[256];

static int g_[3000000];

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

        /* extra algebraic families */
        if(p%6==1){
            char *in=malloc(p); memset(in,0,p);
            for(long long x=1;x<p;x++){ long long y=x; for(int t=0;t<5;t++) y=(y*x)%p; in[y]=1; }
            for(int i=0;i<p;i++) g_[i]= in[i]?1:-1;
            snprintf(name,sizeof(name),"Sextic(p=%d)",p); scan(g_,p,name);
            free(in);
        }
        if(p%4==1){
            char *in=malloc(p); memset(in,0,p);
            for(long long x=1;x<p;x++){ long long y=x; for(int t=0;t<3;t++) y=(y*x)%p; in[y]=1; }
            for(int i=0;i<p;i++) g_[i]= in[i]?1:-1;
            snprintf(name,sizeof(name),"Quartic(p=%d)",p); scan(g_,p,name);
            free(in);
        }
        if(comp[p]==0 && p>=11 && comp[p+2]==0 && (long long)p*(p+2)>=N && (long long)p*(p+2)<=PMAX){
            int q=p+2, m=p*q;
            char *r1=malloc(p),*r2=malloc(q);
            memset(r1,0,p); memset(r2,0,q);
            for(long long x=1;x<p;x++) r1[(x*x)%p]=1;
            for(long long x=1;x<q;x++) r2[(x*x)%q]=1;
            int *gg=malloc(sizeof(int)*m);
            for(int i=0;i<m;i++){
                int s1=(i%p==0)?1:(r1[i%p]?1:-1);
                int s2=(i%q==0)?1:(r2[i%q]?1:-1);
                gg[i]=s1*s2;
            }
            snprintf(name,sizeof(name),"Jacobi(p=%d,q=%d)",p,q);
            scan(gg,m,name);
            free(r1);free(r2);free(gg);
        }

    }
    printf("BEST E=%d score=%lld name=%s\n",bestE,15842000000LL/bestE,bestName);
    FILE*f=fopen("/work/best_alg2.txt","w");
    for(int i=0;i<N;i++) fputc(bestSeq[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    return 0;
}
