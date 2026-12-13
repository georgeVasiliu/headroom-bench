#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178

static int bestA[N]; static long long bestE=1LL<<60; static char bestname[128];

static long long evalE(int*arr,int n){
    long long e=0;
    for(int k=1;k<n;k++){ int c=0; for(int i=0;i<n-k;i++) c+=arr[i]*arr[i+k]; e+=(long long)c*c; }
    return e;
}
static void consider(int*s,int period,int start,const char*name){
    int a[N];
    for(int i=0;i<N;i++) a[i]=s[(start+i)%period];
    long long e=evalE(a,N);
    if(e<bestE){ bestE=e; memcpy(bestA,a,sizeof(a));
        snprintf(bestname,sizeof(bestname),"%s p=%d st=%d",name,period,start);
        printf("best %lld F=%.3f  %s\n",e,178.0*178.0/(2.0*e),bestname); fflush(stdout);
    }
}
static int isprime(int n){ if(n<2)return 0; for(int d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
static long long pw(long long b,long long e,long long m){ long long r=1; b%=m; while(e){ if(e&1) r=r*b%m; b=b*b%m; e>>=1;} return r; }

int main(void){
    /* Legendre sequences for all primes */
    for(int p=60;p<=420;p++){
        if(!isprime(p)) continue;
        int *s=malloc(sizeof(int)*p);
        for(int lp=0;lp<2;lp++){
            for(int i=1;i<p;i++) s[i] = (pw(i,(p-1)/2,p)==1)?1:-1;
            s[0]= lp? -1:1;
            for(int st=0;st<p;st++) consider(s,p,st,"legendre");
        }
        /* multiplicative shifts (Galois) */
        for(int d=2;d<p && d<20;d++){
            for(int lp=0;lp<2;lp++){
                for(int i=1;i<p;i++){ long long j=(long long)d*i%p; s[i]=(pw(j,(p-1)/2,p)==1)?1:-1; }
                s[0]=lp?-1:1;
                for(int st=0;st<p;st++) consider(s,p,st,"legendreM");
            }
        }
        free(s);
    }
    /* m-sequences of period 127, 255, 511 via all primitive-ish taps */
    int periods[3]={127,255,511};
    int degs[3]={7,8,9};
    for(int q=0;q<3;q++){
        int n=periods[q], m=degs[q];
        int *s=malloc(sizeof(int)*n);
        for(int taps=1;taps<(1<<m);taps++){
            int state=1; int ok=1;
            for(int i=0;i<n;i++){
                s[i]=(state&1)?1:-1;
                int bit=0;
                for(int b=0;b<m;b++) if(taps&(1<<b)) bit ^= (state>>b)&1;
                state=((state<<1)|bit)&((1<<m)-1);
                if(state==0){ ok=0; break; }
            }
            if(!ok) continue;
            /* check period n */
            if(state!=1) continue;
            for(int st=0;st<n;st++) consider(s,n,st,"mseq");
        }
        free(s);
    }
    printf("BEST %lld F=%.3f %s\n",bestE,178.0*178.0/(2.0*bestE),bestname);
    FILE*f=fopen("sweep_best.txt","w");
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    return 0;
}
