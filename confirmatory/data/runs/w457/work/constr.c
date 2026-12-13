#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178

static long long evalE(int*a,int n){
    long long e=0;
    for(int k=1;k<n;k++){ int c=0; for(int i=0;i<n-k;i++) c+=a[i]*a[i+k]; e+=(long long)c*c; }
    return e;
}

static int bestA[N]; static long long bestE=1LL<<60;
static const char* bestname="";

static void consider(int*s,int start,int n,const char*name){
    int a[N];
    for(int i=0;i<N;i++) a[i]=s[(start+i)%n];
    long long e=evalE(a,N);
    if(e<bestE){ bestE=e; memcpy(bestA,a,sizeof(a)); bestname=name;
        printf("new best %lld F=%.3f from %s start=%d\n",e,178.0*178.0/(2.0*e),name,start); }
}

int main(void){
    /* Legendre sequences of prime p, period p */
    int primes[]={179,181,173,167,163,157,151};
    for(int pi=0;pi<7;pi++){
        int p=primes[pi];
        int *s=malloc(sizeof(int)*p);
        for(int lp=0;lp<2;lp++){
            /* L_i = chi(i) for i=1..p-1 ; L_0 (i.e. index p-1?) */
            for(int i=1;i<p;i++){
                /* legendre symbol via pow */
                long long r=1,base=i%p; int e=(p-1)/2;
                while(e){ if(e&1) r=r*base%p; base=base*base%p; e>>=1; }
                s[i]= (r==1)?1:-1;
            }
            s[0]= lp? -1:1;
            for(int st=0;st<p;st++) consider(s,st,p,"legendre");
        }
        free(s);
    }
    /* m-sequences period 2^8-1=255 via LFSR */
    {
        int n=255;
        int *s=malloc(sizeof(int)*n);
        for(int poly=0;poly<256;poly++){
            /* primitive check skipped; just try all taps of degree 8 */
            int state=1;
            for(int i=0;i<n;i++){
                s[i] = (state&1)?1:-1;
                int bit = ((state>>7)&1) ^ ((state>>5)&1) ^ ((state>>4)&1) ^ ((state>>3)&1); /* x^8+x^6+x^5+x^4+1 */
                state = ((state<<1)|bit)&0xff;
                if(state==0) break;
            }
            for(int st=0;st<n;st++) consider(s,st,n,"mseq255");
            break;
        }
        free(s);
    }
    printf("BEST %lld F=%.3f %s\n",bestE,178.0*178.0/(2.0*bestE),bestname);
    FILE*f=fopen("constr_best.txt","w");
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    return 0;
}
