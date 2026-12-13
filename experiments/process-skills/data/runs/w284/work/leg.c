#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 178
static int best[N]; static long long bestE=1LL<<60;
static long long eval(const int*a,int n){
    long long E=0; int C;
    for(int k=1;k<n;k++){ C=0; for(int i=0;i+k<n;i++) C+=a[i]*a[i+k]; E+=(long long)C*C; }
    return E;
}
static void consider(const int*seq,int n,int start){
    int a[N];
    for(int t=0;t<N;t++) a[t]=seq[(start+t)%n];
    long long e=eval(a,N);
    if(e<bestE){ bestE=e; memcpy(best,a,sizeof(a)); }
}
int main(void){
    int primes[]={179,181,191,193,197,199,211,223,227,229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,313,317,331,337,347,349,353,359,367,373,379,383,389,397,401,409,419,421,431,433,439,443,449,457,461,463,467,479,487,491,499};
    int np=sizeof(primes)/sizeof(int);
    for(int pi=0;pi<np;pi++){
        int p=primes[pi];
        int chi[600];
        chi[0]=1;
        for(long long i=1;i<p;i++){ long long x=i, r=1, e=(p-1)/2;
            while(e){ if(e&1) r=(r*x)%p; x=(x*x)%p; e>>=1; }
            chi[i] = (r==1)?1:((r==p-1)?-1:0); }
        for(int z=0;z<2;z++){
            int seq[600];
            for(int i=0;i<p;i++) seq[i]=chi[i];
            if(z==1) seq[0]=-1;
            for(int st=0;st<p;st++) consider(seq,p,st);
            for(int ap=0;ap<2;ap++){
                int seq2[601];
                for(int i=0;i<p;i++) seq2[i]=seq[i];
                seq2[p]= ap? 1:-1;
                for(int st=0;st<p+1;st++) consider(seq2,p+1,st);
            }
        }
    }
    /* m-sequences: degree 8,9,10 primitive polynomials, all rotations */
    for(int k=8;k<=10;k++){
        int len=(1<<k)-1;
        for(int poly=(1<<k)|1; poly<(1<<(k+1)); poly++){
            if(!(poly&1)) continue;
            int reg=1; int seq[1200]; int ok=1;
            for(int t=0;t<len;t++){
                seq[t]=(reg&1)?1:-1;
                int fb=0; for(int b=0;b<=k;b++) if((poly>>b)&1) fb^=(reg>>b)&1;
                reg=(reg>>1)|(fb<<(k-1));
            }
            if(reg!=1) ok=0;   /* period len => primitive */
            if(!ok) continue;
            for(int st=0;st<len;st++) consider(seq,len,st);
        }
    }
    printf("bestE=%lld score=%lld\n",bestE,15842000000LL/bestE);
    FILE*f=fopen("/work/leg.txt","w");
    for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    return 0;
}
