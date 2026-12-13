#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define M 178
static int seq[1024];
static long long energy(int*a,int n){long long e=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static int isprime(int n){if(n<2)return 0;for(int i=2;i*i<=n;i++)if(n%i==0)return 0;return 1;}
static long long bestE=1LL<<60; static int bestseq[M]; static char bestname[128];
static void consider(int*a,const char*name){
    long long e=energy(a,M);
    if(e<bestE){bestE=e;memcpy(bestseq,a,sizeof(int)*M);strncpy(bestname,name,127);}
}
/* cyclic window of length M from cyclic seq of length p */
static void scan_cyclic(int*c,int p,const char*name){
    int w[M];
    for(int s=0;s<p;s++){
        for(int i=0;i<M;i++) w[i]=c[(s+i)%p];
        consider(w,name);
    }
}
int main(){
    /* Legendre sequences for primes p>=M */
    for(int p=M;p<=600;p++){
        if(!isprime(p))continue;
        int *leg=malloc(sizeof(int)*p);
        int *q=calloc(p,sizeof(int));
        for(long long i=1;i<p;i++) q[(i*i)%p]=1;
        for(int i=0;i<p;i++) leg[i]= q[i]?1:-1;
        char nm[64]; sprintf(nm,"legendre%d",p);
        scan_cyclic(leg,p,nm);
        free(leg);free(q);
    }
    /* Jacobi sequences length pq */
    for(int p=2;p<=40;p++)for(int qq=p;qq<=40;qq++){
        if(!isprime(p)||!isprime(qq))continue;
        int n=p*qq; if(n<M||n>600)continue;
        int *js=malloc(sizeof(int)*n);
        for(int i=0;i<n;i++){
            /* Jacobi symbol (i|pq) */
            long long x=i; int s=1;
            for(int f=2;f<=n;f++){ if(!isprime(f))continue; int cnt=0; int t=(int)x; 
                if(t%f==0){ int c2=0; while(t%f==0){t/=f;c2++;} if(c2%2) s=-s; }
                if(f*f>n) break;
            }
            /* simpler: compute via CRT quadratic residuosity */
            int res=1;
            if(i==0) res=-1; else {
                int j1=i%p, j2=i%qq; int r1=0,r2=0;
                if(j1!=0){ for(long long z=1;z<p;z++) if((z*z)%p==j1){r1=1;break;} } else r1=-1;
                if(j2!=0){ for(long long z=1;z<qq;z++) if((z*z)%qq==j2){r2=1;break;} } else r2=-1;
                res = r1*r2;
                if(r1==-1&&j1==0) res=-1;
            }
            js[i]=res;
        }
        char nm[64]; sprintf(nm,"jacobi%d_%d",p,qq);
        scan_cyclic(js,n,nm);
        free(js);
    }
    /* chirp: a_i = (-1)^{floor(i^2/p)} variants and Zadoff-Chu */
    for(int p=179;p<=400;p++){
        int *c=malloc(sizeof(int)*p);
        for(int i=0;i<p;i++) c[i]= (((long long)i*i/p)%2==0)?1:-1;
        char nm[64]; sprintf(nm,"chirp1_%d",p); scan_cyclic(c,p,nm);
        for(int i=0;i<p;i++) c[i]= (((long long)i*(i+1)/2)%2==0)?1:-1;
        sprintf(nm,"chirp2_%d",p); scan_cyclic(c,p,nm);
        free(c);
    }
    printf("bestE=%lld name=%s\n",bestE,bestname);
    FILE*f=fopen("cseed.txt","w");
    for(int i=0;i<M;i++) fputc(bestseq[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
    return 0;
}
