#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define M 178
static long long energy(const int*a,int n){long long e=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static int isprime(int n){if(n<2)return 0;for(int i=2;i*i<=n;i++)if(n%i==0)return 0;return 1;}
typedef struct {long long e; int s[M]; char nm[64];} Res;
static Res top[8]; static int ntop=0;
static void consider(const int*a,const char*name){
    for(int i=0;i<M;i++) if(a[i]!=1&&a[i]!=-1){fprintf(stderr,"BADVAL %s\n",name);return;}
    long long e=energy(a,M);
    if(ntop<8||e<top[ntop-1].e){
        if(ntop<8)ntop++;
        int pos=ntop-1;
        while(pos>0&&top[pos-1].e>e){top[pos]=top[pos-1];pos--;}
        top[pos].e=e;memcpy(top[pos].s,a,sizeof(int)*M);strncpy(top[pos].nm,name,63);
    }
}
static void scan_cyclic(const int*c,int p,const char*name){
    int w[M];
    for(int s=0;s<p;s++){
        for(int i=0;i<M;i++) w[i]=c[(s+i)%p];
        consider(w,name);
    }
}
/* legendre symbol mod p with value at 0 = c0 */
static void leg_seq(int p,int c0,int*out){int*q=calloc(p,sizeof(int));for(long long i=1;i<p;i++)q[(i*i)%p]=1;for(int i=0;i<p;i++)out[i]=(i==0)?c0:(q[i]?1:-1);free(q);}
int main(){
    char nm[64];
    /* Legendre */
    for(int p=M;p<=1200;p++){
        if(!isprime(p))continue;
        int*c=malloc(sizeof(int)*p);
        for(int c0=-1;c0<=1;c0+=2){ leg_seq(p,c0,c); sprintf(nm,"leg%d_%d",p,c0); scan_cyclic(c,p,nm); }
        free(c);
    }
    /* Jacobi: product of legendre symbols mod p and q, n=pq */
    for(int p=3;p<=60;p++)for(int q=3;q<=60;q++){
        if(!isprime(p)||!isprime(q)||p==q)continue;
        int n=p*q; if(n<M||n>1400)continue;
        int*Lp=malloc(sizeof(int)*p),*Lq=malloc(sizeof(int)*q);
        int*c=malloc(sizeof(int)*n);
        for(int cp=-1;cp<=1;cp+=2)for(int cq=-1;cq<=1;cq+=2){
            leg_seq(p,cp,Lp); leg_seq(q,cq,Lq);
            for(int i=0;i<n;i++) c[i]=Lp[i%p]*Lq[i%q];
            sprintf(nm,"jac%d_%d_%d%d",p,q,cp,cq);
            scan_cyclic(c,n,nm);
        }
        free(Lp);free(Lq);free(c);
    }
    /* chirps */
    for(int p=M;p<=800;p++){
        int*c=malloc(sizeof(int)*p);
        for(int i=0;i<p;i++) c[i]=(((long long)i*i/p)%2==0)?1:-1;
        sprintf(nm,"ch1_%d",p); scan_cyclic(c,p,nm);
        for(int i=0;i<p;i++) c[i]=(((long long)i*(i+1)/2)%2==0)?1:-1;
        sprintf(nm,"ch2_%d",p); scan_cyclic(c,p,nm);
        for(int i=0;i<p;i++) c[i]=(((long long)i*i*(long long)i/p)%2==0)?1:-1;
        sprintf(nm,"ch3_%d",p); scan_cyclic(c,p,nm);
        free(c);
    }
    for(int i=0;i<ntop;i++) printf("%lld  %s\n",top[i].e,top[i].nm);
    FILE*f=fopen("cseed.txt","w");
    for(int i=0;i<M;i++) fputc(top[0].s[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
    return 0;
}
