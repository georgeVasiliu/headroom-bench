#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define M 89
static int a[N+2];
static long long C[N+2], D[N+2];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=C[k]*C[k]; return e; }
static void computeC(void){ for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; } }
static void applyFlip(int p,int q){
    for(int k=1;k<=N-p;k++) C[k]-= 2*(long long)a[p]*a[p+k];
    for(int k=1;k<p;k++)     C[k]-= 2*(long long)a[p-k]*a[p];
    if(q){
        for(int k=1;k<=N-q;k++) C[k]-= 2*(long long)a[q]*a[q+k];
        for(int k=1;k<q;k++)     C[k]-= 2*(long long)a[q-k]*a[q];
        int kk=q-p; C[kk]+= 2*(long long)a[p]*a[q];
        a[q]=-a[q];
    }
    a[p]=-a[p];
}
int main(){
    for(int t=0;t<200;t++){
        for(int i=1;i<=M;i++) a[i]= ri(2)?1:-1;
        for(int j=M+1;j<=N;j++){ int i=N+1-j; a[j]= ((i&1)? -1:1)*a[i]; }
        computeC();
        /* check even C zero, C1 +-1 */
        for(int k=2;k<N;k+=2) if(C[k]!=0){printf("EVEN NONZERO k=%d C=%lld\n",k,C[k]); return 1;}
        if(llabs(C[1])!=1){printf("C1=%lld\n",C[1]); return 1;}
        for(int x=1;x<=N;x++){ long long s=0; for(int d=1;d<=x-1;d++) s+=(long long)a[x-d]*C[d]; for(int d=1;d<=N-x;d++) s+=(long long)a[x+d]*C[d]; D[x]=(long long)a[x]*s; }
        for(int trial=0;trial<20;trial++){
            int x = 1+ri(M); int q=N+1-x;
            long long pred = 4LL*(N-1)-4*D[x] + 4LL*(N-1)-4*D[q] - 8 + 8*(long long)a[x]*a[q]*C[q-x];
            long long E0=energy();
            applyFlip(x,q);
            long long E1=energy();
            long long C2[N+2]; memcpy(C2,C,sizeof(C));
            computeC();
            if(memcmp(C2,C,sizeof(C))!=0){ printf("C UPDATE MISMATCH\n"); return 1; }
            if(E1-E0 != pred){ printf("DELTA MISMATCH pred=%lld act=%lld\n",pred,E1-E0); return 1; }
        }
        /* single-flip test in general space */
        for(int i=1;i<=N;i++) a[i]= ri(2)?1:-1;
        computeC();
        for(int x=1;x<=N;x++){ long long s=0; for(int d=1;d<=x-1;d++) s+=(long long)a[x-d]*C[d]; for(int d=1;d<=N-x;d++) s+=(long long)a[x+d]*C[d]; D[x]=(long long)a[x]*s; }
        for(int trial=0;trial<20;trial++){
            int x=1+ri(N);
            long long pred=4LL*(N-1)-4*D[x];
            long long E0=energy(); applyFlip(x,0); long long E1=energy();
            if(E1-E0!=pred){ printf("DELTA1 MISMATCH %lld %lld\n",pred,E1-E0); return 1; }
        }
    }
    printf("ALL TESTS PASS\n");
    return 0;
}
