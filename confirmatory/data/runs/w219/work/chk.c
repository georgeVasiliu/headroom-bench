#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
#define N3 (3*N-2)
#define OFF (N-1)
int pad[N3],Rv[N3],Cv[N],av[N],dEv[N];
long long E;
static uint64_t rs=12345;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0; for(int i=0;i+k<N;i++) s+=av[i]*av[i+k]; e+=(long long)s*s;} return e; }
static void rebuild(void){
    memset(pad,0,sizeof(pad));
    for(int i=0;i<N;i++) pad[OFF+i]=av[i];
    for(int i=0;i<N3;i++) Rv[i]=pad[N3-1-i];
    for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=av[i]*av[i+k]; Cv[k]=s; }
    E=0; for(int k=1;k<N;k++) E += (long long)Cv[k]*Cv[k];
}
static void scan(void){
    for(int j=0;j<N;j++){
        const int * restrict p = pad+OFF+j;
        const int * restrict q = Rv+(2*(N-1)-j);
        int P=0,Q=0;
        for(int k=1;k<N;k++){ int s=p[k]+q[k]; P+=Cv[k]*s; Q+=s*s; }
        dEv[j]=4*(Q-av[j]*P);
    }
}
int main(void){
    for(int i=0;i<N;i++) av[i]=(rnd64()&1)?1:-1;
    rebuild();
    for(int t=0;t<20000;t++){
        scan();
        int j=(int)(rnd64()%N);
        long long before=fullE();
        if(before!=E){printf("E mismatch at t=%d %lld vs %lld\n",t,E,before);return 1;}
        long long pred=E+dEv[j];
        // apply
        int aj=av[j];
        for(int k=1;k<N;k++){ int s=pad[OFF+j+k]+pad[OFF+j-k]; Cv[k]+= -2*aj*s; }
        av[j]=-aj; pad[OFF+j]=-aj; Rv[2*(N-1)-j]=-aj;
        E+=dEv[j];
        long long after=fullE();
        if(after!=E||after!=pred){printf("delta mismatch t=%d pred=%lld inc=%lld full=%lld\n",t,pred,E,after);return 1;}
    }
    printf("OK all deltas correct\n");
    return 0;
}
