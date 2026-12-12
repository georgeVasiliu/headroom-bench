// self-test of O(n) incremental delta machinery for LABS
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define MAXN 40
static int N;
static int8_t a[MAXN+2];      // a[1..N], out of range 0
static int C[MAXN];           // C[1..N-1]
static int R[2*MAXN+2];       // R[2..2N]
static int P[MAXN+1];

static inline int av(int i){ return (i>=1 && i<=N) ? a[i] : 0; }

static void bruteAll(void){
    for (int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; }
    for (int K=2;K<=2*N;K++){ int s=0; for(int m=1;m<=N;m++){ int j=K-m; if(j>=1&&j<=N) s+=a[m]*a[j]; } R[K]=s; }
    for (int j=1;j<=N;j++){ int s=0; for(int k=1;k<N;k++){ int t=av(j+k)+av(j-k); s+=C[k]*t; } P[j]=s; }
}

int main(void){
    srand(12345);
    for (N=2; N<=MAXN; N+=1){
        for (int trial=0; trial<20; trial++){
            memset(a,0,sizeof(a));
            for (int i=1;i<=N;i++) a[i] = (rand()&1)?1:-1;
            bruteAll();
            for (int step=0; step<200; step++){
                // pick random j, verify delta then apply incremental update
                int j = 1 + rand()%N;
                int aj = a[j];
                // brute deltaE
                long bE=0; for(int k=1;k<N;k++) bE += (long)C[k]*C[k];
                long dE=0; for(int k=1;k<N;k++){ int t=av(j+k)+av(j-k); int d=-2*aj*t; dE += 2*(long)C[k]*d + (long)d*d; }
                int Qj = N + R[2*j] - 2;
                int dE2 = -4*aj*P[j] + 4*Qj;
                if (dE != dE2){ printf("FAIL deltaE N=%d j=%d brute=%ld formula=%d\n",N,j,dE,dE2); return 1; }
                // new P values via formula (using old C,R,a)
                int newP[MAXN+1];
                for (int jj=1;jj<=N;jj++){
                    if (jj==j){
                        newP[jj] = P[jj] - 2*aj*N - 2*aj*R[2*j] + 4*aj;
                    } else {
                        int kk = jj>j ? jj-j : j-jj;
                        int dk = -2*aj*(av(j+kk)+av(j-kk));
                        newP[jj] = P[jj] - 4*aj*C[kk] - 2*aj*R[j+jj] + 4*a[jj] - 2*aj*dk;
                    }
                }
                // apply flip to a
                a[j] = -aj;
                // brute check
                bruteAll();
                for (int jj=1;jj<=N;jj++) if (newP[jj]!=P[jj]){ printf("FAIL P N=%d j=%d jj=%d formula=%d brute=%d\n",N,j,jj,newP[jj],P[jj]); return 1; }
            }
        }
    }
    printf("ALL OK\n");
    return 0;
}
