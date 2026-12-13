#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#ifndef N
#define N 10
#endif

static int a[N];
static int C[N];        /* C[1..N-1] */
static int D[2*N-1];    /* D[0..2N-2] */
static int P[N];

static void bruteC(void){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
}
static void bruteD(void){
  for(int s=0;s<2*N-1;s++){int c=0;for(int i=0;i<N;i++){int j=s-i;if(j>=0&&j<N)c+=a[i]*a[j];}D[s]=c;}
}
static void bruteP(void){
  for(int j=0;j<N;j++){int c=0;for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];c+=C[k]*s;}P[j]=c;}
}
static long long bruteE(void){long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];return e;}

static long long deltaDirect(int j){
  long long d=0;
  for(int k=1;k<N;k++){
    int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k];
    d += -4LL*C[k]*a[j]*s + 4LL*s*s;
  }
  return d;
}

int main(void){
  srand(7);
  for(int trial=0;trial<2000;trial++){
    for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
    bruteC(); bruteD(); bruteP();
    /* check delta formula */
    for(int j=0;j<N;j++){
      long long f = -4LL*a[j]*P[j] + 4LL*(N-2) + 4LL*D[2*j];
      if(f!=deltaDirect(j)){printf("DELTA MISMATCH j=%d %lld vs %lld\n",j,f,deltaDirect(j));return 1;}
    }
    int m = rand()%N;
    int am = a[m];
    long long de = deltaDirect(m);
    long long E0 = bruteE();
    /* incremental updates */
    int nP[N]; 
    for(int j=0;j<N;j++){
      if(j==m){ nP[j] = P[j] - 2*am*(N-2+D[2*m]); }
      else {
        int a2mj = (2*m-j>=0 && 2*m-j<N)? a[2*m-j] : 0;
        nP[j] = P[j] - 4*am*C[abs(j-m)] - 2*am*D[m+j] + 8*a[j] + 4*a2mj;
      }
    }
    int nC[N]; memcpy(nC,C,sizeof(C));
    for(int k=1;k<N;k++){int s=0;if(m-k>=0)s+=a[m-k];if(m+k<N)s+=a[m+k];nC[k]=C[k]-2*am*s;}
    int nD[2*N-1]; memcpy(nD,D,sizeof(D));
    for(int s=0;s<2*N-1;s++){int i=s-m;if(i>=0&&i<N&&s!=2*m)nD[s]=D[s]-4*am*a[i];}
    a[m]=-am;
    bruteC(); bruteD(); bruteP();
    long long E1=bruteE();
    if(E1-E0!=de){printf("E MISMATCH %lld %lld %lld\n",E0,E1,de);return 1;}
    for(int k=1;k<N;k++) if(nC[k]!=C[k]){printf("C MISMATCH k=%d\n",k);return 1;}
    for(int s=0;s<2*N-1;s++) if(nD[s]!=D[s]){printf("D MISMATCH s=%d %d %d\n",s,nD[s],D[s]);return 1;}
    for(int j=0;j<N;j++) if(nP[j]!=P[j]){printf("P MISMATCH j=%d %d %d (m=%d)\n",j,nP[j],P[j],m);return 1;}
  }
  printf("ALL OK N=%d\n",N);
  return 0;
}
