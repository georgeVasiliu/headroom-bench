#include <stdio.h>
#include <stdlib.h>
#define N 178
#define OFF N
static int buf[3*N+2];
static int C[N];
static long long delta[N];
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recomputeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= buf[OFF+i]*buf[OFF+i+k]; C[k]=c; }
}
static void deltas(void){
  for(int i=0;i<N;i++){
    long long de=0; int a0=buf[OFF+i]; int *p=buf+OFF+i;
    int m = i<N-1-i? i : N-1-i;
    int k;
    for(k=1;k<=m;k++){ int s=p[-k]+p[k]; if(s) de += 4LL*s*s - 4LL*C[k]*a0*s; }
    for(;k<=i;k++){ int s=p[-k]; de += 4LL - 4LL*C[k]*a0*s; }
    for(;k<=N-1-i;k++){ int s=p[k]; de += 4LL - 4LL*C[k]*a0*s; }
    delta[i]=de;
  }
}
int main(){
  srand(1);
  for(int i=0;i<N;i++) buf[OFF+i]=(rand()&1)?1:-1;
  recomputeC();
  long long E=energy();
  deltas();
  // check each delta by brute force: recompute energy after flip using direct formula
  for(int i=0;i<N;i++){
    long long e2=0;
    for(int k=1;k<N;k++){ int c=0; for(int j=0;j+k<N;j++){ int aj=buf[OFF+j], ajk=buf[OFF+j+k]; if(j==i)aj=-aj; if(j+k==i)ajk=-ajk; c+=aj*ajk; } e2+=(long long)c*c; }
    if(e2-E!=delta[i]){ printf("MISMATCH i=%d delta=%lld actual=%lld\n",i,delta[i],e2-E); }
  }
  printf("E=%lld done\n",E);
  return 0;
}
