#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define M 89
static int a[N+2];
static int r[N+1];
static long E;
static unsigned long long rs=1234567891234567ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static void full(void){ // recompute r (all k) and E from full array
  for(int k=1;k<N;k++){int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; r[k]=c;}
  long e=0; for(int k=1;k<N;k++) e+=(long)r[k]*r[k]; E=e;
}
static void setskew(void){ for(int i=1;i<=M;i++){ int b=(rnd()&1)?1:-1; a[i]=b; a[N+1-i]= (i&1)? b : -b; } }
// a[N+1-i] = (-1)^(i+1) a[i] -> i odd: same; i even: negated
int main(){
  setskew(); full();
  int ev=0; for(int k=2;k<N;k+=2) if(r[k]!=0) ev++;
  printf("even nonzero count=%d E=%ld\n",ev,E);
  // check C_k = 2*sum_{i=1}^{(N-k)/2} a_i a_{i+k} for odd k
  int bad=0;
  for(int k=1;k<N;k+=2){ int s=0; for(int i=1;i<=(N-k)/2;i++) s+=a[i]*a[i+k]; if(2*s!=r[k]) bad++; }
  printf("bad odd=%d\n",bad);
  return 0;
}
