#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int n=N; static short a[N]; static short z[3*N]; static short C[N];
static void rebuild(void){ memset(z,0,sizeof(z)); for(int i=0;i<n;i++) z[n+i]=a[i];
 for(int k=1;k<n;k++){int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; C[k]=(short)s;} }
static int energy(void){int e=0;for(int k=1;k<n;k++)e+=(int)C[k]*C[k];return e;}
static inline int deltaE(int j){const int aj=a[j];const short*p1=z+n+j+1;const short*p2=z+n+j-1;const short*ck=C+1;
 int s1=0,s2=0; for(int k=1;k<n;k++){int t=(*p1++)+(*p2--); s1+=t*t; s2+=t*(*ck++);} return 4*(s1-aj*s2);}
static inline void applyFlip(int j){const int aj=a[j];const short*p1=z+n+j+1;const short*p2=z+n+j-1;short*ck=C+1;
 for(int k=1;k<n;k++){int t=(*p1++)+(*p2--); *ck=(short)((*ck)-2*aj*t); ck++;} a[j]=(short)-aj; z[n+j]=(short)-aj;}
int main(){ srand(7); for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1; rebuild();
 for(int step=0;step<2000;step++){ int j=rand()%n; int E0=energy(); int d=deltaE(j); applyFlip(j); int E1=energy();
   if(E1-E0!=d){printf("MISMATCH at step %d j=%d pred %d actual %d\n",step,j,d,E1-E0);return 1;} }
 printf("OK\n"); return 0;}
