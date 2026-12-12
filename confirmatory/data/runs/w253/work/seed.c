#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
static int bestE = 1<<30; static int bestA[N];
static long long energy(const int*a,int n){
  long long E=0;
  for(int k=1;k<n;k++){int s=0;for(int i=0;i<n-k;i++)s+=a[i]*a[i+k];E+=(long long)s*s;}
  return E;
}
static void consider(const int*a,int n,const char*tag,int rot){
  for(int st=0;st+N<=n;st++){
    long long E=energy(a+st,N);
    if(E<bestE){bestE=(int)E;memcpy(bestA,a+st,N*sizeof(int));
      printf("E=%d F=%.4f %s rot=%d st=%d\n",bestE,15842000000.0/(double)bestE,tag,rot,st);fflush(stdout);}
  }
}
static int isprime(int p){if(p<2)return 0;for(int d=2;d*d<=p;d++)if(p%d==0)return 0;return 1;}
int main(void){
  int seq[600];
  int primes[]={163,167,173,179,181,191,193,197,199,211};
  for(int pi=0;pi<10;pi++){
    int p=primes[pi]; if(!isprime(p)) continue;
    for(int sgn=0;sgn<2;sgn++){
      int qr[300]; for(int i=0;i<p;i++) qr[i]=0;
      for(long long x=1;x<p;x++) qr[(x*x)%p]=1;
      for(int i=0;i<p-1;i++) seq[i]= qr[i+1]?1:-1;
      seq[p-1]= sgn? 1:-1;
      for(int r=0;r<p;r++){
        int rot[600];
        for(int i=0;i<p;i++) rot[i]=seq[(i+r)%p];
        char tag[32]; sprintf(tag,"legendre%d",p);
        consider(rot,p,tag,r);
      }
    }
  }
  /* m-sequences, degree 8 and 9 */
  unsigned polies[]={0x11D,0x12D,0x14D,0x171,0x187,0x18D,0x1A9,0x1C3,0x1CF,0x1E7,0x1F5}; /* deg8 prims */
  for(int pi=0;pi<11;pi++){
    unsigned reg=1; int m[255];
    for(int i=0;i<255;i++){
      m[i]= (reg&1)?1:-1;
      unsigned fb=reg&1; reg>>=1; if(fb) reg^=polies[pi];
    }
    for(int r=0;r<255;r++){
      int rot[600]; for(int i=0;i<255;i++) rot[i]=m[(i+r)%255];
      char tag[32]; sprintf(tag,"mseq%x",polies[pi]);
      consider(rot,255,tag,r);
    }
  }
  printf("BEST E=%d F=%.4f\n",bestE,15842000000.0/(double)bestE);
  for(int i=0;i<N;i++) putchar(bestA[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
