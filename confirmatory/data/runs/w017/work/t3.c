#include <stdio.h>
#include <string.h>
#define N 178
#define OFF 200
static int C[177];
static signed char b[1024];
int main(void){
  memset(b,0,sizeof b);
  unsigned long long rs=12345;
  #define RND (rs^=rs<<13, rs^=rs>>7, rs^=rs<<17, rs)
  for(int i=0;i<N;i++) b[OFF+i]=(RND&1)?1:-1;
  for(int k=1;k<N;k++){ int s=0; const signed char*p=b+OFF; for(int i=0;i+k<N;i++) s+=(int)p[i]*p[i+k]; C[k-1]=s; }
  int j=60; int aj=b[OFF+j];
  for(int k=1;k<N;k++){
    int x=0; if(j+k<N) x+=b[OFF+j+k]; if(j-k>=0) x+=b[OFF+j-k];
    int d=-2*aj*x;
    long e1=2L*C[k-1]*d+(long)d*d;
    int s=b[OFF+j+k]+b[OFF+j-k];
    long e2=-4L*aj*C[k-1]*s+((s*s)>>2)*16L;
    if(e1!=e2) printf("k=%d x=%d d=%d s=%d C=%d e1=%ld e2=%ld\n",k,x,d,s,C[k-1],e1,e2);
  }
  return 0;
}
