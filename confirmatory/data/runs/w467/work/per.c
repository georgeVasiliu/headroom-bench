#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 650
static int32_t *M;
int main(int argc,char**argv){
  M=calloc((size_t)N*N,sizeof(int32_t));
  for(int d=1;d<=N;d++){int K=N/d;
    for(int l=1;l<=K;l++){int j=l*d-1;int64_t c=K-l+1;
      for(int k=1;k<l;k++){int i=k*d-1;M[i*N+j]+=c;M[j*N+i]+=c;}
      M[j*N+j]+=c;}}
  for(int p=1;p<=20;p++){
    int64_t *S=calloc((size_t)p*p,sizeof(int64_t));
    for(int a=0;a<p;a++)for(int b=0;b<p;b++){int64_t s=0;
      for(int i=1;i<=N;i++) if((i-1)%p==a){for(int j=1;j<=N;j++) if((j-1)%p==b) s+=M[(i-1)*N+j-1];}
      S[a*p+b]=s;}
    // Gray code search
    int64_t *y=malloc(p*sizeof(int64_t)); int64_t *h=calloc(p,sizeof(int64_t));
    for(int a=0;a<p;a++)y[a]=1;
    int64_t cur=0; for(int a=0;a<p;a++)for(int b=0;b<p;b++)cur+=S[a*p+b];
    for(int b=0;b<p;b++){int64_t s=0;for(int c=0;c<p;c++)s+=S[b*p+c];h[b]=s;}
    int64_t best=cur; uint32_t bestT=0; uint32_t T=0;
    for(uint32_t k=1;k<(1u<<p);k++){
      int a=__builtin_ctz(k);
      // delta when flipping y[a]
      int64_t yo=y[a];
      int64_t d=-4*yo*h[a]+4*(int64_t)S[a*p+a];
      cur+=d;
      for(int b=0;b<p;b++) h[b]-=2*(int64_t)S[b*p+a]*yo;
      y[a]=-yo;
      T^=1u<<a;
      if(cur<best){best=cur;bestT=T;}
    }
    printf("p=%d bestE=%lld pattern=",p,(long long)best);
    for(int a=0;a<p;a++)printf("%c",(bestT>>a&1)?'-':'+');
    printf("\n");
    if(p>=14&&best<9000){ // save expanded seed
      char fn[64];sprintf(fn,"seed_p%d.txt",p);FILE*f=fopen(fn,"w");
      for(int i=1;i<=N;i++)fputc(((bestT>>((i-1)%p))&1)?'-':'+',f);fputc('\n',f);fclose(f);
    }
    free(S);free(y);free(h);
  }
  return 0;
}
