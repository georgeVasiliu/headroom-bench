#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT]; static int c[N]; static int E;
static void computeE(void){E=0;const int8_t*x=b+PAD;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=x[i]*x[i+k];c[k]=s;E+=s*s;}}
static inline int deltaE(int i){int ai=b[PAD+i];int d=0;const int8_t*p=b+PAD+i;for(int k=1;k<N;k++){int dk=-2*ai*(p[k]+p[-k]);d+=dk*((c[k]<<1)+dk);}return d;}
static inline void applyFlip(int i){int ai=b[PAD+i];const int8_t*p=b+PAD+i;for(int k=1;k<N;k++)c[k]+=-2*ai*(p[k]+p[-k]);b[PAD+i]=-ai;}
static void descent1(void){for(;;){int bd=0,bi=-1;for(int i=0;i<N;i++){int d=deltaE(i);if(d<bd){bd=d;bi=i;}}if(bi<0)break;applyFlip(bi);E+=bd;}}
int main(int argc,char**argv){
  memset(b,0,TOT); int8_t*x=b+PAD; int i=0,ch; FILE*f=fopen(argv[1],"r");
  while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+'||ch=='-') x[i++]=ch=='+'?1:-1; } fclose(f);
  computeE(); descent1(); printf("start E=%d\n",E);
  int rounds=argc>2?atoi(argv[2]):50;
  for(int r=0;r<rounds;r++){
    int bd=0,bi=-1,bj=-1;
    for(int a1=0;a1<N;a1++){
      int d1=deltaE(a1);
      applyFlip(a1);
      for(int j=0;j<N;j++){ if(j==a1) continue; int dj=deltaE(j); int tot=d1+dj;
        if(tot<bd){bd=tot;bi=a1;bj=j;} }
      applyFlip(a1);
    }
    if(bi<0){ printf("2flip local opt round %d E=%d\n",r,E); break; }
    int d1=deltaE(bi); applyFlip(bi); E+=d1;
    int d2=deltaE(bj); applyFlip(bj); E+=d2;
    descent1();
    if(r%5==0||r<5) printf("round %d E=%d\n",r,E);
  }
  FILE*g=fopen("/work/c/twoflip.txt","w"); for(int k=0;k<N;k++) fputc(x[k]>0?'+':'-',g); fputc('\n',g); fclose(g);
  printf("FINAL E=%d\n",E);
  return 0;
}
