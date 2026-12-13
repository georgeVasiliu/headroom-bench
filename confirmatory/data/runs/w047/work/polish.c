#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 200
#define OFF 256
static int n=178;
static int8_t A[3*OFF];
static int C[MAXN];
static int E;
static void recompute(void){ E=0; for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=A[OFF+i]*A[OFF+i+k];C[k]=c;E+=c*c;} }
static int delta1(int j){ int eps=-2*A[OFF+j],dl=0;
  for(int k=1;k<n;k++){int d=(A[OFF+j-k]+A[OFF+j+k])*eps;dl+=2*C[k]*d+d*d;} return dl; }
static void apply1(int j){ int eps=-2*A[OFF+j],dl=0;
  for(int k=1;k<n;k++){int d=(A[OFF+j-k]+A[OFF+j+k])*eps;dl+=2*C[k]*d+d*d;C[k]+=d;}
  A[OFF+j]=(int8_t)(-A[OFF+j]); E+=dl; }
static int delta2(int p,int q){ int ep=-2*A[OFF+p],eq=-2*A[OFF+q];
  int k0=q-p; if(k0<0)k0=-k0; int cr=ep*eq,dl=0;
  for(int k=1;k<n;k++){int d=ep*(A[OFF+p-k]+A[OFF+p+k])+eq*(A[OFF+q-k]+A[OFF+q+k]);
    if(k==k0)d+=cr; dl+=2*C[k]*d+d*d;} return dl; }
static void apply2(int p,int q){ int ep=-2*A[OFF+p],eq=-2*A[OFF+q];
  int k0=q-p; if(k0<0)k0=-k0; int cr=ep*eq,dl=0;
  for(int k=1;k<n;k++){int d=ep*(A[OFF+p-k]+A[OFF+p+k])+eq*(A[OFF+q-k]+A[OFF+q+k]);
    if(k==k0)d+=cr; dl+=2*C[k]*d+d*d; C[k]+=d;}
  A[OFF+p]=(int8_t)(-A[OFF+p]); A[OFF+q]=(int8_t)(-A[OFF+q]); E+=dl; }
int main(int argc,char**argv){
  const char*in=argv[1]; const char*out=argv[2];
  FILE*f=fopen(in,"r"); char buf[100000]; size_t len=fread(buf,1,sizeof(buf)-1,f); buf[len]=0; fclose(f);
  int cnt=0;
  for(size_t i=0;i<len;i++){ if(buf[i]=='+'||buf[i]=='-'){ if(cnt<n){ A[OFF+1+cnt]=(int8_t)(buf[i]=='+'?1:-1); cnt++; } } }
  if(cnt!=n){ printf("bad len %d\n",cnt); return 1; }
  for(int i=0;i<3*OFF;i++) if(i<OFF+1||i>OFF+n) A[i]=0;
  recompute();
  printf("start E=%d\n",E);
  int improved=1;
  while(improved){
    improved=0;
    // 1-flip descent
    while(1){
      int bj=-1,bd=0;
      for(int j=1;j<=n;j++){ int d=delta1(j); if(d<bd){bd=d;bj=j;} }
      if(bj<0) break;
      apply1(bj); improved=1;
    }
    // 2-flip descent (best improvement)
    while(1){
      int bp=-1,bq=-1,bd=0;
      for(int p=1;p<=n;p++) for(int q=p+1;q<=n;q++){ int d=delta2(p,q); if(d<bd){bd=d;bp=p;bq=q;} }
      if(bp<0) break;
      apply2(bp,bq); improved=1;
    }
    printf("pass E=%d\n",E);
  }
  f=fopen(out,"w");
  for(int i=1;i<=n;i++) fputc(A[OFF+i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  printf("final E=%d\n",E);
  return 0;
}
