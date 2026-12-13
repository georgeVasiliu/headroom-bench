#include <stdio.h>
#include <stdlib.h>
#define N 178
static signed char a[N]; static int C[N]; static long long E;
static void ca(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }
static long long d1(int i){ long long de=0;int ai=a[i];int km=i>N-1-i?i:N-1-i;
  for(int k=1;k<=km;k++){int d=0;if(i+k<N)d-=2*ai*a[i+k];if(i-k>=0)d-=2*a[i-k]*ai;int nv=C[k]+d;de+=(long long)nv*nv-(long long)C[k]*C[k];}return de;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int ch,cnt=0;
  while((ch=fgetc(f))!=EOF&&cnt<N){ if(ch=='+'||ch=='-'){a[cnt++]=(ch=='+')?1:-1;} }
  fclose(f); ca(); printf("E=%lld\n",E);
  long long best=1LL<<60; int bi=-1,bj=-1;
  long long *dd=malloc(sizeof(long long)*N);
  for(int i=0;i<N;i++) dd[i]=d1(i);
  for(int i=0;i<N;i++){ a[i]=-a[i]; ca();
    for(int j=i+1;j<N;j++){ long long v=dd[i]+d1(j); if(v<best){best=v;bi=i;bj=j;} }
    a[i]=-a[i]; ca();
  }
  printf("best2=%lld at %d,%d\n",best,bi,bj);
  return 0;
}
