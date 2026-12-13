#include <stdio.h>
#include <stdlib.h>
#define N 650
static int K[N*N],Kd[N],x[N],g[N];
int main(){
  FILE*f=fopen("K.bin","rb"); if(fread(K,sizeof(int),N*N,f)!=N*N)return 1; fclose(f);
  f=fopen("Kd.bin","rb"); if(fread(Kd,sizeof(int),N,f)!=N)return 1; fclose(f);
  f=fopen("rnd.txt","r"); for(int i=0;i<N;i++){int c; do{c=fgetc(f);}while(c!='+'&&c!='-'); x[i]=(c=='+')?1:-1;} fclose(f);
  long long E=0;
  for(int j=0;j<N;j++){g[j]=0; for(int i=0;i<N;i++) g[j]+=K[j*N+i]*x[i];}
  for(int i=0;i<N;i++) E+=(long long)x[i]*g[i];
  printf("E0=%lld  K[0]=%d Kd[0]=%d g[0]=%d\n",E,K[0],Kd[0],g[0]);
  // one flip
  int i=0; int xi=x[0];
  int delta=-2*xi*g[0]+2*Kd[0];
  E+=delta;
  for(int j=0;j<N;j++) g[j]-=2*xi*K[j*N+0];
  x[0]=-xi;
  long long E2=0;
  for(int j=0;j<N;j++){long long s=0; for(int k=0;k<N;k++) s+=K[j*N+k]*x[k]; if(s!=g[j]) printf("g mismatch j=%d %lld vs %d\n",j,s,g[j]);}
  for(int j=0;j<N;j++) E2+=(long long)x[j]*g[j];
  printf("after1 flip tracked=%lld true=%lld\n",E,E2);
  return 0;
}
