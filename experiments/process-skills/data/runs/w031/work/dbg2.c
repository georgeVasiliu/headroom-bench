#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define NB (4*N+8)
static int abuf[NB];
#define A(i) abuf[(i)+2*N]
static int R[2*N+2], U[2*N+2], RA[N+4];
int main(void){
  const char*s="---++-++++-+++---+-+-++-++-+--+-++-+-+++-+-++++-+--+-+--+--+-+++-++---++-+--+-+++----+--++++-+++-+--++-++-++++---+-----+-----+-++--+----+--++++--++-+---+-+---++-++-++--++-+++-+-+";
  memset(abuf,0,sizeof abuf);
  for(int i=1;i<=N;i++) A(i)= s[i-1]=='+'?1:-1;
  for(int s=-N;s<=N;s++){int v=0; for(int i=1;i<=N;i++){int j=i+s; if(j>=1&&j<=N)v+=A(i)*A(j);} R[s+N]=v;}
  for(int s=0;s<=2*N;s++){int v=0; for(int i=1;i<=N;i++){int j=s-i; if(j>=1&&j<=N)v+=A(i)*A(j);} U[s]=v;}
  for(int p=1;p<=N;p++){int v=0; for(int k=-N+1;k<=N-1;k++){int j=p+k; if(j>=1&&j<=N)v+=R[k+N]*A(j);} RA[p]=v;}
  printf("R[-3..3]:"); for(int k=-3;k<=3;k++) printf(" %d",R[k+N]); printf("\n");
  printf("RA[1]=%d RA[2]=%d\n",RA[1],RA[2]);
  /* recompute RA[1] slowly */
  long v=0; for(int k=-N+1;k<=N-1;k++){int j=1+k; if(j>=1&&j<=N) v+= (long)R[k+N]*A(j);} printf("slow RA1=%ld\n",v);
  return 0;
}
