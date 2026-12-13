#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define NB (4*N+8)
static int abuf[NB];
#define A(i) abuf[(i)+2*N]
static int R[2*N+2], U[2*N+2], RA[N+4];
static int R2[2*N+2], U2[2*N+2], RA2[N+4];
static void full(void){
  for(int s=-N;s<=N;s++){int v=0; for(int i=1;i<=N;i++){int j=i+s; if(j>=1&&j<=N)v+=A(i)*A(j);} R2[s+N]=v;}
  for(int s=0;s<=2*N;s++){int v=0; for(int i=1;i<=N;i++){int j=s-i; if(j>=1&&j<=N)v+=A(i)*A(j);} U2[s]=v;}
  for(int p=1;p<=N;p++){int v=0; for(int k=-N+1;k<=N-1;k++){int j=p+k; if(j>=1&&j<=N)v+=R2[k+N]*A(j);} RA2[p]=v;}
}
int main(void){
  const char*s="---++-++++-+++---+-+-++-++-+--+-++-+-+++-+-++++-+--+-+--+--+-+++-++---++-+--+-+++----+--++++-+++-+--++-++-++++---+-----+-----+-++--+----+--++++--++-+---+-+---++-++-++--++-+++-+-+";
  memset(abuf,0,sizeof abuf);
  for(int i=1;i<=N;i++) A(i)= s[i-1]=='+'?1:-1;
  full(); memcpy(R,R2,sizeof R); memcpy(U,U2,sizeof U); memcpy(RA,RA2,sizeof RA);
  srand(7);
  static int dRA[N+4];
  for(int step=0;step<6;step++){
    int q=1+rand()%N; int d=A(q);
    /* check RA update formula vs current R,U */
    for(int p=1;p<=N;p++) dRA[p]=-2*d*(U[p+q]+2*R[p-q+N]);
    for(int k=-N+1;k<=N-1;k++){ if(k) R[k+N]+=-2*d*(A(q-k)+A(q+k)); }
    for(int s=2;s<=2*N;s++){ if(s!=2*q) U[s]+=-4*d*A(s-q); }
    for(int p=1;p<=N;p++) RA[p]+=dRA[p];
    A(q)=-d;
    full();
    int bad=0;
    for(int i=0;i<2*N+2;i++){ if(R[i]!=R2[i]) bad++; if(U[i]!=U2[i]) bad++; }
    for(int p=1;p<=N;p++) if(RA[p]!=RA2[p]) { if(!bad) printf("RA bad p=%d got=%d want=%d\n",p,RA[p],RA2[p]); bad++; }
    printf("step %d q=%d bad=%d\n",step,q,bad);
    if(bad){ for(int i=0;i<2*N+2;i++) if(R[i]!=R2[i]) {printf("R idx %d got %d want %d\n",i,R[i],R2[i]);break;}
             for(int i=0;i<2*N+2;i++) if(U[i]!=U2[i]) {printf("U idx %d got %d want %d\n",i,U[i],U2[i]);break;}
             for(int p=1;p<=N;p++) if(RA[p]!=RA2[p]) {printf("RA p %d got %d want %d\n",p,RA[p],RA2[p]);break;}
             break; }
  }
  return 0;
}
