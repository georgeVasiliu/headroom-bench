#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define P 179
#define N 178
static int L[P], s[P];
static long long energy(int *b,int n){
  long long E=0; for(int k=1;k<n;k++){long long c=0;for(int i=0;i+k<n;i++)c+=(long long)b[i]*b[i+k];E+=c*c;} return E;
}
int main(){
  /* quadratic residues mod 179 */
  int qr[P]; memset(qr,0,sizeof(qr));
  for(int i=1;i<P;i++) qr[(long long)i*i%P]=1;
  long long bestE=1LL<<62; int best[P],bestrot=0,bestdel=0,bestsign=0; int b178[N];
  for(int sg=0;sg<2;sg++){
    /* L[0] = sg? -1 : 1 ; L[i] = qr[i]? 1 : -1 */
    L[0]= sg? -1: 1;
    for(int i=1;i<P;i++) L[i]= qr[i]?1:-1;
    for(int rot=0;rot<P;rot++){
      for(int d=0;d<P;d++){
        int m=0;
        for(int j=0;j<P;j++){ int idx=(j+rot)%P; if(idx==d) continue; s[m++]=L[idx]; }
        long long E=energy(s,N);
        if(E<bestE){bestE=E;bestrot=rot;bestdel=d;bestsign=sg;memcpy(b178,s,sizeof(b178));}
      }
    }
  }
  printf("bestE=%lld F=%.4f rot=%d del=%d sg=%d\n",bestE,(double)N*N/(2.0*bestE),bestrot,bestdel,bestsign);
  FILE*f=fopen("leg_best.txt","w"); for(int i=0;i<N;i++) fputc(b178[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
