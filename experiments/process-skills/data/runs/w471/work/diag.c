#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static signed char A[3*N+16]; static signed char *a=A+N;
static int C[N+1]; static long E;
static void fullEval(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=1;i<=N-k;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long)c*c;} }
int main(void){
  FILE*f=fopen("seed_top0.txt","r"); int c,cnt=0;
  while((c=fgetc(f))!=EOF){ if(c=='+')a[++cnt]=1; else if(c=='-')a[++cnt]=-1; if(cnt==N)break;}
  fclose(f); fullEval(); printf("E0=%ld\n",E);
  for(int t=0;t<6;t++){
    long bd=0; int bi=-1,bj=-1;
    for(int i=1;i<N;i++){ int ai=a[i]; signed char *im=a-i,*ip=a+i;
      for(int j=i+1;j<=N;j++){ int aj=a[j]; long dE=0; int dij=j-i;
        for(int k=1;k<N;k++){ int dC=-2*(ai*(im[k]+ip[k])+aj*(a[j-k]+a[j+k])); if(k==dij) dC+=4*ai*aj; dE+=2*C[k]*dC+dC*dC; }
        if(dE<bd){bd=dE;bi=i;bj=j;} } }
    long Eb=E; if(bd<0){ a[bi]=-a[bi]; a[bj]=-a[bj]; fullEval(); }
    printf("t=%d best pair (%d,%d) pred_dE=%ld true_dE=%ld E=%ld\n",t,bi,bj,bd,E-Eb,E);
    if(bd>=0) break;
  }
  return 0;
}
