#include <stdio.h>
#include <string.h>
#include <stdint.h>
#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT]; static int c[N];
int main(){
  memset(b,0,TOT); int8_t*x=b+PAD; int i=0,ch; FILE*f=fopen("seq.txt","r");
  while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+'||ch=='-') x[i++]=ch=='+'?1:-1; } fclose(f);
  for(int k=1;k<N;k++){int s=0;for(int t=0;t+k<N;t++)s+=x[t]*x[t+k];c[k]=s;}
  static short U[N][N],V[N][N];
  for(int d=1;d<N;d++){ int acc=0; for(int j=N-1;j>=d;j--){ acc+= x[j-d]*x[j]; U[j-d][j]=(short)acc; } }
  int pre[N+2];
  for(int m=0;m<=2*N-2;m++){
    int tlo=m-(N-1); if(tlo<0)tlo=0; int thi=m; if(thi>N-1)thi=N-1;
    pre[0]=0; for(int t=tlo;t<=thi;t++) pre[t-tlo+1]=pre[t-tlo]+x[t]*x[m-t];
    for(int ii=0;ii<=m/2 && ii<N;ii++){ int j=m-ii; if(j>=N||j<=ii) continue;
      int lo=0; if(m-N+1>lo) lo=m-N+1;
      int hi=N-1; if(m<hi) hi=m;
      if(lo>hi){ V[ii][j]=0; continue; }
      V[ii][j]=(short)(pre[hi-tlo+1]-pre[lo-tlo]);
    }
  }
  int pairs[5][2]={{54,123},{13,177},{0,1},{10,11},{100,177}};
  for(int q=0;q<5;q++){int a1=pairs[q][0],b1=pairs[q][1];
    printf("%d %d U=%d V=%d c=%d\n",a1,b1,U[a1][b1],V[a1][b1],c[b1-a1]);}
  return 0;
}
