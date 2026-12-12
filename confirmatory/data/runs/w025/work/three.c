#include <stdio.h>
#include <stdlib.h>
#define N 178
static signed char a[N]; static int C[N]; static long long E;
static void ca(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }
static long long dS(int *S,int s){
  int km=0; for(int t=0;t<s;t++){int m=S[t];int q=m>N-1-m?m:N-1-m; if(q>km)km=q;}
  long long de=0;
  for(int k=1;k<=km;k++){ int dc=0;
    for(int t=0;t<s;t++){int m=S[t]; if(m+k<N)dc-=2*a[m]*a[m+k]; if(m-k>=0)dc-=2*a[m-k]*a[m];}
    for(int t=0;t<s;t++)for(int u=t+1;u<s;u++) if(S[u]-S[t]==k) dc+=4*a[S[t]]*a[S[u]];
    int nv=C[k]+dc; de+=(long long)nv*nv-(long long)C[k]*C[k];
  } return de;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int ch,cnt=0;
  while((ch=fgetc(f))!=EOF&&cnt<N){ if(ch=='+'||ch=='-') a[cnt++]=(ch=='+')?1:-1; }
  fclose(f); ca(); printf("E=%lld\n",E);
  long long best=1LL<<60; int bs[3]={-1,-1,-1};
  int S[3];
  for(int i=0;i<N-2;i++){ S[0]=i;
    for(int j=i+1;j<N-1;j++){ S[1]=j;
      for(int k=j+1;k<N;k++){ S[2]=k; long long v=dS(S,3); if(v<best){best=v;bs[0]=i;bs[1]=j;bs[2]=k;} }
    } }
  printf("best3=%lld at %d,%d,%d\n",best,bs[0],bs[1],bs[2]);
  return 0;
}
