#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
int x[N+2],w[N+2],np,mlen[200],mask[200][700],bit[200];
void build(){np=0;
  for(int p=2;p<=N;p++){int is=1;for(int q=2;q*q<=p;q++)if(p%q==0){is=0;break;}
    if(is){mlen[np]=0;
      for(int n=p;n<=N;n+=p){int t=n,e=0;while(t%p==0){t/=p;e++;}if(e&1)mask[np][mlen[np]++]=n;}
      np++;}}
  for(int m=1;m<=N;m++)w[m]=N/m;}
void setx(){for(int n=1;n<=N;n++)x[n]=1;
  for(int i=0;i<np;i++)if(bit[i])for(int t=0;t<mlen[i];t++)x[mask[i][t]]=-x[mask[i][t]];}
long long energy(){long long s=0,e=0;for(int m=1;m<=N;m++){s+=x[m];e+=(long long)w[m]*s*s;}return e;}
int main(){
  build();
  FILE*f=fopen("/work/mult_best.txt","r");int c,k=1;
  while((c=fgetc(f))!=EOF&&k<=N){if(c=='+')x[k++]=1;else if(c=='-')x[k++]=-1;}fclose(f);
  {int i=0;for(int p=2;p<=N;p++){int is=1;for(int q=2;q*q<=p;q++)if(p%q==0){is=0;break;}if(is){bit[i]=(x[p]<0);i++;}}}
  setx();long long e=energy();
  int imp=1;
  while(imp){imp=0;for(int i=0;i<np;i++){bit[i]^=1;setx();long long e2=energy();
      if(e2<e){e=e2;imp=1;}else{bit[i]^=1;setx();}}}
  imp=1;
  while(imp){imp=0;
    for(int i=0;i<np&&!imp;i++)for(int j=i+1;j<np;j++){bit[i]^=1;bit[j]^=1;setx();long long e2=energy();
      if(e2<e){e=e2;imp=1;break;}else{bit[i]^=1;bit[j]^=1;setx();}}}
  printf("after 1+2opt %lld\n",e);
  if(e<3791){FILE*o=fopen("/work/solution.txt","w");
    for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',o);fputc('\n',o);fclose(o);printf("wrote %lld\n",e);}
  return 0;}
