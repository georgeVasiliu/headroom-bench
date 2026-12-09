#include <stdio.h>
#define N 178
int main(){int p=179;int chi[179];for(int i=0;i<p;i++)chi[i]=-1;for(long long x=1;x<p;x++)chi[(x*x)%p]=1;
 long long bestE=1LL<<60;int bestr=0;
 for(int r=0;r<p;r++){int a[N];for(int i=0;i<N;i++)a[i]=chi[(i+r)%p];long long e=0;
  for(int k=1;k<N;k++){long long c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=c*c;}
  if(e<bestE){bestE=e;bestr=r;}}
 int a[N];for(int i=0;i<N;i++)a[i]=chi[(i+bestr)%p];
 FILE*f=fopen("/work/leg178.txt","w");for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
 printf("bestr=%d E=%lld\n",bestr,bestE);return 0;}
