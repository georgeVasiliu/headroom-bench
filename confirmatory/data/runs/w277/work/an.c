#include <stdio.h>
#include <stdlib.h>
#define N 650
int x[N+1];
int main(int c,char**v){
  FILE*f=fopen(v[1],"r");int ch,i=1;while((ch=fgetc(f))!=EOF&&i<=N){if(ch=='+')x[i++]=1;else if(ch=='-')x[i++]=-1;}
  fclose(f);
  long long E=0; long long worst[10]; 
  for(int d=1;d<=N;d++){int s=0;long long e=0;int mx=0;for(int i2=d;i2<=N;i2+=d){s+=x[i2];e+=(long long)s*s;if(abs(s)>mx)mx=abs(s);}
    E+=e; if(d<=40) printf("d=%d L=%d contrib=%lld maxabs=%d\n",d,N/d,e,mx);}
  printf("E=%lld\n",E);
  int s=0;printf("S(1,m): ");for(int m=1;m<=650;m++){s+=x[m];if(m<=80)printf("%d ",s);}printf("\n");
  return 0;
}
