#include <stdio.h>
#include <string.h>
#include <time.h>
#include <stdlib.h>
#define N 178
static int primes[]={181,191,193,197,199,211,223,227,229,233};
static long long energy(int*a){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
int main(int argc,char**argv){
 double tl=argc>1?atof(argv[1]):2.5; clock_t st=clock();
 long long bestE=1000000000000LL; int bestp=0,bu=0,bv=0,bz=0,bm=0; int best[N];
 for(int pi=0;pi<10;pi++){
  int P=primes[pi]; int chi[1000];
  for(int i=1;i<P;i++){long long x=1;for(int j=0;j<(P-1)/2;j++)x=x*i%P;chi[i]=(x==1)?1:-1;}
  for(int u=1;u<P;u++){
   for(int v=0;v<P;v++){
    for(int z=-1;z<=1;z+=2){
     int s[N];
     for(int t=0;t<N;t++){int idx=(int)(((long long)u*(t+v))%P); s[t]=(idx==0)?z:chi[idx];}
     long long E=energy(s);
     if(E<bestE){bestE=E;bestp=P;bu=u;bv=v;bz=z;bm=0;memcpy(best,s,sizeof(s));}
    }
   }
   if(((double)(clock()-st)/CLOCKS_PER_SEC)>tl) goto done;
  }
  // also mode start i=1
  for(int u=1;u<P;u++){
   for(int v=0;v<P;v++){
    for(int z=-1;z<=1;z+=2){
     int s[N];
     for(int t=0;t<N;t++){int idx=(int)(((long long)u*(t+1+v))%P); s[t]=(idx==0)?z:chi[idx];}
     long long E=energy(s);
     if(E<bestE){bestE=E;bestp=P;bu=u;bv=v;bz=z;bm=1;memcpy(best,s,sizeof(s));}
    }
   }
   if(((double)(clock()-st)/CLOCKS_PER_SEC)>tl) goto done;
  }
 }
done:
 printf("BEST E=%lld F=%.4f p=%d u=%d v=%d z=%d m=%d time=%.2f\n",bestE,31684.0/(2.0*bestE),bestp,bu,bv,bz,bm,(double)(clock()-st)/CLOCKS_PER_SEC);
 FILE*f=fopen("/work/affinebest.txt","w");for(int i=0;i<N;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
 return 0;
}
