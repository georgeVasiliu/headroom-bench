#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 178
static int seq[400],L;
static long long energy(int*a,int n){
  long long E=0;
  for(int k=1;k<n;k++){long long c=0;for(int i=0;i<n-k;i++)c+=a[i]*a[i+k];E+=c*c;}
  return E;
}
int isprime(int x){if(x<2)return 0;for(int d=2;d*d<=x;d++)if(x%d==0)return 0;return 1;}
int main(){
  long long bestE=1LL<<60; int best[400];
  for(int p=140;p<=300;p++){
    if(!isprime(p))continue;
    int chi[400];
    for(int i=0;i<p;i++) chi[i]=0;
    for(long long x=1;x<p;x++){ long long s=1; long long y=x; long long e=(p-1)/2; while(e){if(e&1)s=s*y%p;y=y*y%p;e>>=1;} chi[x]=(s==1)?1:-1; }
    // rotated legendre: for rotation r, a_i = chi[i] for i!=r... standard: a_r = -1 or +1 variant
    for(int r=0;r<p;r++){
      for(int variant=0;variant<2;variant++){
        int b[400];
        for(int i=0;i<p;i++) b[i]= (i==r)? (variant? 1:-1) : chi[i];
        // extract all windows of length N (cyclic wrap allowed? use linear windows)
        for(int st=0;st+N<=p;st++){
          long long E=energy(b+st,N);
          if(E<bestE){bestE=E;memcpy(best, b+st, sizeof(int)*N);fprintf(stderr,"p=%d r=%d v=%d st=%d E=%lld\n",p,r,variant,st,E);}
        }
      }
    }
  }
  FILE*f=fopen("legbest.txt","w");
  for(int i=0;i<N;i++)fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  printf("bestE=%lld\n",bestE);
}
