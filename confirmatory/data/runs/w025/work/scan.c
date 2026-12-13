#include <stdio.h>
#include <stdlib.h>
#define N 178
#define P 179
static signed char L[P];
static signed char s[N];
static long long calc(void){
  long long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=s[i]*s[i+k]; E+=(long long)c*c; }
  return E;
}
int main(){
  /* legendre mod 179 */
  for(int i=0;i<P;i++) L[i]= (i==0)? 1 : ( ( (long long)1, 0 ) );
  for(int i=1;i<P;i++){
    int e=1; long long b=i; int ex=(P-1)/2; long long r=1;
    while(ex){ if(ex&1) r=r*b%P; b=b*b%P; ex>>=1; }
    L[i]= (r==1)?1:-1;
  }
  long long best=1LL<<60; int bq=0,br=0,bt=0;
  for(int q=2;q<=8;q++){
    int npat=1<<(q-1);
    for(int t=0;t<npat;t++){
      int pat[8]; pat[0]=1;
      for(int j=1;j<q;j++) pat[j]= ((t>>(j-1))&1)? 1:-1;
      for(int r=0;r<P;r++){
        for(int i=0;i<N;i++) s[i]=L[(i+r)%P]*pat[i%q];
        long long E=calc();
        if(E<best){best=E;bq=q;br=r;bt=t;
          FILE*f=fopen("scan.txt","w"); for(int i=0;i<N;i++) fputc(s[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
        }
      }
    }
  }
  printf("best=%lld q=%d r=%d t=%d\n",best,bq,br,bt);
  return 0;
}
