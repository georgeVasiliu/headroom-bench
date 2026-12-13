#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int n=N; static signed char best[N]; static int bestE=1<<30;
static int energyOf(signed char*x){int E=0;for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=x[i]*x[i+k];E+=s*s;}return E;}
static void tryit(signed char*x,const char*tag,int a1,int a2){ int E=energyOf(x); if(E<bestE){bestE=E;memcpy(best,x,n);fprintf(stderr,"%s %d %d E=%d\n",tag,a1,a2,E);} }
int main(){
  signed char cyc[2048], w[N];
  /* Legendre primes up to 400 */
  for(int p=179;p<=400;p++){
    int isp=1;for(int d=2;d*d<=p;d++)if(p%d==0)isp=0; if(!isp)continue;
    for(int z=0;z<2;z++){
      for(int i=0;i<p;i++){ if(i==0){cyc[i]=z?1:-1;continue;}
        long long r=1,base=i;int e=(p-1)/2;while(e){if(e&1)r=r*base%p;base=base*base%p;e>>=1;}
        cyc[i]=(r==1)?1:-1; }
      for(int r=0;r<p;r++) for(int d=0;d+n<=p;d++){
        for(int i=0;i<n;i++) w[i]=cyc[(r+d+i)%p];
        tryit(w,"leg",p,r*1000+d);
      }
    }
  }
  /* m-sequences period 2^k-1 for k=8..12 : use LFSR with primitive polys */
  int polys[5]={0x8E,0x12F,0x2AB,0x805,0x1005}; /* 8,9,10,11,12 */
  for(int t=0;t<5;t++){
    int k=8+t, per=(1<<k)-1, mask=polys[t];
    if(per<n) continue;
    unsigned st=1; signed char ms[8192];
    for(int i=0;i<per;i++){ ms[i]= (st&1)?1:-1; int fb=__builtin_parity((unsigned)(st&mask)); st=(st>>1)|((unsigned)fb<<(k-1)); }
    for(int r=0;r<per;r++) for(int d=0;d+n<=per;d++){
      for(int i=0;i<n;i++) w[i]=ms[(r+d+i)%per];
      tryit(w,"mseq",per,r*1000+d);
    }
  }
  FILE*f=fopen("fam_best.txt","w");for(int i=0;i<n;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  printf("BEST %d\n",bestE);
  return 0;
}
