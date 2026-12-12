#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int n=N;
static int C[N];
static int energyOf(signed char*a){ int E=0; for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; E+=s*s;} return E; }
int main(){
  int bestE=1<<30; signed char best[N];
  for(int p=170; p<=190; p++){
    /* primality */
    int isp=1; for(int d=2;d*d<=p;d++) if(p%d==0) isp=0; if(!isp) continue;
    for(int zero=0; zero<2; zero++){
      signed char cyc[256];
      for(int i=0;i<p;i++){
        if(i==0) cyc[i]= zero? 1:-1;
        else { /* legendre symbol */ int ls=1, x=i; for(int d=2; d*d<=x; d++){ while(x%d==0){x/=d; ls*= ( (d%4==1|| (int)(( (long long)d*1) )) ? 1:1 ); } } /* simpler: use pow */ }
      }
      /* proper legendre via euler */
      for(int i=0;i<p;i++){
        if(i==0){ cyc[i]= zero?1:-1; continue; }
        long long r=1,base=i; int e=(p-1)/2; while(e){ if(e&1) r=r*base%p; base=base*base%p; e>>=1; }
        cyc[i]= (r==1)? 1 : -1;
      }
      /* all rotations and deletions giving length-178 windows (only when p>=178) */
      for(int r=0;r<p;r++){
        signed char tmp[256];
        for(int d=0; d<=p-178; d++){
          int idx=0;
          for(int t=0;t<p;t++){ if(t>=d && idx<n) tmp[idx++]=cyc[(r+t)%p]; }
          if(idx!=n) continue;
          int E=energyOf(tmp);
          if(E<bestE){bestE=E; memcpy(best,tmp,n); fprintf(stderr,"p=%d zero=%d r=%d d=%d E=%d\n",p,zero,r,d,E);}
        }
      }
    }
  }
  FILE*f=fopen("leg_best.txt","w"); for(int i=0;i<n;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  printf("BEST %d\n",bestE);
  return 0;
}
