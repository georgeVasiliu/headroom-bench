#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define P 179
static int L[P];
static int isp(int x){ if(x<2)return 0; for(int d=2;d*d<=x;d++) if(x%d==0) return 0; return 1; }
static int leg(int i,int p){ if(i%p==0) return 1; long long y=1,x=i%p; for(int k=0;k<(p-1)/2;k++) y=(y*x)%p; return (y==1)?1:-1; }
static long long energy(const int*a,int n){ long long E=0; for(int k=1;k<n;k++){ long long s=0; for(int i=0;i+k<n;i++) s+=(long long)a[i]*a[i+k]; E+=s*s; } return E; }
int main(void){
  for(int i=0;i<P;i++) L[i]=leg(i,P);
  long long bE[4]={1LL<<62,1LL<<62,1LL<<62,1LL<<62};
  int bR[4]={0,0,0,0}, bD[4]={0,0,0,0}, bT[4]={0,0,0,0};
  int a[N];
  for(int tw=0;tw<4;tw++){
    for(int r=0;r<P;r++){
      int base[P];
      for(int i=0;i<P;i++){
        int v=L[(r+i)%P];
        if(tw==1) v*= ((i&1)?-1:1);
        else if(tw==2) v*= (((i*(i+1)/2)&1)?-1:1);
        else if(tw==3) v*= (((i*i)&1)?-1:1);
        base[i]=v;
      }
      for(int d=0;d<P;d++){
        int m=0; for(int i=0;i<P;i++) if(i!=d) a[m++]=base[i];
        long long E=energy(a,N);
        if(E<bE[tw]){ bE[tw]=E; bR[tw]=r; bD[tw]=d; }
      }
    }
  }
  for(int tw=0;tw<4;tw++) printf("twist %d: E=%lld score=%lld r=%d d=%d\n",tw,bE[tw],15842000000LL/bE[tw],bR[tw],bD[tw]);
  /* write best 4 seeds */
  for(int tw=0;tw<4;tw++){
    int base[P];
    for(int i=0;i<P;i++){ int v=L[(bR[tw]+i)%P];
      if(tw==1) v*=((i&1)?-1:1); else if(tw==2) v*=(((i*(i+1)/2)&1)?-1:1); else if(tw==3) v*=(((i*i)&1)?-1:1);
      base[i]=v; }
    int m=0; for(int i=0;i<P;i++) if(i!=bD[tw]) a[m++]=base[i];
    char nm[64]; snprintf(nm,64,"/work/seed_t%d.txt",tw);
    FILE*f=fopen(nm,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    printf("verify tw%d: E=%lld\n",tw,energy(a,N));
  }
  return 0;
}
