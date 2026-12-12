#include <stdio.h>
#include <string.h>
#define N 178
static int a[N+2],C[N+2],S[N+2],R[N+2],base[N+2]; static long long E;
static void compute(void){ long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; } E=e; }
static void computeR(void){ memset(R,0,sizeof(int)*(N+2));
  for(int k=1;2*k<N;k++) for(int j=k+1;j+k<=N;j++) R[j]+=a[j-k]*a[j+k]; }
static void computeS(void){ memset(S,0,sizeof(int)*(N+2));
  for(int k=1;k<N;k++){ int c=C[k]; int hi=N-k;
    for(int j=1;j<=hi;j++) S[j]+=c*a[j+k];
    for(int j=k+1;j<=N;j++) S[j]+=c*a[j-k]; } }
static void apply_flip(int j){ int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; } a[j]=-aj; }
static void scan(int*d){ computeS(); computeR(); for(int j=1;j<=N;j++) d[j]=-4*a[j]*S[j]+base[j]+8*R[j]; }
static int d0[N+2],d1[N+2];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int cnt=0,ch; while((ch=fgetc(f))!=EOF&&cnt<N){ if(ch=='+')a[++cnt]=1; else if(ch=='-')a[++cnt]=-1; } fclose(f);
  for(int j=1;j<=N;j++){ int km=(j-1>N-j)?(j-1):(N-j); int both=(j-1<N-j)?(j-1):(N-j); base[j]=4*km+4*both; }
  compute(); scan(d0);
  long long bestd=0; int bi=-1,bj=-1;
  for(int i=1;i<=N;i++){
    apply_flip(i);
    scan(d1);
    if(i==106){ int mj=-1; long long mt=0; for(int j=1;j<=N;j++){ if(j==i)continue; if(d1[j]<mt){mt=d1[j];mj=j;} }
      printf("i=106: d0[106]=%d  min d1 = %lld at j=%d ; d1[113]=%d\n",d0[i],mt,mj,d1[113]); }
    for(int j=1;j<=N;j++){ if(j==i) continue; long long t=d0[i]+d1[j]; if(t<bestd){bestd=t;bi=i;bj=j;} }
    apply_flip(i);
  }
  printf("best pair (%d,%d) pred=%lld\n",bi,bj,bestd);
  { long long before=E; apply_flip(bi); apply_flip(bj); compute(); printf("real=%lld\n",E-before); }
  return 0; }
