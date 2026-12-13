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
static long long dE_of(int j){ long long d=0; int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k];
    int dc=-2*aj*s2; d+=2*(long long)C[k]*dc+(long long)dc*dc; } return d; }
static void apply_flip(int j){ int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; } a[j]=-aj; }
static void scan(int*d){ computeS(); computeR(); for(int j=1;j<=N;j++) d[j]=-4*a[j]*S[j]+base[j]+8*R[j]; }
int main(int argc,char**argv){ int d0[N+2],d1[N+2];
  FILE*f=fopen(argv[1],"r"); int cnt=0,ch; while((ch=fgetc(f))!=EOF&&cnt<N){ if(ch=='+')a[++cnt]=1; else if(ch=='-')a[++cnt]=-1; } fclose(f);
  for(int j=1;j<=N;j++){ int km=(j-1>N-j)?(j-1):(N-j); int both=(j-1<N-j)?(j-1):(N-j); base[j]=4*km+4*both; }
  compute(); scan(d0);
  int i=106,j=113;
  printf("d0[%d]=%d d0[%d]=%d\n",i,d0[i],j,d0[j]);
  apply_flip(i);
  { int Cc[N+2]; memcpy(Cc,C,sizeof C); compute(); int bad=0;
    for(int k=1;k<N;k++) if(Cc[k]!=C[k]) bad++; printf("C inconsistent after flip: %d\n",bad); }
  scan(d1);
  printf("d1[%d]=%d  dE_of=%lld\n",j,d1[j],dE_of(j));
  long long pred=d0[i]+d1[j];
  apply_flip(i);
  long long before=E; compute(); apply_flip(i); apply_flip(j); compute();
  printf("pair pred=%lld real=%lld\n",pred,E-before);
  return 0; }
