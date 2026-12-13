#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N],C[N]; static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int m){return (int)(xr()%(unsigned long long)m);}
static void computeC(void){for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;}C[0]=N;}
static long long energy(void){long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];return e;}
static inline int delta(int j){
  const int aj=a[j];const int m=j<(N-1-j)?j:(N-1-j);const int K=j>(N-1-j)?j:(N-1-j);const int*ap=a+j;int s=0;
  for(int k=1;k<=m;k++){int v=ap[k]+ap[-k];s+=v*(v-aj*C[k]);}
  if(j<=N-1-j){for(int k=m+1;k<=K;k++)s+=1-aj*ap[k]*C[k];}
  else{for(int k=m+1;k<=K;k++)s+=1-aj*ap[-k]*C[k];}
  return 4*s;}
static inline void doflip(int j){
  const int aj=a[j];const int m=j<(N-1-j)?j:(N-1-j);const int K=j>(N-1-j)?j:(N-1-j);const int*ap=a+j;
  for(int k=1;k<=m;k++){int v=ap[k]+ap[-k];C[k]+=-2*aj*v;}
  if(j<=N-1-j){for(int k=m+1;k<=K;k++)C[k]+=-2*aj*ap[k];}
  else{for(int k=m+1;k<=K;k++)C[k]+=-2*aj*ap[-k];}
  a[j]=-aj;}
static int order[N];
static void descend1(void){for(;;){for(int i=N-1;i>0;i--){int j=ri(i+1);int t=order[i];order[i]=order[j];order[j]=t;}int done=1;
  for(int q=0;q<N;q++){int j=order[q];int d=delta(j);if(d<0){doflip(j);E+=d;done=0;break;}}if(done)break;}}
static long long bestE; static int besta[N];
static void wseq(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):3.0;
  const char*inf=argc>2?argv[2]:"solution.txt";
  const char*outf=argc>3?argv[3]:"vnd.txt";
  clock_t t0=clock();
  FILE*f=fopen(inf,"r");int i=0,ch;while(i<N&&(ch=fgetc(f))!=EOF){if(ch=='+')a[i++]=1;else if(ch=='-')a[i++]=-1;}fclose(f);
  for(int q=0;q<N;q++)order[q]=q;
  computeC();E=energy();
  bestE=E;memcpy(besta,a,sizeof(a));wseq(outf);
  for(;;){
    descend1();
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));wseq(outf);}
    /* best 2-flip */
    int bi=-1,bj=-1;long long bd=0;
    for(int p=0;p<N;p++){int d1=delta(p);doflip(p);
      for(int q=p+1;q<N;q++){int d2=delta(q);long long tot=d1+d2;if(tot<bd){bd=tot;bi=p;bj=q;}}
      doflip(p);}
    if(bi>=0){doflip(bi);doflip(bj);E=energy();}
    else break;
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tl)break;
  }
  descend1();
  if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));wseq(outf);}
  printf("vnd best E=%lld score=%lld\n",bestE,15842000000LL/bestE);
  return 0;
}
