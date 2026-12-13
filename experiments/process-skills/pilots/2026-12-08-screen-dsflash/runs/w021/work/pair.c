#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N],C[N],E;
static unsigned long long rs;
static inline unsigned long long xrand(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xrand()%(unsigned)n);}
static inline double urand(){return (xrand()>>11)*(1.0/9007199254740992.0);}
static void recompute(){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}}
static inline int delta1(int j){int aj=a[j];long long d=0;for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=a[j+k];if(j-k>=0)s+=a[j-k];int dc=-2*aj*s;d+=2*(long long)C[k]*dc+(long long)dc*dc;}return (int)d;}
static inline void flip1(int j){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=a[j+k];if(j-k>=0)s+=a[j-k];int dc=-2*aj*s;E+=2*C[k]*dc+dc*dc;C[k]+=dc;}a[j]=-aj;}
static inline int delta_pair(int i,int j){
 long long d=0; int ai=a[i],aj=a[j];
 for(int k=1;k<N;k++){
  int s1=0;if(i+k<N)s1+=a[i+k];if(i-k>=0)s1+=a[i-k];
  int s2=0;if(j+k<N)s2+=a[j+k];if(j-k>=0)s2+=a[j-k];
  int dc=-2*ai*s1-2*aj*s2;
  d+=2*(long long)C[k]*dc+(long long)dc*dc;
 }
 return (int)d;
}
static inline void flip_pair(int i,int j){
 int ai=a[i],aj=a[j];
 for(int k=1;k<N;k++){
  int s1=0;if(i+k<N)s1+=a[i+k];if(i-k>=0)s1+=a[i-k];
  int s2=0;if(j+k<N)s2+=a[j+k];if(j-k>=0)s2+=a[j-k];
  int dc=-2*ai*s1-2*aj*s2;
  E+=2*C[k]*dc+dc*dc;C[k]+=dc;
 }
 a[i]=-ai;a[j]=-aj;
}
static void savebest(const char*fn,int*a){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):10.0; const char*out=argc>2?argv[2]:"pairbest.txt";
 FILE*f=fopen(argv[3],"r"); char buf[300]; fscanf(f,"%s",buf); fclose(f);
 int p=0; for(int i=0;i<N;i++){while(buf[p]!='+'&&buf[p]!='-')p++; a[i]=buf[p++]=='+'?1:-1;}
 rs=argc>4?strtoull(argv[4],0,10):12345;
 recompute(); int bestE=E,besta[N]; memcpy(besta,a,sizeof(a));
 clock_t start=clock(); long long it=0,imp=0;
 while((double)(clock()-start)/CLOCKS_PER_SEC<limit){
  it++;
  int i=rnd(N),j=rnd(N); if(i==j)continue;
  int d=delta_pair(i,j);
  if(d<0){flip_pair(i,j);imp++; if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest(out,besta);fprintf(stderr,"it %lld E=%d\n",it,bestE);fflush(stderr);}}
 }
 fprintf(stderr,"done it=%lld imp=%lld E=%d\n",it,imp,bestE);
 memcpy(a,besta,sizeof(a));savebest(out,a);printf("%d\n",bestE);return 0;
}
