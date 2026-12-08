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
static void recompute(){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}}
static inline int delta(int j){int aj=a[j];long long d=0;for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=a[j+k];if(j-k>=0)s+=a[j-k];int dc=-2*aj*s;d+=2*(long long)C[k]*dc+(long long)dc*dc;}return (int)d;}
static inline void flip(int j){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=a[j+k];if(j-k>=0)s+=a[j-k];int dc=-2*aj*s;E+=2*C[k]*dc+dc*dc;C[k]+=dc;}a[j]=-aj;}
static void savebest(const char*fn,int*a){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):10.0; const char*out=argc>2?argv[2]:"best.txt";
 rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
 int tenlo=argc>4?atoi(argv[4]):5, tenhi=argc>5?atoi(argv[5]):14;
 clock_t start=clock();
 for(int i=0;i<N;i++)a[i]=(rnd(2)?1:-1); a[0]=1; recompute();
 FILE*f=fopen(argv[6],"r"); char buf[300]; fscanf(f,"%s",buf); fclose(f); int p2=0; for(int i=0;i<N;i++){while(buf[p2]!='+'&&buf[p2]!='-')p2++; a[i]=buf[p2++]=='+'?1:-1;} a[0]=1; recompute();
 int bestE=E,besta[N]; memcpy(besta,a,sizeof(a));
 int tabu[N]; for(int i=0;i<N;i++)tabu[i]=0;
 int curE=E; long long it=0;
 while((double)(clock()-start)/CLOCKS_PER_SEC<limit){
  it++;
  int bj=-1,bd=1<<30;
  for(int j=0;j<N;j++){
   int d=delta(j);
   if(tabu[j]>it && !(curE+d<bestE)) continue;
   if(d<bd){bd=d;bj=j;}
  }
  if(bj<0){ // random kick
   for(int t=0;t<3;t++)flip(rnd(N)); curE=E; continue;
  }
  flip(bj); curE+=bd; tabu[bj]=it+tenlo+rnd(tenhi-tenlo+1);
  if(curE<bestE){bestE=curE;memcpy(besta,a,sizeof(a));savebest(out,besta);fprintf(stderr,"it %lld E=%d\n",it,bestE);fflush(stderr);}
 }
 fprintf(stderr,"done it=%lld bestE=%d\n",it,bestE);
 memcpy(a,besta,sizeof(a));savebest(out,a);printf("%d\n",bestE);return 0;
}
