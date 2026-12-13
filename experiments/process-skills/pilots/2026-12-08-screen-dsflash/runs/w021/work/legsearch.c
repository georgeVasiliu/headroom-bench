#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrand(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xrand()%(unsigned)n);}
static int bestE=1<<30,besta[N]; const char*out;
static void savebest(){FILE*f=fopen(out,"w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int energy(int*a){int e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=c*c;}return e;}
int main(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):8.0; out=argc>2?argv[2]:"legsbest.txt";
 int MAXP=argc>3?atoi(argv[3]):20000; int NS=argc>4?atoi(argv[4]):200;
 rs=argc>5?strtoull(argv[5],0,10):12345;
 char*comp=calloc(MAXP+1,1); for(int i=2;i<=MAXP;i++)if(!comp[i])for(long long j=1LL*i*i;j<=MAXP;j+=i)comp[j]=1;
 char*b=malloc(MAXP); int a[N]; clock_t start=clock(); long long evals=0; int np=0;
 for(int p=3;p<=MAXP && (double)(clock()-start)/CLOCKS_PER_SEC<limit;p++){
  if(comp[p]||p%4!=3)continue;
  np++;
  memset(b,-1,p); b[0]=1; for(long long j=1;j<p;j++) b[(j*j)%p]=1;
  int tries = (p<N? p : NS);
  for(int t=0;t<tries;t++){
   int s = (tries==p)?t: rnd(p);
   for(int i=0;i<N;i++) a[i]=b[(s+i)%p];
   int e=energy(a); evals++;
   if(e<bestE){bestE=e;memcpy(besta,a,sizeof(a));savebest();fprintf(stderr,"p %d s %d E %d\n",p,s,e);fflush(stderr);}
   if((double)(clock()-start)/CLOCKS_PER_SEC>limit)break;
  }
 }
 fprintf(stderr,"done np=%d evals=%lld bestE=%d\n",np,evals,bestE);
 printf("%d\n",bestE);return 0;
}
