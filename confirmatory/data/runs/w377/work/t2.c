#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int n=178; static int A[800]; static int C[400]; static int R[400]; static long long dE[400];
static long long bestE; static int bestA[400]; static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;return rs=x;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}
#define GET(i) (A[n+(i)])
static void recompute(void){
  for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=GET(i)*GET(i+k);C[k]=c;}
  for(int m=0;m<=2*n-2;m++){int c=0;for(int i=0;i<n;i++){int j=m-i;if(j>=0&&j<n)c+=GET(i)*GET(j);}R[m]=c;}
  for(int j=0;j<n;j++){int aj=GET(j);long long de=0;for(int k=1;k<n;k++){int s=GET(j+k)+GET(j-k);int dc=-2*aj*s;de+=2LL*C[k]*dc+(long long)dc*dc;}dE[j]=de;}
}
static long long energy(void){long long E=0;for(int k=1;k<n;k++)E+=(long long)C[k]*C[k];return E;}
static void write_sol(const char*p){FILE*f=fopen(p,"w");for(int i=0;i<n;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int load(const char*p,int*o){FILE*f=fopen(p,"r");if(!f)return 0;char b[10000];int len=fread(b,1,sizeof(b)-1,f);fclose(f);b[len]=0;int c=0;for(int i=0;i<len;i++){if(b[i]=='+')o[c++]=1;else if(b[i]=='-')o[c++]=-1;}return c==n;}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0; rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=1;
  int tmp[400]; for(int i=0;i<800;i++)A[i]=0;
  if(load("best.txt",tmp)){for(int i=0;i<n;i++)GET(i)=tmp[i];} else {for(int i=0;i<n;i++)GET(i)=(rnd(2)?1:-1);}
  recompute(); bestE=energy(); for(int i=0;i<n;i++)bestA[i]=GET(i);
  clock_t t0=clock();
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    // steepest 2-flip descent
    int improved=1;
    while(improved){
      improved=0;
      long long bestd=0; int bp=-1,bq=-1;
      for(int p=0;p<n;p++)for(int q=p+1;q<n;q++){
        int k0=q-p; int ap=GET(p),aq=GET(q); long long f=4LL*aq*ap;
        long long S=4LL*ap*aq*((long long)C[k0]+R[p+q])-8;
        int dk0p=-2*ap*(GET(p+k0)+GET(p-k0));
        int dk0q=-2*aq*(GET(q+k0)+GET(q-k0));
        long long dqp=2*S+2LL*C[k0]*f+2LL*dk0p*f+2LL*dk0q*f+f*f;
        long long tot=dE[p]+dE[q]+dqp;
        if(tot<bestd){bestd=tot;bp=p;bq=q;}
      }
      if(bp>=0){ GET(bp)=-GET(bp); GET(bq)=-GET(bq); recompute(); improved=1;
        long long E=energy(); if(E<bestE){bestE=E;for(int i=0;i<n;i++)bestA[i]=GET(i);write_sol("best.txt");fprintf(stderr,"E %lld\n",bestE);} }
    }
    // perturb: flip 2 random bits
    int p=rnd(n),q=rnd(n); if(p==q)q=(q+1)%n; GET(p)=-GET(p);GET(q)=-GET(q); recompute();
  }
  write_sol("best.txt");
  printf("bestE %lld score %lld\n",bestE,15842000000LL/bestE);
  return 0;
}
