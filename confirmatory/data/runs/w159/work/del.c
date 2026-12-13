#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int chi[600],s[600],t[N],best[N];
static long long energy_of(const int*b){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=b[i]*b[i+k];e+=(long long)c*c;}return e;}
static long long bestE;
static void tryit(void){long long e=energy_of(t);if(e<bestE){bestE=e;memcpy(best,t,sizeof(t));}}
int main(void){
  clock_t t0=clock(); bestE=1LL<<60;
  int pl[2]={179,181};
  for(int pi=0;pi<2;pi++){
    int p=pl[pi]; int drop=p-N;
    for(int i=0;i<p;i++)chi[i]=0;
    for(long long x=1;x<p;x++)chi[(x*x)%p]=1;
    for(int conv=0;conv<2;conv++){
      for(int i=0;i<p;i++) s[i]= chi[i]==1?1:(chi[i]==0?(conv?-1:1):-1);
      for(int r=0;r<p;r++){
        for(int d=0;d+drop<=p;d++){
          if((double)(clock()-t0)/CLOCKS_PER_SEC>3.2) goto done;
          int n=0;
          for(int i=0;i<p && n<N;i++){ if(i>=d && i<d+drop) continue; t[n++]=s[(r+i)%p]; }
          tryit();
        }
      }
    }
  }
done:
  fprintf(stderr,"bestE %lld\n",bestE);
  FILE*f=fopen("/work/sol_del.txt","w");for(int i=0;i<N;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
