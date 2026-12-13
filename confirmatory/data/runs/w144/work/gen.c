#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 178
static int a[N];
static long long evE(int n,int*a){long long e=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static int best[N];static long long bestE=1LL<<60;
static void tryit(int*a,int n,const char*tag){
  long long e=evE(n,a);
  if(e<bestE){bestE=e;memcpy(best,a,N*sizeof(int));
    fprintf(stderr,"%s E=%lld\n",tag,e);}
}
int main(){
  int primes[]={167,173,179,181,191,193,197,199,211,223,227};
  int np=sizeof(primes)/sizeof(int);
  for(int pi=0;pi<np;pi++){
    int p=primes[pi];
    int L[300];int sq[300];memset(sq,0,sizeof(sq));
    for(int i=1;i<p;i++) sq[(i*i)%p]=1;
    for(int i=0;i<p;i++) L[i]= sq[i]?1:-1;
    if(p>N){
      int d=p-N;
      int s[300];
      for(int rot=0;rot<p;rot++){
        for(int i=0;i<p;i++) s[i]=L[(rot+i)%p];
        /* truncate to N consecutive */
        for(int st=0;st<=p-N;st++){ tryit(s+st,N,"trunc"); }
        if(d<=2 && p<=193){
          /* all deletions */
          for(int x=0;x<p;x++){
            int m=0;for(int j=0;j<p;j++) if(j!=x) a[m++]=s[j];
            tryit(a,N,"del1");
            if(d==2) for(int y=x+1;y<p;y++){
              m=0;for(int j=0;j<p;j++) if(j!=x&&j!=y) a[m++]=s[j];
              tryit(a,N,"del2");
            }
          }
        }
      }
    }
  }
  printf("%lld\n",bestE);
  FILE*f=fopen("struct.txt","w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}
