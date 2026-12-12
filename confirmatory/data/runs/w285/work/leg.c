#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define P 179
#define N 178

static int chi[P];
static int a[N], best[N];
static long long bestE=LLONG_MAX;

static long long energy(int *s){
  long long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=s[i]*s[i+k]; E+=(long long)c*c; }
  return E;
}

int main(int argc,char**argv){
  /* Legendre symbol mod 179 */
  for(int i=0;i<P;i++){
    if(i==0){ chi[i]=1; continue; }
    long long r=1; int e=(P-1)/2;
    for(int t=0;t<e;t++) r=(r*i)%P;
    chi[i] = (r==1)?1:-1;
  }
  int cnt=0;
  static int s[P];
  for(int rot=0;rot<P;rot++){
    for(int d=0;d<P;d++){
      int n=0;
      for(int i=0;i<P;i++){ if(i==d) continue; s[n++]=chi[(i+rot)%P]; }
      long long E=energy(s);
      cnt++;
      if(E<bestE){ bestE=E; memcpy(best,s,sizeof(int)*N);
        printf("rot=%d d=%d E=%lld score=%lld\n",rot,d,E,15842000000LL/E); }
    }
  }
  fprintf(stderr,"tested %d bestE=%lld\n",cnt,bestE);
  FILE*f=fopen(argv[1],"w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}
