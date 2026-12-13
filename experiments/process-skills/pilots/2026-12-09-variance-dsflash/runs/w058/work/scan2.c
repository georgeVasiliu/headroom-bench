#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 178
static int a[N], C[N];
static long energy(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}
int main(void){
  long bestE=1L<<60; int best[N]; char kind[200]="none";
  int primes[]={179,181,191};
  int np=sizeof(primes)/sizeof(int);
  for(int pi=0;pi<np;pi++){
    int p=primes[pi];
    int isp=1; for(int d=2;d*d<=p;d++) if(p%d==0){isp=0;break;}
    if(!isp) continue;
    int leg[300];
    for(int x=0;x<p;x++) leg[x]=0;
    for(int x=1;x<p;x++){ long b=x,e=(p-1)/2,r=1; while(e){ if(e&1) r=r*b%p; b=b*b%p; e>>=1;} leg[x]=(r==1)?1:-1; }
    int s[400];
    for(int c=1;c<p;c++){
      /* decimated: s[i] = leg[(c*i) mod p] */
      for(int i=0;i<p;i++){ int v=leg[(int)(((long)c*i)%p)]; s[i]=(v==0)?1:v; }
      for(int st=0;st<p;st++){
        for(int i=0;i<N;i++) a[i]=s[(st+i)%p];
        long e=energy();
        if(e<bestE){ bestE=e; memcpy(best,a,sizeof(a)); sprintf(kind,"leg p=%d dec=%d st=%d",p,c,st); }
      }
    }
    fprintf(stderr,"p=%d done bestE=%ld\n",p,bestE);
  }
  printf("BEST %s E=%ld F=%.4f\n",kind,bestE,(double)N*N/(2.0*bestE));
  for(int i=0;i<N;i++) putchar(best[i]>0?'+':'-'); putchar('\n');
  FILE*f=fopen("seed2.txt","w"); for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
