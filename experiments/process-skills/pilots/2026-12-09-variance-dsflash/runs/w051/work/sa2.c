#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int L[N+1], off[N+2];
static signed char S[4400];
static int x[N+1], bx[N+1];
static int divs[N+1][32]; static int nd[N+1];
static long long E, bestE; static int total;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned int rndi(unsigned int n){ return (unsigned int)((rnd()>>33)%n); }
static inline double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void init_tables(){ int o=0; for(int d=1;d<=N;d++){L[d]=N/d;off[d]=o;o+=L[d];} off[N+1]=o;total=o;
 for(int p=1;p<=N;p++)nd[p]=0; for(int d=1;d<=N;d++)for(int m=d;m<=N;m+=d)divs[m][nd[m]++]=d; }
static long long fullE(){ long long e=0; for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];e+=(long long)s*s;}} return e; }
static void build(){ for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];S[off[d]+m-1]=s;}}
 E=0; for(int i=0;i<total;i++)E+=(long long)S[i]*S[i]; }
static inline long long delta(int p){ long long t=0,cnt=0;
 for(int k=0;k<nd[p];k++){int d=divs[p][k];int j=p/d;int b=off[d];int s=0;for(int m=j;m<=L[d];m++)s+=S[b+m-1];t+=s;cnt+=L[d]-j+1;}
 return 4*(cnt-(long long)x[p]*t); }
static inline void flip(int p){ int xp=x[p]; x[p]=-xp;
 for(int k=0;k<nd[p];k++){int d=divs[p][k];int j=p/d;int b=off[d];for(int m=j;m<=L[d];m++)S[b+m-1]-=2*xp;} }
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){ init_tables(); int mode=atoi(argv[1]); rs=strtoull(argv[2],0,10); if(!rs)rs=12345;
 long long iters=atoll(argv[3]); double T0=atof(argv[4]), T1=atof(argv[5]); const char*outf=argv[6];
 if(mode==1){for(int i=1;i<=N;i++){int b=__builtin_popcount(i-1);x[i]=(b&1)?-1:1;}}
 else if(mode==2){for(int i=1;i<=N;i++){int n=i,c=0;for(int p=2;(long long)p*p<=n;p++)while(n%p==0){n/=p;c++;}if(n>1)c++;x[i]=(c&1)?-1:1;}}
 else if(mode==3){int r[N+1];r[0]=1;for(int i=1;i<=N;i++){if(i%2==0)r[i]=r[i/2];else r[i]=((i/2)&1)?-r[i/2]:r[i/2];}for(int i=1;i<=N;i++)x[i]=r[i-1];}
 else if(mode==4){ FILE*f=fopen(argv[7],"r"); char c; int i=1; while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-') x[i++]=(c=='+')?1:-1; if(i>N)break;} fclose(f); }
 else {for(int i=1;i<=N;i++)x[i]=((rnd()>>33)&1)?1:-1;}
 build(); bestE=E; memcpy(bx,x,sizeof(x)); save(outf);
 for(long long it=0; it<iters; it++){
   double frac=(double)it/(double)iters; double T=T0*pow(T1/T0,frac);
   int p=1+rndi(N); long long d=delta(p);
   if(d<=0 || rnd01()<exp(-(double)d/T)){ E+=d; flip(p);
     if(E<bestE){ bestE=E; memcpy(bx,x,sizeof(x)); save(outf); } }
   if((it&0x3FFFF)==0x3FFFF){ long long chk=fullE(); if(chk!=E){ E=chk; } }
 }
 printf("best %lld\n",bestE); return 0; }
