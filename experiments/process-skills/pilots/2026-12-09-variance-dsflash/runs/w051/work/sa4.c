#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int L[N+1], off[N+2];
static signed char S[4400];
static int x[N+1], bx[N+1];
static int divs[N+1][32]; static int nd[N+1];
static long long E; static int total;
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
static long long loadfile(const char*fn){ FILE*f=fopen(fn,"r"); if(!f)return -1; int c,i=1;
 while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){x[i++]=(c=='+')?1:-1;} if(i>N)break;} fclose(f); return (i==N+1)?fullE():-1; }
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void descent(long long *cur,long long *gb,const char*bestf){
 int improved=1; while(improved){ improved=0;
   for(int p=1;p<=N;p++){ long long d=delta(p); if(d<0){ *cur+=d; flip(p); improved=1; if(*cur<*gb){*gb=*cur; memcpy(bx,x,sizeof(x)); save(bestf);} } } }
}
int main(int argc,char**argv){
 init_tables();
 const char*bestf=argv[1]; rs=strtoull(argv[2],0,10); if(!rs)rs=12345;
 long long per=atoll(argv[3]); int rounds=atoi(argv[4]);
 long long gbest=loadfile(bestf);
 if(gbest<0){ for(int i=1;i<=N;i++)x[i]=((rnd()>>33)&1)?1:-1; gbest=fullE(); }
 memcpy(bx,x,sizeof(x)); build();
 for(int r=0;r<rounds;r++){
   // restart from best
   memcpy(x,bx,sizeof(x)); build(); long long cur=E;
   double T0s[7]={15,40,90,200,450,900,2000};
   double T0=T0s[rndi(7)], T1=0.5;
   for(long long it=0; it<per; it++){
     double frac=(double)it/(double)per; double T=T0*pow(T1/T0,frac);
     if(rnd01()<0.3){ // pair move
       int p=1+rndi(N), q=1+rndi(N); if(p==q) continue;
       long long d1=delta(p); flip(p); long long d2=delta(q);
       long long dt=d1+d2;
       if(dt<=0 || rnd01()<exp(-(double)dt/T)){ cur+=dt; flip(q); }
       else flip(p);
     } else {
       int p=1+rndi(N); long long d=delta(p);
       if(d<=0 || rnd01()<exp(-(double)d/T)){ cur+=d; flip(p); }
     }
     if(cur<gbest){ gbest=cur; memcpy(bx,x,sizeof(x)); save(bestf); }
   }
   long long chk=fullE(); if(chk!=cur) cur=chk;
   descent(&cur,&gbest,bestf);
   fprintf(stderr,"r%d T0=%.0f cur=%lld gb=%lld\n",r,T0,cur,gbest);
 }
 printf("%lld\n",gbest); return 0; }
